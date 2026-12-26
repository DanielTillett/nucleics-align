/*
 * Copyright (c) 2026, Daniel Tillett
 * SPDX-License-Identifier: BSD-3-Clause
 *
 * Matched-allocation in-process C-library protein benchmark (BLOSUM62 -10/-1):
 * allocates and frees aligner/result/CIGAR structures INSIDE the timed loop for
 * BOTH parasail (16-bit AVX2 scan & striped) and Nucleics Align (default 1T,
 * linear 1T, linear 8T). Reproduces Table E3 / Supplementary Table S3.
 */
#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "nucleics_align.h"
#include "parasail.h"
#include "parasail/matrices/blosum62.h"

static char* read_fasta(const char* path, size_t* out_len) {
    FILE* f = fopen(path, "r");
    if (!f) {
        perror(path);
        exit(1);
    }
    size_t cap = 16384, len = 0;
    char* buf = malloc(cap);
    if (!buf) {
        perror("malloc");
        exit(1);
    }
    char line[4096];
    while (fgets(line, sizeof(line), f)) {
        if (line[0] == '>') continue;
        for (char* p = line; *p; p++) {
            if (*p == '\n' || *p == '\r' || *p == ' ' || *p == '\t') continue;
            if (len + 1 >= cap) {
                cap *= 2;
                buf = realloc(buf, cap);
                if (!buf) {
                    perror("realloc");
                    exit(1);
                }
            }
            buf[len++] = *p;
        }
    }
    buf[len] = '\0';
    fclose(f);
    *out_len = len;
    return buf;
}

static int cmp_dbl(const void* a, const void* b) {
    double da = *(const double*)a, db = *(const double*)b;
    return (da > db) - (da < db);
}

static double now_ms(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec * 1000.0 + ts.tv_nsec / 1e6;
}

int main(int argc, char** argv) {
    if (argc < 4) {
        fprintf(stderr, "Usage: %s <label> <fa1> <fa2> [reps=15]\n", argv[0]);
        return 2;
    }
    const char* label = argv[1];
    size_t la = 0, lb = 0;
    char* a = read_fasta(argv[2], &la);
    char* b = read_fasta(argv[3], &lb);
    int reps = (argc >= 5) ? atoi(argv[4]) : 15;
    if (reps < 1) reps = 15;

    double* t_ps_scan = calloc((size_t)reps, sizeof(double));
    double* t_ps_str = calloc((size_t)reps, sizeof(double));
    double* t_na_def = calloc((size_t)reps, sizeof(double));
    double* t_na_l1 = calloc((size_t)reps, sizeof(double));
    double* t_na_l8 = calloc((size_t)reps, sizeof(double));

    na_scoring_t* sc = na_scoring_new_preset("BLOSUM62");
    if (!sc) {
        fprintf(stderr, "Failed to load BLOSUM62\n");
        return 1;
    }

    /* 1 warm-up per mode */
    for (int r = -1; r < reps; r++) {
        double t0, t1;
        int s_scan, s_str, s_def, s_l1, s_l8;

        t0 = now_ms();
        parasail_result_t* r1 = parasail_nw_trace_scan_avx2_256_16(a, (int)la, b, (int)lb, 11, 1, &parasail_blosum62);
        parasail_cigar_t* c1 = parasail_result_get_cigar(r1, a, (int)la, b, (int)lb, &parasail_blosum62);
        s_scan = r1->score;
        parasail_cigar_free(c1);
        parasail_result_free(r1);
        t1 = now_ms();
        if (r >= 0) t_ps_scan[r] = t1 - t0;

        t0 = now_ms();
        parasail_result_t* r2 =
            parasail_nw_trace_striped_avx2_256_16(a, (int)la, b, (int)lb, 11, 1, &parasail_blosum62);
        parasail_cigar_t* c2 = parasail_result_get_cigar(r2, a, (int)la, b, (int)lb, &parasail_blosum62);
        s_str = r2->score;
        parasail_cigar_free(c2);
        parasail_result_free(r2);
        t1 = now_ms();
        if (r >= 0) t_ps_str[r] = t1 - t0;

        t0 = now_ms();
        na_aligner_t* nw1 = na_aligner_new();
        na_alignment_t* al1 = na_alignment_new();
        na_aligner_set_threads(nw1, 1);
        na_aligner_set_method(nw1, NA_METHOD_AUTO);
        na_global_align(nw1, a, la, b, lb, sc, al1);
        s_def = na_alignment_score(al1);
        na_alignment_free(al1);
        na_aligner_free(nw1);
        t1 = now_ms();
        if (r >= 0) t_na_def[r] = t1 - t0;

        t0 = now_ms();
        na_aligner_t* nw2 = na_aligner_new();
        na_alignment_t* al2 = na_alignment_new();
        na_aligner_set_threads(nw2, 1);
        na_aligner_set_method(nw2, NA_METHOD_LINEAR);
        na_global_align(nw2, a, la, b, lb, sc, al2);
        s_l1 = na_alignment_score(al2);
        na_alignment_free(al2);
        na_aligner_free(nw2);
        t1 = now_ms();
        if (r >= 0) t_na_l1[r] = t1 - t0;

        t0 = now_ms();
        na_aligner_t* nw3 = na_aligner_new();
        na_alignment_t* al3 = na_alignment_new();
        na_aligner_set_threads(nw3, 8);
        na_aligner_set_method(nw3, NA_METHOD_LINEAR);
        na_global_align(nw3, a, la, b, lb, sc, al3);
        s_l8 = na_alignment_score(al3);
        na_alignment_free(al3);
        na_aligner_free(nw3);
        t1 = now_ms();
        if (r >= 0) t_na_l8[r] = t1 - t0;

        if (s_scan != s_str || s_scan != s_def || s_scan != s_l1 || s_scan != s_l8) {
            fprintf(stderr, "SCORE MISMATCH %s: %d %d %d %d %d\n", label, s_scan, s_str, s_def, s_l1, s_l8);
            return 1;
        }
    }

    qsort(t_ps_scan, (size_t)reps, sizeof(double), cmp_dbl);
    qsort(t_ps_str, (size_t)reps, sizeof(double), cmp_dbl);
    qsort(t_na_def, (size_t)reps, sizeof(double), cmp_dbl);
    qsort(t_na_l1, (size_t)reps, sizeof(double), cmp_dbl);
    qsort(t_na_l8, (size_t)reps, sizeof(double), cmp_dbl);
    int mid = reps / 2;

    printf("%-10s  ps_scan=%.3f  ps_striped=%.3f  na_def1T=%.3f  na_lin1T=%.3f  na_lin8T=%.3f\n", label, t_ps_scan[mid],
           t_ps_str[mid], t_na_def[mid], t_na_l1[mid], t_na_l8[mid]);

    na_scoring_free(sc);
    free(t_ps_scan);
    free(t_ps_str);
    free(t_na_def);
    free(t_na_l1);
    free(t_na_l8);
    free(a);
    free(b);
    return 0;
}
