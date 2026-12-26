/*
 * Copyright (c) 2026, Daniel Tillett
 * SPDX-License-Identifier: BSD-3-Clause
 *
 * Controlled cuts-off vs cuts-on AND strict vs non-strict cut C-library
 * ablation (reproduces Supplementary Table S1 and the strict-margin ablation).
 *
 * Build (from repo root after `make`):
 *   cc -Wall -Wextra -O3 -Iinclude -Isrc/lib benchmarks/ablation_cuts.c \
 *      src/libalign.a -lm -lpthread -o /tmp/ablation_cuts
 * Usage:
 *   /tmp/ablation_cuts <fa1> <fa2> <mode> <cuts:0|1>
 *     modes: unbanded_1t | banded_1t | banded_8t | linear_1t | linear_8t | wfa_1t | strict_cmp
 */
#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "alignment.h"
#include "alignment_cuts.h"
#include "hirschberg.h"
#include "needleman_wunsch.h"

static char* read_fasta(const char* path, size_t* out_len) {
    FILE* f = fopen(path, "r");
    if (!f) {
        perror(path);
        exit(1);
    }
    size_t cap = 65536, len = 0;
    char* buf = malloc(cap);
    if (!buf) {
        perror("malloc");
        exit(1);
    }
    char line[8192];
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

static double now_ms(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1000.0 + (double)ts.tv_nsec / 1e6;
}

int main(int argc, char** argv) {
    if (argc < 5) {
        fprintf(stderr, "Usage: %s <fa1> <fa2> <mode> <cuts:0|1>\n", argv[0]);
        return 2;
    }
    size_t la = 0, lb = 0;
    char* a = read_fasta(argv[1], &la);
    char* b = read_fasta(argv[2], &lb);
    const char* mode = argv[3];
    int cuts = atoi(argv[4]);

    scoring_t sc;
    scoring_init(&sc, 1, -2, -4, -1, false, false, 0, 0, 0, 0);

    if (strcmp(mode, "strict_cmp") == 0) {
        sub_table_t tbl;
        if (!sub_table_build(&tbl, &sc, a, la, b, lb)) {
            fprintf(stderr, "sub_table_build failed\n");
            return 1;
        }
        for (int s = 0; s <= 1; s++) {
            aln_cut_t* cs = NULL;
            size_t nc = 0;
            double t0 = now_ms();
            bool ok = alignment_find_cuts(&tbl, &sc, a, la, b, lb, s != 0, 0, &cs, &nc);
            double dt = now_ms() - t0;
            size_t max_seg = 0;
            if (ok && nc >= 2) {
                for (size_t i = 1; i < nc; i++) {
                    size_t da = cs[i].a - cs[i - 1].a;
                    size_t db = cs[i].b - cs[i - 1].b;
                    size_t seg = da > db ? da : db;
                    if (seg > max_seg) max_seg = seg;
                }
            }
            printf("strict=%d ok=%d interior_cuts=%zu max_seg=%zu find_ms=%.3f\n", s, (int)ok,
                   (ok && nc >= 2) ? (nc - 2) : (size_t)0, max_seg, dt);
            free(cs);
        }
        free(a);
        free(b);
        return 0;
    }

    alignment_options_t opt;
    alignment_options_default(&opt);
    opt.cuts = (cuts != 0);
    opt.max_threads = 1;
    opt.hb_max_threads = 1;

    bool use_linear = false;
    if (strcmp(mode, "unbanded_1t") == 0) {
        opt.band = false;
    } else if (strcmp(mode, "banded_1t") == 0) {
        opt.band = true;
    } else if (strcmp(mode, "banded_8t") == 0) {
        opt.band = true;
        opt.max_threads = 8;
    } else if (strcmp(mode, "linear_1t") == 0) {
        use_linear = true;
    } else if (strcmp(mode, "linear_8t") == 0) {
        use_linear = true;
        opt.max_threads = 8;
        opt.hb_max_threads = 8;
    } else if (strcmp(mode, "wfa_1t") == 0) {
        opt.wfa_align = true;
    } else {
        fprintf(stderr, "Unknown mode: %s\n", mode);
        return 2;
    }

    alignment_t* aln = alignment_create(la + lb + 16);
    if (!aln) {
        fprintf(stderr, "OOM\n");
        return 1;
    }
    aln_error_t err;
    double t0, dt;

    if (use_linear) {
        t0 = now_ms();
        if (hirschberg_align_checked(a, b, la, lb, &sc, &opt, aln, &err) != ALN_OK) {
            alignment_fprint_error(stderr, &err);
            return 1;
        }
        dt = now_ms() - t0;
    } else {
        nw_aligner_t* nw = needleman_wunsch_new();
        if (!nw) {
            fprintf(stderr, "OOM\n");
            return 1;
        }
        nw->compact = true;
        nw->options = &opt;
        t0 = now_ms();
        if (needleman_wunsch_align_checked(a, b, la, lb, &sc, nw, aln, &err) != ALN_OK) {
            alignment_fprint_error(stderr, &err);
            return 1;
        }
        dt = now_ms() - t0;
        needleman_wunsch_free(nw);
    }

    printf("%.3f %d\n", dt, (int)aln->score);
    alignment_free(aln);
    free(a);
    free(b);
    return 0;
}
