/*
 * Copyright (c) 2026, Daniel Tillett
 * SPDX-License-Identifier: BSD-3-Clause
 *
 * Controlled cuts-off vs cuts-on C-library ablation on 20 kb 1% DNA
 * (reproduces Table E1 / Supplementary Table S1).
 *
 * Build:
 *   cc -O3 -Iinclude -Isrc/lib benchmarks/ablation_cuts.c \
 *      src/libalign.a -lm -lpthread -o /tmp/ablation_cuts
 * Usage:
 *   /tmp/ablation_cuts <fasta_a> <fasta_b> <mode> <cuts:0|1>
 *   modes: unbanded_1t | banded_1t | banded_8t | linear_1t | linear_8t | wfa_1t
 */
#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "alignment.h"
#include "alignment_internal.h"
#include "needleman_wunsch.h"

static char *read_fasta(const char *path, size_t *out_len)
{
  FILE *f = fopen(path, "r");
  if (!f) { perror(path); exit(1); }
  size_t cap = 65536, len = 0;
  char *buf = malloc(cap);
  if (!buf) { perror("malloc"); exit(1); }
  char line[4096];
  while (fgets(line, sizeof(line), f)) {
    if (line[0] == '>') continue;
    for (char *p = line; *p; p++) {
      if (*p == '\n' || *p == '\r' || *p == ' ' || *p == '\t') continue;
      if (len + 1 >= cap) {
        cap *= 2;
        buf = realloc(buf, cap);
        if (!buf) { perror("realloc"); exit(1); }
      }
      buf[len++] = *p;
    }
  }
  buf[len] = '\0';
  fclose(f);
  *out_len = len;
  return buf;
}

int main(int argc, char **argv)
{
  if (argc < 5) {
    fprintf(stderr, "Usage: %s <fa1> <fa2> <mode> <cuts:0|1>\n", argv[0]);
    return 2;
  }
  size_t la = 0, lb = 0;
  char *a = read_fasta(argv[1], &la);
  char *b = read_fasta(argv[2], &lb);
  const char *mode = argv[3];
  int cuts = atoi(argv[4]);

  scoring_t sc;
  scoring_init(&sc, 1, -2, -4, -1, false, false, 0, 0, 0, 0);

  alignment_options_t opt;
  alignment_options_default(&opt);
  opt.no_cuts = (cuts == 0);
  opt.max_threads = 1;
  opt.hb_max_threads = 1;

  if (strcmp(mode, "unbanded_1t") == 0) {
    opt.band = ALN_BAND_OFF;
  } else if (strcmp(mode, "banded_1t") == 0) {
    opt.band = ALN_BAND_AUTO;
  } else if (strcmp(mode, "banded_8t") == 0) {
    opt.band = ALN_BAND_AUTO;
    opt.max_threads = 8;
  } else if (strcmp(mode, "linear_1t") == 0) {
    opt.linear_space = true;
  } else if (strcmp(mode, "linear_8t") == 0) {
    opt.linear_space = true;
    opt.max_threads = 8;
    opt.hb_max_threads = 8;
  } else if (strcmp(mode, "wfa_1t") == 0) {
    opt.wfa_align = true;
  } else {
    fprintf(stderr, "Unknown mode: %s\n", mode);
    return 2;
  }

  nw_aligner_t *nw = needleman_wunsch_new();
  alignment_t *aln = alignment_create(la + lb + 16);
  if (!nw || !aln) { fprintf(stderr, "OOM\n"); return 1; }
  needleman_wunsch_set_options(nw, &opt);

  struct timespec t0, t1;
  clock_gettime(CLOCK_MONOTONIC, &t0);
  int rc = needleman_wunsch_align_ex(a, b, &sc, nw, aln);
  clock_gettime(CLOCK_MONOTONIC, &t1);

  if (rc != ALN_OK) { fprintf(stderr, "align failed: %d\n", rc); return 1; }
  double ms = (t1.tv_sec - t0.tv_sec) * 1000.0 + (t1.tv_nsec - t0.tv_nsec) / 1e6;
  printf("%.3f %d\n", ms, aln->score);

  alignment_free(aln);
  needleman_wunsch_free(nw);
  free(a);
  free(b);
  return 0;
}
