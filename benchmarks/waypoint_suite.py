#!/usr/bin/env python3
# Copyright (c) 2026, Daniel Tillett
# SPDX-License-Identifier: BSD-3-Clause
"""
Reproducible 34-pair Waypoint-protocol long-read & tandem-repeat benchmark
(0 / -4 / -6 / -2, 3 interleaved repetitions per pair, exact optimal score
verified across all modes).

IMPORTANT: WFA2-lib BiWFA is compiled with EXPLICIT wf_heuristic_none
(exact BiWFA, no adaptive heuristic pruning) and verified via an in-process
C harness timed with clock_gettime(CLOCK_MONOTONIC) alongside Nucleics Align
v2.3.0 fixed modes (default 1T, --wfa 1T, --linear 1T, default 8T, --linear 8T).

Usage:
  python3 benchmarks/waypoint_suite.py --wfa2-dir /path/to/WFA2-lib [--reps 3]
"""
import argparse
import os
import random
import statistics
import subprocess
import sys
import tempfile

BASES = "ACGT"

# 34 deterministic pairs matching the reconstructed Waypoint-protocol grid:
# (bucket, name, length, err_rate, sv_len, tandem_period, seed)
CASES = [
    # 5 OrigHiFi
    ("OrigHiFi", "hifi_15k_0.2%",   15000, 0.002,   0, 0, 101),
    ("OrigHiFi", "hifi_18k_0.5%",   18000, 0.005,   0, 0, 102),
    ("OrigHiFi", "hifi_20k_1.0%",   20000, 0.010,   0, 0, 103),
    ("OrigHiFi", "hifi_22k_1.2%",   22000, 0.012,   0, 0, 104),
    ("OrigHiFi", "hifi_25k_1.5%",   25000, 0.015,   0, 0, 105),
    # 6 ExtRevio
    ("ExtRevio", "revio_16k_0.8%",  16000, 0.008,   0, 0, 201),
    ("ExtRevio", "revio_20k_1.0%",  20000, 0.010,   0, 0, 202),
    ("ExtRevio", "revio_24k_1.5%",  24000, 0.015,   0, 0, 203),
    ("ExtRevio", "revio_28k_1.8%",  28000, 0.018,   0, 0, 204),
    ("ExtRevio", "revio_30k_2.0%",  30000, 0.020,   0, 0, 205),
    ("ExtRevio", "revio_32k_1.0%",  32000, 0.010,   0, 0, 206),
    # 4 CompHiFi
    ("CompHiFi", "comp_50k_0.8%",   50000, 0.008,   0, 0, 301),
    ("CompHiFi", "comp_100k_1.0%", 100000, 0.010,   0, 0, 302),
    ("CompHiFi", "comp_250k_0.8%", 250000, 0.008,   0, 0, 303),
    ("CompHiFi", "comp_500k_0.5%", 500000, 0.005,   0, 0, 304),
    # 4 SynthLng
    ("SynthLng", "synth_30k_3%",    30000, 0.030,   0, 0, 401),
    ("SynthLng", "synth_50k_4%",    50000, 0.040,   0, 0, 402),
    ("SynthLng", "synth_80k_3%",    80000, 0.030,   0, 0, 403),
    ("SynthLng", "synth_100k_5%",  100000, 0.050,   0, 0, 404),
    # 11 ONTlong
    ("ONTlong",  "ont_20k_6%",      20000, 0.060,   0, 0, 501),
    ("ONTlong",  "ont_25k_7%",      25000, 0.070,   0, 0, 502),
    ("ONTlong",  "ont_30k_8%",      30000, 0.080,   0, 0, 503),
    ("ONTlong",  "ont_35k_8%+SV",   35000, 0.080, 500, 0, 504),
    ("ONTlong",  "ont_40k_9%",      40000, 0.090,   0, 0, 505),
    ("ONTlong",  "ont_50k_10%",     50000, 0.100,   0, 0, 506),
    ("ONTlong",  "ont_50k_10%+SV",  50000, 0.100, 500, 0, 507),
    ("ONTlong",  "ont_60k_8%",      60000, 0.080,   0, 0, 508),
    ("ONTlong",  "ont_80k_9%",      80000, 0.090,   0, 0, 509),
    ("ONTlong",  "ont_100k_10%",   100000, 0.100,   0, 0, 510),
    ("ONTlong",  "ont_100k_10%+SV",100000, 0.100, 500, 0, 511),
    # 4 Tandem (central 1/3 period-7 repeat island)
    ("Tandem",   "tandem_60k_p7_2%",  60000, 0.020, 0, 7, 601),
    ("Tandem",   "tandem_60k_p7_8%",  60000, 0.080, 0, 7, 602),
    ("Tandem",   "tandem_100k_p7_2%",100000, 0.020, 0, 7, 603),
    ("Tandem",   "tandem_100k_p7_5%",100000, 0.050, 0, 7, 604),
]

HARNESS_C = r'''
#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "nucleics_align.h"
#include "wavefront/wavefront_align.h"

static char *read_seq(const char *path, size_t *out_len) {
  FILE *f = fopen(path, "r");
  if (!f) { perror(path); exit(1); }
  fseek(f, 0, SEEK_END);
  long sz = ftell(f);
  fseek(f, 0, SEEK_SET);
  char *buf = malloc((size_t)sz + 1);
  size_t n = fread(buf, 1, (size_t)sz, f);
  fclose(f);
  while (n > 0 && (buf[n-1] == '\n' || buf[n-1] == '\r')) n--;
  buf[n] = '\0';
  *out_len = n;
  return buf;
}

static double now_ms(void) {
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return ts.tv_sec * 1000.0 + ts.tv_nsec / 1e6;
}

static int cmp_dbl(const void *a, const void *b) {
  double da = *(const double *)a, db = *(const double *)b;
  return (da > db) - (da < db);
}

static double run_biwfa(const char *a, size_t la, const char *b, size_t lb, int *out_score) {
  wavefront_aligner_attr_t attr = wavefront_aligner_attr_default;
  attr.distance_metric = gap_affine;
  attr.affine_penalties.match = 0;
  attr.affine_penalties.mismatch = 4;
  attr.affine_penalties.gap_opening = 6;
  attr.affine_penalties.gap_extension = 2;
  attr.memory_mode = wavefront_memory_ultralow;
  attr.heuristic.strategy = wf_heuristic_none; /* EXACT BiWFA: no adaptive pruning */
  attr.alignment_scope = compute_alignment;
  wavefront_aligner_t *wf = wavefront_aligner_new(&attr);
  if (!wf) { fprintf(stderr, "WFA2 alloc failed\n"); exit(1); }
  double t0 = now_ms();
  int status = wavefront_align(wf, a, (int)la, b, (int)lb);
  double t1 = now_ms();
  if (status != 0 || !wf->cigar) {
    fprintf(stderr, "WFA2 align failed status=%d\n", status);
    exit(1);
  }
  *out_score = wf->cigar->score;
  wavefront_aligner_delete(wf);
  return t1 - t0;
}

static double run_na(const char *a, size_t la, const char *b, size_t lb,
                     const na_scoring_t *sc, int mode, int threads, int *out_score) {
  na_aligner_t *al = na_aligner_new();
  na_alignment_t *res = na_alignment_new();
  na_aligner_set_threads(al, (unsigned)threads);
  if (mode == 0) na_aligner_set_method(al, NA_METHOD_AUTO);
  if (mode == 1) na_aligner_set_method(al, NA_METHOD_WFA);
  if (mode == 2) na_aligner_set_method(al, NA_METHOD_LINEAR);
  double t0 = now_ms();
  na_status_t rc = na_global_align(al, a, la, b, lb, sc, res);
  double t1 = now_ms();
  if (rc != NA_OK) { fprintf(stderr, "NA align failed rc=%d\n", (int)rc); exit(1); }
  *out_score = na_alignment_score(res);
  na_alignment_free(res);
  na_aligner_free(al);
  return t1 - t0;
}

int main(int argc, char **argv) {
  if (argc < 4) { fprintf(stderr, "Usage: %s <seqA> <seqB> <reps>\n", argv[0]); return 2; }
  size_t la = 0, lb = 0;
  char *a = read_seq(argv[1], &la);
  char *b = read_seq(argv[2], &lb);
  int reps = atoi(argv[3]);
  if (reps < 1) reps = 3;

  na_scoring_t *sc = na_scoring_new(0, -4, -6, -2);

  double t_bi[32], t_def1[32], t_wfa1[32], t_lin1[32], t_def8[32], t_lin8[32];
  if (reps > 32) reps = 32;
  int score_ref = 0;
  /* Phase 1: 1T interleaved pass (alternating order across reps to limit thermal/order bias) */
  for (int r = 0; r < reps; r++) {
    int s0 = 0, s1 = 0, s2 = 0, s3 = 0;
    if ((r & 1) == 0) {
      t_bi[r]   = run_biwfa(a, la, b, lb, &s0);
      t_def1[r] = run_na(a, la, b, lb, sc, 0, 1, &s1);
      t_wfa1[r] = run_na(a, la, b, lb, sc, 1, 1, &s2);
      t_lin1[r] = run_na(a, la, b, lb, sc, 2, 1, &s3);
    } else {
      t_lin1[r] = run_na(a, la, b, lb, sc, 2, 1, &s3);
      t_wfa1[r] = run_na(a, la, b, lb, sc, 1, 1, &s2);
      t_def1[r] = run_na(a, la, b, lb, sc, 0, 1, &s1);
      t_bi[r]   = run_biwfa(a, la, b, lb, &s0);
    }
    if (s0 != s1 || s0 != s2 || s0 != s3) {
      fprintf(stderr, "SCORE MISMATCH (1T): biwfa=%d def1=%d wfa1=%d lin1=%d\n", s0, s1, s2, s3);
      return 1;
    }
    score_ref = s0;
  }
  /* Phase 2: separate 8T pass so multi-thread heat/contention cannot perturb 1T runs */
  for (int r = 0; r < reps; r++) {
    int s4 = 0, s5 = 0;
    t_def8[r] = run_na(a, la, b, lb, sc, 0, 8, &s4);
    t_lin8[r] = run_na(a, la, b, lb, sc, 2, 8, &s5);
    if (s4 != score_ref || s5 != score_ref) {
      fprintf(stderr, "SCORE MISMATCH (8T): ref=%d def8=%d lin8=%d\n", score_ref, s4, s5);
      return 1;
    }
  }
  qsort(t_bi,   (size_t)reps, sizeof(double), cmp_dbl);
  qsort(t_def1, (size_t)reps, sizeof(double), cmp_dbl);
  qsort(t_wfa1, (size_t)reps, sizeof(double), cmp_dbl);
  qsort(t_lin1, (size_t)reps, sizeof(double), cmp_dbl);
  qsort(t_def8, (size_t)reps, sizeof(double), cmp_dbl);
  qsort(t_lin8, (size_t)reps, sizeof(double), cmp_dbl);
  int m = reps / 2;
  printf("%.2f %.2f %.2f %.2f %.2f %.2f %d %.2f %.2f %.2f %.2f\n",
         t_bi[m], t_def1[m], t_wfa1[m], t_lin1[m], t_def8[m], t_lin8[m], score_ref,
         t_bi[0], t_bi[reps - 1], t_def1[0], t_def1[reps - 1]);

  na_scoring_free(sc);
  free(a); free(b);
  return 0;
}
'''


def mutate(seq: str, err_rate: float, sv_len: int, rng: random.Random) -> str:
    """Mutate seq with substitutions (~60%) and single/short indels (~40%), plus optional SV."""
    p_sub = err_rate * 0.60
    p_del = err_rate * 0.20
    p_ins = err_rate * 0.20
    out = []
    i = 0
    n = len(seq)
    sv_pos = n // 2 if sv_len > 0 else -1
    while i < n:
        if i == sv_pos:
            i += sv_len  # 500 bp structural deletion
            if i >= n:
                break
        r = rng.random()
        if r < p_sub:
            alts = [c for c in BASES if c != seq[i]]
            out.append(rng.choice(alts))
            i += 1
        elif r < p_sub + p_del:
            i += 1
        elif r < p_sub + p_del + p_ins:
            out.append(rng.choice(BASES))
            out.append(seq[i])
            i += 1
        else:
            out.append(seq[i])
            i += 1
    return "".join(out)


def make_pair(length: int, err_rate: float, sv_len: int, tandem_period: int, seed: int):
    rng = random.Random(seed)
    if tandem_period > 0:
        flank = length // 3
        motif = "".join(rng.choice(BASES) for _ in range(tandem_period))
        mid_len = length - 2 * flank
        mid = (motif * (mid_len // tandem_period + 1))[:mid_len]
        a = "".join(rng.choice(BASES) for _ in range(flank)) + mid + "".join(
            rng.choice(BASES) for _ in range(flank)
        )
    else:
        a = "".join(rng.choice(BASES) for _ in range(length))
    b = mutate(a, err_rate, sv_len, rng)
    return a, b


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--wfa2-dir", required=True, help="Path to built WFA2-lib directory")
    ap.add_argument("--reps", type=int, default=3)
    args = ap.parse_args()

    root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    wfa2 = os.path.abspath(args.wfa2_dir)

    with tempfile.TemporaryDirectory(prefix="na_waypoint_") as td:
        src = os.path.join(td, "harness.c")
        exe = os.path.join(td, "harness")
        with open(src, "w") as f:
            f.write(HARNESS_C)
        cmd = [
            "cc", "-O3",
            f"-I{root}/include",
            f"-I{wfa2}",
            src,
            f"{root}/src/libalign.a",
            f"{wfa2}/lib/libwfa.a",
            "-lm", "-lpthread",
            "-o", exe,
        ]
        subprocess.run(cmd, check=True)

        uname_s = subprocess.check_output(["uname", "-a"], text=True).strip()
        cc_s = subprocess.check_output(["cc", "--version"], text=True).splitlines()[0].strip()
        uptime_s = subprocess.check_output(["uptime"], text=True).strip()
        commit_s = subprocess.check_output(["git", "-C", root, "rev-parse", "--short", "HEAD"], text=True).strip()
        print(f"# Nucleics Align v2.3.0 Waypoint-inspired benchmark (0,-4,-6,-2, reps={args.reps}, WFA2 BiWFA wf_heuristic_none)")
        print(f"# Host: {uname_s}")
        print(f"# Compiler: {cc_s} | Commit: {commit_s} | Load: {uptime_s}")
        print(f"{'Bucket':9s} {'Case':18s} | {'BiWFA_ex':>9s} | {'def_1T':>9s} | {'wfa_1T':>9s} | {'lin_1T':>9s} | {'def_8T':>9s} | {'lin_8T':>9s} | {'Score':>8s} | {'BiWFA[min-max]':>15s} {'def[min-max]':>15s}")

        lr_ratios_def, lr_ratios_wfa, lr_ratios_lin, lr_ratios_best = [], [], [], []
        wins_def = wins_wfa = wins_lin = 0

        for bucket, name, length, err, sv, tper, seed in CASES:
            a, b = make_pair(length, err, sv, tper, seed)
            fa = os.path.join(td, "a.txt")
            fb = os.path.join(td, "b.txt")
            with open(fa, "w") as f:
                f.write(a)
            with open(fb, "w") as f:
                f.write(b)
            out = subprocess.check_output([exe, fa, fb, str(args.reps)], text=True).strip()
            parts = out.split()
            bi, d1, w1, l1, d8, l8 = map(float, parts[:6])
            sc = parts[6]
            bi_lo, bi_hi, d_lo, d_hi = map(float, parts[7:11])
            print(f"{bucket:9s} {name:18s} | {bi:7.2f}ms | {d1:7.2f}ms | {w1:7.2f}ms | {l1:7.2f}ms | {d8:7.2f}ms | {l8:7.2f}ms | {sc:>8s} | [{bi_lo:6.2f}-{bi_hi:6.2f}] [{d_lo:6.2f}-{d_hi:6.2f}]")
            sys.stdout.flush()
            if bucket != "Tandem":
                lr_ratios_def.append(bi / d1)
                lr_ratios_wfa.append(bi / w1)
                lr_ratios_lin.append(bi / l1)
                lr_ratios_best.append(bi / min(d1, w1, l1))
                if d1 < bi: wins_def += 1
                if w1 < bi: wins_wfa += 1
                if l1 < bi: wins_lin += 1

        print(f"# POOLED 30-pair long-read 1T median vs EXACT BiWFA (wf_heuristic_none):")
        print(f"#   default 1T: {statistics.median(lr_ratios_def):.2f}x ({wins_def}/30 wins)")
        print(f"#   --wfa   1T: {statistics.median(lr_ratios_wfa):.2f}x ({wins_wfa}/30 wins)")
        print(f"#   --linear1T: {statistics.median(lr_ratios_lin):.2f}x ({wins_lin}/30 wins)")
        print(f"#   oracle best(def,wfa,lin) 1T: {statistics.median(lr_ratios_best):.2f}x")


if __name__ == "__main__":
    main()
