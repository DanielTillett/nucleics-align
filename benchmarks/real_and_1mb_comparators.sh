#!/usr/bin/env bash
# Copyright (c) 2026, Daniel Tillett
# SPDX-License-Identifier: BSD-3-Clause
#
# Reproducible comparator benchmarks for Table 2 and Table 3 (1 Mb 1%):
#   1. Table 2 (real biological DNA genomes): 1T exact WFA2 BiWFA
#      (wf_heuristic_none) comparator + N/ambiguous base counts +
#      exact mode-to-mode path/identity differences on all 6 genomes.
#   2. Table 3 / Abstract (1 Mb 1% DNA): matched 3-repetition interleaved 1T
#      benchmark across 3 seeds (11, 12, 13) for exact WFA2 BiWFA, default,
#      --wfa, and --linear (with wall time and peak RSS logging).
#
# Usage: bash benchmarks/real_and_1mb_comparators.sh <wfa2_dir> <real_data_dir>
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
WFA2="$1"
RDIR="$2"
NW="$ROOT/bin/needleman_wunsch"
TD="$(mktemp -d)"
trap 'rm -rf "$TD"' EXIT

# Build minimal CLI wrapper for exact WFA2 BiWFA (+1/-2/-4/-1 -> WFA penalties 0,6,8,3)
cat > "$TD/wfa2_dna.c" <<'EOF'
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "wavefront/wavefront_align.h"

static char *read_fa(const char *p, int *len) {
  FILE *f = fopen(p, "r");
  if (!f) { perror(p); exit(1); }
  size_t cap = 65536, n = 0;
  char *b = malloc(cap);
  char line[8192];
  while (fgets(line, sizeof(line), f)) {
    if (line[0] == '>') continue;
    for (char *q = line; *q; q++) {
      if (*q == '\n' || *q == '\r' || *q == ' ' || *q == '\t') continue;
      if (n + 1 >= cap) { cap *= 2; b = realloc(b, cap); }
      char c = *q;
      if (c >= 'a' && c <= 'z') c = (char)(c - 32);
      b[n++] = c;
    }
  }
  b[n] = '\0';
  fclose(f);
  *len = (int)n;
  return b;
}

int main(int argc, char **argv) {
  int la, lb;
  char *a = read_fa(argv[1], &la);
  char *b = read_fa(argv[2], &lb);
  wavefront_aligner_attr_t attr = wavefront_aligner_attr_default;
  attr.distance_metric = gap_affine;
  attr.affine_penalties.match = 0;
  attr.affine_penalties.mismatch = 6;
  attr.affine_penalties.gap_opening = 8;
  attr.affine_penalties.gap_extension = 3;
  attr.memory_mode = wavefront_memory_ultralow;
  attr.heuristic.strategy = wf_heuristic_none; /* EXACT BiWFA */
  attr.alignment_scope = compute_alignment;
  wavefront_aligner_t *wf = wavefront_aligner_new(&attr);
  if (!wf) { fprintf(stderr, "WFA2 alloc failed\n"); return 1; }
  int status = wavefront_align(wf, a, la, b, lb);
  if (status != 0 || !wf->cigar) { fprintf(stderr, "WFA2 align failed status=%d\n", status); return 1; }
  int score = (la + lb + wf->cigar->score) / 2; /* cigar->score is negative penalty */
  printf("score: %d\n", score);
  wavefront_aligner_delete(wf);
  free(a); free(b);
  return 0;
}
EOF
cc -O3 -I"$WFA2" "$TD/wfa2_dna.c" "$WFA2/lib/libwfa.a" -lm -o "$TD/wfa2_dna"

python3 - "$ROOT" "$NW" "$TD/wfa2_dna" "$RDIR" "$TD" <<'PY'
import os, re, statistics, subprocess, sys, time

ROOT, NW, WFA2_EXE, RDIR, TD = sys.argv[1:]
sys.path.insert(0, os.path.join(ROOT, "benchmarks"))
from bench_common import timed_reps, seq_len

def parse_fasta_seq(path):
    s = []
    with open(path) as f:
        for line in f:
            if not line.startswith(">"):
                s.append(line.strip().upper())
    return "".join(s)

def count_ambig(seq):
    n_cnt = seq.count("N")
    other = sum(1 for c in seq if c not in "ACGTN")
    return n_cnt, other

def get_aln(cmd):
    p = subprocess.run(cmd, capture_output=True, text=True, check=True)
    lines = [l for l in p.stdout.splitlines() if l.strip()]
    a, m, b = lines[0], lines[1], lines[2]
    mat = m.count("|")
    return a, b, mat, len(m), 100.0 * mat / len(m)

print("=== PART 1: REAL GENOMES 1T COMPARATORS (WFA2 exact wf_heuristic_none) & AMBIGUOUS BASES ===")
real_pairs = [
    ("Human/Neanderthal mtDNA", "human_mt.fa", "neanderthal_mt.fa", 3),
    ("Human/Chimp mtDNA",       "human_mt.fa", "chimp_mt.fa", 3),
    ("SARS-CoV-2 Wuhan/Omicron","sars2_wuhan.fa", "sars2_omicron.fa", 3),
    ("SARS-CoV-2/SARS-CoV-1",   "sars2_wuhan.fa", "sars1.fa", 3),
    ("Mpox Ref/2022 isolate",   "mpox_ref.fa", "mpox_2022.fa", 3),
    ("M. genitalium G37/M2288", "mgen_g37.fa", "mgen_m2288.fa", 3),
]
print(f"{'Pair':26s} | {'N_A/oth':>9s} {'N_B/oth':>9s} | {'def_1T':>12s} | {'wfa_1T':>12s} | {'lin_1T':>12s} | {'BiWFA_1T':>14s} | {'eq':>2s}")
for name, f1, f2, reps in real_pairs:
    p1, p2 = os.path.join(RDIR, f1), os.path.join(RDIR, f2)
    na, oa = count_ambig(parse_fasta_seq(p1))
    nb, ob = count_ambig(parse_fasta_seq(p2))
    r_def = timed_reps([NW, "--threads", "1", "--printscores", "--files", p1, p2], reps, require_score=True)
    r_wfa = timed_reps([NW, "--threads", "1", "--wfa", "--printscores", "--files", p1, p2], reps, require_score=True)
    r_lin = timed_reps([NW, "--threads", "1", "--linear", "--printscores", "--files", p1, p2], reps, require_score=True)
    r_bi  = timed_reps([WFA2_EXE, p1, p2], reps, require_score=True)
    med = lambda rs: (statistics.median(x[0] for x in rs), statistics.median(x[2] for x in rs), rs[0][3])
    d_w, d_r, d_s = med(r_def)
    w_w, w_r, w_s = med(r_wfa)
    l_w, l_r, l_s = med(r_lin)
    b_w, b_r, b_s = med(r_bi)
    all_scores = {x[3] for rs in (r_def, r_wfa, r_lin, r_bi) for x in rs}
    assert len(all_scores) == 1, f"Real genome score mismatch for {name}: {all_scores}"
    eq = 1
    print(f"{name:26s} | {na:4d}/{oa:<4d} {nb:4d}/{ob:<4d} | {d_w:6.1f}/{d_r:5.1f} | {w_w:6.1f}/{w_r:5.1f} | {l_w:6.1f}/{l_r:5.1f} | {b_w:7.1f}/{b_r:6.1f} | {eq:2d} ({d_s})")
    sys.stdout.flush()

print("\n=== PART 2: MODE-TO-MODE TRACEBACK & IDENTITY DIFFERENCES ON REAL GENOMES ===")
for name, f1, f2, _ in real_pairs:
    p1, p2 = os.path.join(RDIR, f1), os.path.join(RDIR, f2)
    da, db, dm, dl, dp = get_aln([NW, "--threads", "1", "--pretty", "--files", p1, p2])
    wa, wb, wm, wl, wp = get_aln([NW, "--threads", "1", "--wfa", "--pretty", "--files", p1, p2])
    la, lb, lm, ll, lp = get_aln([NW, "--threads", "1", "--linear", "--pretty", "--files", p1, p2])
    print(f"{name:26s} | def={dp:.4f}% ({dm}/{dl}) | wfa_same_path={int(da==wa and db==wb)} wfa_id_diff={wm-dm:+d} | lin_same_path={int(da==la and db==lb)} lin_id_diff={lm-dm:+d}")
    sys.stdout.flush()

print("\n=== PART 3: MATCHED 3-REP INTERLEAVED 1T 1 Mb 1% (SEEDS 11, 12, 13) ===")
import gen_pairs
for seed in (11, 12, 13):
    sa, sb = gen_pairs.gen_pair(1000000, "1", seed)
    fa = os.path.join(TD, f"s{seed}_a.fa")
    fb = os.path.join(TD, f"s{seed}_b.fa")
    with open(fa, "w") as f: f.write(f">a\n{sa}\n")
    with open(fb, "w") as f: f.write(f">b\n{sb}\n")
    # Interleaved 3 reps
    times = {"wfa": [], "def": [], "lin": [], "biwfa": []}
    rss = {"wfa": [], "def": [], "lin": [], "biwfa": []}
    scores = set()
    for _ in range(3):
        for key, cmd in [
            ("wfa",   [NW, "--threads", "1", "--wfa", "--printscores", "--files", fa, fb]),
            ("def",   [NW, "--threads", "1", "--printscores", "--files", fa, fb]),
            ("lin",   [NW, "--threads", "1", "--linear", "--printscores", "--files", fa, fb]),
            ("biwfa", [WFA2_EXE, fa, fb]),
        ]:
            w, c, r, sc = timed_reps(cmd, 1, require_score=True)[0][:4]
            times[key].append(w)
            rss[key].append(r)
            scores.add(sc)
    assert len(scores) == 1, f"1 Mb score mismatch seed {seed}: {scores}"
    mw, md, ml, mb = [statistics.median(times[k]) for k in ("wfa", "def", "lin", "biwfa")]
    rw, rd, rl, rb = [statistics.median(rss[k]) for k in ("wfa", "def", "lin", "biwfa")]
    print(f"seed={seed} (score={next(iter(scores))}): wfa={mw:.1f}ms/{rw:.1f}MiB ({mb/mw:.1f}x)  def={md:.1f}ms/{rd:.1f}MiB ({mb/md:.1f}x)  lin={ml:.1f}ms/{rl:.1f}MiB ({mb/ml:.1f}x)  BiWFA_exact={mb:.1f}ms/{rb:.1f}MiB [min={min(times['biwfa']):.1f}, max={max(times['biwfa']):.1f}]")
    sys.stdout.flush()
PY
