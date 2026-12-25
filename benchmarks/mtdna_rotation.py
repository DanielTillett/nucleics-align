#!/usr/bin/env python3
# Copyright (c) 2026, Daniel Tillett
# SPDX-License-Identifier: BSD-3-Clause
"""Reproducible Human/Chimp mtDNA circular-origin rotation and strict vs
non-strict cut certification benchmark (Supplementary Table S6A-B).

Downloads NC_012920.1 (Human mtDNA), NC_001643.1 (Chimp mtDNA), NC_000908.2,
and CP003773.1 (M. genitalium), detects the circular origin offset (-582 bp)
by 15-mer coordinate voting, runs a cuts-off vs cuts-on banding ablation via
benchmarks/ablation_cuts.c, runs 3-rep interleaved 1T exact WFA2 BiWFA vs
Nucleics Align v2.3.0, and runs strict vs non-strict cut counting.

Usage:
  python3 benchmarks/mtdna_rotation.py --wfa2-dir /path/to/WFA2-lib [--reps 3]
"""
import argparse
from collections import Counter
import hashlib
import os
import re
import statistics
import subprocess
import sys
import tempfile
import time


WFA2_WRAPPER = r'''
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include "wavefront/wavefront_align.h"

static char *read_fa(const char *path, int *out_len) {
  FILE *f = fopen(path, "r");
  if (!f) { perror(path); exit(1); }
  size_t cap = 65536, n = 0;
  char *b = malloc(cap);
  char line[8192];
  while (fgets(line, sizeof(line), f)) {
    if (line[0] == '>') continue;
    for (char *q = line; *q; q++) {
      if (*q == '\n' || *q == '\r' || *q == ' ' || *q == '\t') continue;
      if (n + 1 >= cap) { cap *= 2; b = realloc(b, cap); }
      b[n++] = (char)toupper((unsigned char)*q);
    }
  }
  b[n] = '\0';
  fclose(f);
  *out_len = (int)n;
  return b;
}

int main(int argc, char **argv) {
  if (argc != 3) return 2;
  int la = 0, lb = 0;
  char *a = read_fa(argv[1], &la);
  char *b = read_fa(argv[2], &lb);
  wavefront_aligner_attr_t attr = wavefront_aligner_attr_default;
  attr.distance_metric = gap_affine;
  attr.affine_penalties.match = -1;
  attr.affine_penalties.mismatch = 2;
  attr.affine_penalties.gap_opening = 4;
  attr.affine_penalties.gap_extension = 1;
  attr.memory_mode = wavefront_memory_ultralow;
  attr.heuristic.strategy = wf_heuristic_none;
  wavefront_aligner_t *wf = wavefront_aligner_new(&attr);
  if (!wf) { fprintf(stderr, "WFA2 alloc failed\n"); return 1; }
  int status = wavefront_align(wf, a, la, b, lb);
  if (status != 0 || !wf->cigar) { fprintf(stderr, "WFA2 fail %d\n", status); return 1; }
  printf("score=%d\n", wf->cigar->score);
  wavefront_aligner_delete(wf);
  free(a); free(b);
  return 0;
}
'''


def read_fa(path):
    hdr, seq = "", []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                hdr = line.strip()
            else:
                seq.append(line.strip().upper())
    return hdr, "".join(seq)


def write_fa(path, hdr, seq):
    with open(path, "w") as f:
        f.write(f"{hdr}\n")
        for i in range(0, len(seq), 80):
            f.write(seq[i:i + 80] + "\n")


def split_fa(pair_fa, out1, out2):
    recs, cur = [], []
    with open(pair_fa) as f:
        for line in f:
            if line.startswith(">"):
                if cur:
                    recs.append("".join(cur))
                cur = [line]
            else:
                cur.append(line)
    if cur:
        recs.append("".join(cur))
    with open(out1, "w") as f:
        f.write(recs[0])
    with open(out2, "w") as f:
        f.write(recs[1])


def run_timed(cmd):
    is_mac = sys.platform == "darwin"
    tcmd = ["/usr/bin/time", "-l", *cmd] if is_mac else ["/usr/bin/time", "-f", "RSS=%M", *cmd]
    t0 = time.perf_counter()
    p = subprocess.run(tcmd, capture_output=True, text=True, check=True)
    dt = (time.perf_counter() - t0) * 1000.0
    if is_mac:
        m = re.search(r"(\d+)\s+maximum resident set size", p.stderr)
        rss = int(m.group(1)) / (1024.0 * 1024.0) if m else 0.0
    else:
        m = re.search(r"RSS=(\d+)", p.stderr)
        rss = int(m.group(1)) / 1024.0 if m else 0.0
    return dt, rss, p.stdout


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--wfa2-dir", required=True)
    ap.add_argument("--reps", type=int, default=3)
    args = ap.parse_args()

    root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    nw = os.path.join(root, "bin", "needleman_wunsch")
    gen = os.path.join(root, "benchmarks", "gen_pairs.py")
    wfa2 = os.path.abspath(args.wfa2_dir)

    with tempfile.TemporaryDirectory(prefix="na_mtdna_") as td:
        ablc = os.path.join(td, "ablation_cuts")
        subprocess.run([
            "cc", "-O3", "-std=c11", f"-I{root}/include", f"-I{root}/src/lib", f"-I{root}/libs",
            f"{root}/benchmarks/ablation_cuts.c", f"{root}/src/libalign.a", "-lpthread", "-lm", "-o", ablc
        ], check=True)

        wsrc = os.path.join(td, "wfa2_dna.c")
        wexe = os.path.join(td, "wfa2_dna")
        with open(wsrc, "w") as f:
            f.write(WFA2_WRAPPER)
        subprocess.run([
            "cc", "-O3", f"-I{wfa2}", wsrc, f"{wfa2}/lib/libwfa.a", "-lm", "-o", wexe
        ], check=True)

        for acc in ("NC_012920.1", "NC_001643.1", "NC_000908.2", "CP003773.1"):
            subprocess.run([
                "curl", "-fsSL",
                f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={acc}&rettype=fasta&retmode=text",
                "-o", os.path.join(td, f"{acc}.fa")
            ], check=True)

        h_fa = os.path.join(td, "NC_012920.1.fa")
        c_fa = os.path.join(td, "NC_001643.1.fa")
        m1_fa = os.path.join(td, "NC_000908.2.fa")
        m2_fa = os.path.join(td, "CP003773.1.fa")

        _, h_seq = read_fa(h_fa)
        _, c_seq = read_fa(c_fa)
        votes = Counter()
        for i in range(0, len(h_seq) - 15, 5):
            j = c_seq.find(h_seq[i:i + 15])
            if j >= 0:
                votes[(j - i) % len(c_seq)] += 1
        shift, count = votes.most_common(1)[0]
        c_rot_fa = os.path.join(td, "NC_001643.1_rot.fa")
        write_fa(c_rot_fa, f">NC_001643.1_rotated_{shift}", c_seq[shift:] + c_seq[:shift])

        print(f"=== Human/Chimp mtDNA Rotation & Strict-Cut Ablation (v2.3.0) ===")
        print(f"Host: {subprocess.check_output(['uname', '-a'], text=True).strip()}")
        print(f"Load: {subprocess.check_output(['uptime'], text=True).strip()}")
        print(f"Circular origin shift: {shift} bp (= -{len(c_seq) - shift} bp, 15-mer votes={count})")
        print(f"SHA256 NC_012920.1={hashlib.sha256(h_seq.encode()).hexdigest()[:16]} NC_001643.1={hashlib.sha256(c_seq.encode()).hexdigest()[:16]}")
        print()

        print("=== PART A: Cuts-off vs Cuts-on Banding Ablation (ablation_cuts banded 1T, median of 5) ===")
        for label, cf, cuts in [
            ("as_deposited_cuts0", c_fa, "0"),
            ("as_deposited_cuts1", c_fa, "1"),
            ("rotated_cuts0",      c_rot_fa, "0"),
            ("rotated_cuts1",      c_rot_fa, "1"),
        ]:
            ts, rsses, scs = [], [], set()
            for _ in range(5):
                _, rss, out = run_timed([ablc, h_fa, cf, "banded_1t", cuts])
                parts = out.strip().split()
                ms, sc = float(parts[0]), int(parts[1])
                ts.append(ms); rsses.append(rss); scs.add(sc)
            assert len(scs) == 1
            print(f"  {label:20s}: score={next(iter(scs)):6d}  median={statistics.median(ts):6.2f} ms [{min(ts):.2f}-{max(ts):.2f}]  rss={statistics.median(rsses):6.2f} MiB")

        print()
        print("=== PART B: End-to-End 1T & 8T CLI vs Exact WFA2 BiWFA ===")
        for tag, cf in (("as_deposited", c_fa), ("origin_rotated", c_rot_fa)):
            modes = [
                ("default_1T", [nw, "--printscores", "--threads", "1", "--files", h_fa, cf]),
                ("wfa_1T",     [nw, "--printscores", "--wfa", "--threads", "1", "--files", h_fa, cf]),
                ("linear_1T",  [nw, "--printscores", "--linear", "--threads", "1", "--files", h_fa, cf]),
                ("linear_8T",  [nw, "--printscores", "--linear", "--threads", "8", "--files", h_fa, cf]),
                ("BiWFA_1T",   [wexe, h_fa, cf]),
            ]
            res = {k: [] for k, _ in modes}
            rsses = {k: [] for k, _ in modes}
            scores = set()
            id_pct = None
            for _ in range(args.reps):
                for name, cmd in modes:
                    dt, rss, out = run_timed(cmd)
                    m = re.search(r"score=(-?\d+)", out) if name == "BiWFA_1T" else re.search(r"score:\s*(-?\d+)", out)
                    scores.add(int(m.group(1)))
                    res[name].append(dt); rsses[name].append(rss)
                    if name == "default_1T" and id_pct is None:
                        aln = [l.strip() for l in out.splitlines() if l and not l.startswith("score:") and not l.startswith(">")]
                        matches = sum(1 for x, y in zip(aln[0], aln[1]) if x == y and x != "-")
                        id_pct = 100.0 * matches / len(aln[0])
            assert len(scores) == 1
            print(f"  [{tag}] score={next(iter(scores))}, identity={id_pct:.2f}%")
            for name, _ in modes:
                print(f"    {name:12s}: median={statistics.median(res[name]):7.2f} ms  rss={statistics.median(rsses[name]):6.2f} MiB")

        print()
        print("=== PART C: Strict vs Non-Strict Cut Certification (architecture-independent) ===")
        pairs = []
        for label, length, div, seed in (("20k_1%", 20000, "1", 1), ("50k_1%", 50000, "1", 1), ("1M_1%", 1000000, "1", 11)):
            pf = os.path.join(td, f"p_{label}.fa")
            fa1 = os.path.join(td, f"p_{label}_a.fa")
            fa2 = os.path.join(td, f"p_{label}_b.fa")
            subprocess.run(["python3", gen, str(length), div, str(seed), pf], check=True)
            split_fa(pf, fa1, fa2)
            pairs.append((label, fa1, fa2))
        pairs.extend([("Mgen_580k", m1_fa, m2_fa), ("HC_mt_dep", h_fa, c_fa), ("HC_mt_rot", h_fa, c_rot_fa)])
        for label, fa1, fa2 in pairs:
            out = subprocess.check_output([ablc, fa1, fa2, "strict_cmp", "1"], text=True).strip()
            print(f"  {label:10s}: {out.replace(chr(10), ' | ')}")


if __name__ == "__main__":
    main()
