#!/usr/bin/env python3
# Copyright (c) 2026, Daniel Tillett
# SPDX-License-Identifier: BSD-3-Clause
"""Reproducible CLI comparison against Rust bitfront (v0.6.1, commit d2519eb)
on representative Waypoint-inspired simulated long-read pairs (0/-4/-6/-2,
bitfront --affine 4,6,2, 3 interleaved 1T CLI repetitions, exact optimal
score asserted on every pair).

Usage:
  python3 benchmarks/bitfront_bench.py --bitfront /path/to/bitfront [--reps 3]
"""
import argparse
import os
import re
import statistics
import subprocess
import sys
import tempfile
import time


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
    ap.add_argument("--bitfront", required=True, help="Path to built bitfront release binary")
    ap.add_argument("--reps", type=int, default=3)
    args = ap.parse_args()

    root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    nw = os.path.join(root, "bin", "needleman_wunsch")
    sys.path.insert(0, os.path.join(root, "benchmarks"))
    import waypoint_suite as ws

    wanted = {"hifi_20k_1.0%", "revio_30k_2.0%", "comp_100k_1.0%", "synth_100k_5%", "ont_100k_10%"}
    cases = [c for c in ws.CASES if c[1] in wanted]

    ver = subprocess.check_output([args.bitfront, "--version"], text=True).strip()
    print(f"=== bitfront vs Nucleics Align v2.3.0 (1T CLI comparison) ===")
    print(f"bitfront: {ver}")
    print(f"Host: {subprocess.check_output(['uname', '-a'], text=True).strip()}")
    print(f"Load: {subprocess.check_output(['uptime'], text=True).strip()}")
    print(f"Scoring: 0/-4/-6/-2 (bitfront --affine 4,6,2), {args.reps} interleaved 1T CLI reps (median ms / peak RSS MiB)")
    print()

    with tempfile.TemporaryDirectory(prefix="na_bitfront_") as td:
        for _, label, length, rate, sv_len, tandem_period, seed in cases:
            a, b = ws.make_pair(length, rate, sv_len, tandem_period, seed)
            fa1 = os.path.join(td, f"{label}_a.fa")
            fa2 = os.path.join(td, f"{label}_b.fa")
            with open(fa1, "w") as f:
                f.write(f">a\n{a}\n")
            with open(fa2, "w") as f:
                f.write(f">b\n{b}\n")

            cmds = [
                ("bitfront", [args.bitfront, "align", "-j", "1", "--no-stats", "--pairs", "--affine", "4,6,2", "--output-format", "tsv", fa1, fa2]),
                ("default",  [nw, "--printscores", "--match", "0", "--mismatch", "-4", "--gapopen", "-6", "--gapextend", "-2", "--threads", "1", "--files", fa1, fa2]),
                ("--wfa",    [nw, "--printscores", "--wfa", "--match", "0", "--mismatch", "-4", "--gapopen", "-6", "--gapextend", "-2", "--threads", "1", "--files", fa1, fa2]),
                ("--linear", [nw, "--printscores", "--linear", "--match", "0", "--mismatch", "-4", "--gapopen", "-6", "--gapextend", "-2", "--threads", "1", "--files", fa1, fa2]),
            ]
            times = {k: [] for k, _ in cmds}
            rsses = {k: [] for k, _ in cmds}
            scores = set()
            for _ in range(args.reps):
                for name, cmd in cmds:
                    dt, rss, out = run_timed(cmd)
                    times[name].append(dt); rsses[name].append(rss)
                    if name == "bitfront":
                        rows = [r for r in out.splitlines() if r.strip()]
                        hdr = rows[0].split("\t")
                        cols = rows[-1].split("\t")
                        idx = hdr.index("cost") if "cost" in hdr else (hdr.index("score") if "score" in hdr else 2)
                        sc = -int(cols[idx])
                    else:
                        sc = int(re.search(r"score:\s*(-?\d+)", out).group(1))
                    scores.add(sc)
            assert len(scores) == 1, f"{label}: score mismatch {scores}"
            sc = next(iter(scores))
            m_bf, r_bf = statistics.median(times["bitfront"]), statistics.median(rsses["bitfront"])
            m_def = statistics.median(times["default"])
            m_wfa = statistics.median(times["--wfa"])
            m_lin = statistics.median(times["--linear"])
            print(f"{label:18s} score={sc:7d} | bitfront={m_bf:7.2f} ms ({r_bf:5.1f} MiB) | "
                  f"default={m_def:7.2f} ms ({m_bf/m_def:5.2f}x) | --wfa={m_wfa:7.2f} ms ({m_bf/m_wfa:5.2f}x) | "
                  f"--linear={m_lin:7.2f} ms ({m_bf/m_lin:5.2f}x)")


if __name__ == "__main__":
    main()
