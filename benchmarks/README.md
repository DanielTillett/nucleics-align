# Benchmarks

Run the scripts from the repository root after building the tools with `make`. For a first timing run, use `benchmarks/run.sh`. Scripts that measure peak resident memory with `/usr/bin/time` require GNU time. The genome and protein scripts download public records from NCBI.

## Choose a comparison

Compare your results with the [performance guide](../docs/performance.md) or the [manuscript](../paper/manuscript.pdf) using the same revision, scoring rules, input generator and thread count. The generators in `make_pairs.sh`, `gen_pairs.py` and `v130_bench.py` produce different sequences.

For the long-read comparison in [Supplementary Table S7](../paper/supplement.pdf), use `5029a91` and run `python3 benchmarks/waypoint_suite.py --wfa2-dir <dir> --reps 3` with a local WFA2 build. The archived log headers retain the original v2.3.0 suite name. Check the **Commit** field for the version tested.

For the single 1 Mb case in panel B, generate the pair with seed 11. Choose an unused output path for `pairs.fa`. All three commands should report a score of 746477.

```sh
python3 benchmarks/gen_pairs.py 1000000 5 11 pairs.fa
./bin/needleman_wunsch --threads 8 --printscores --file pairs.fa | tail -n 2
./bin/needleman_wunsch --threads 8 --linear --printscores --file pairs.fa | tail -n 2
./bin/needleman_wunsch --threads 8 --scoreonly --file pairs.fa
```

## Scripts

- **`benchmarks/run.sh [lengths]`** — Runs `needleman_wunsch` (`full`, `--linear`, `--scoreonly`) and `smith_waterman --maxhits 1` on simulated DNA pairs from `benchmarks/make_pairs.sh` (best of 3 runs).
- **`benchmarks/real_sequences.sh [output_dir] [threads]`** — Downloads public NCBI RefSeq and GenBank DNA genome pairs (Table 2), logs SHA-256 digests, times all modes with pinned threads (default 8), verifies identical global scores across modes, and computes full-alignment identity.
- **`benchmarks/protein_bench.sh [work_dir] [threads]`** — Downloads five public NCBI RefSeq protein orthologue pairs (TP53, POLR2A, BRCA1, MTOR, and ATM; 390–3,066 aa), logs SHA-256 digests, and benchmarks Nucleics Align under BLOSUM62 (`-10 / -1`) with score assertions (Table 5).
- **`benchmarks/gen_pairs.py <length> <div|rand> <seed> [out.fa]`** — Deterministic, platform-independent Python 3 DNA pair generator using MT19937.
- **`benchmarks/ablation.c`** — C11 library-level fresh-process ablation driver that times nine configurations (scalar 3-matrix, compact 1-byte + striped 32-bit, difference-encoded 8-bit, certified banding with 12-mer vs WFA sizing, multi-threading, linear space, and BiWFA) using `clock_gettime(CLOCK_MONOTONIC)` with peak RSS and score assertions (Figure 2a).
- **`benchmarks/compare_harness.sh [work_dir] [threads] [all|ablation|global|edlib|local]`** — Builds pinned revisions of `ksw2` (`289609b`), `WFA2-lib` (`v2.3.5` / `cf3eb92`), `edlib` (`v1.2.7` / `ec2310e`), and `SSW` (`a66636b`), then runs the fresh-process 9-configuration ablation and 5-seed comparator suite (20 kb and 50 kb affine global, 20 kb and 50 kb unit-cost edit distance vs `edlib`, and 20 kb local vs `SSW` with per-seed scores and `ssw_flag` reporting) (Figure 2 and Table 4).
- **`benchmarks/journal_bench.sh [work_dir] [threads]`** — Run after `compare_harness.sh` and `protein_bench.sh` using the same `work_dir`. Builds pinned `parasail` (`v2.6.2` / `600fb26`, AVX2 16-bit `scan` and `striped` global traceback), runs both `parasail` kernels on the five real proteins with independent BLOSUM62 CIGAR and alignment re-scoring (Table 5), re-scores cross-tool 20 kb DNA alignments (`full`, `--linear`, `--wfa`, `ksw2`, `WFA2 BiWFA`), and runs the deterministic 5 kb – 1 Mb scaling suite with matched `WFA2 BiWFA` comparisons at 100 kb – 1 Mb (Table 3).
- **`benchmarks/journal_extra.py [work_dir]`** — Benchmarks `parasail` AVX2 `scan` (`nw_trace_scan_avx2_256_16`) on the five real proteins and runs independent CIGAR and alignment re-scoring on deep BiWFA (`100 kb 1%` and `1 Mb 0.1%`).
- **`benchmarks/journal_v130_extra.sh [work_dir] [threads]`** — Runs supplementary comparator controls: in-process C protein timing vs `parasail` (`scan` and `striped`), 32-bit `parasail` global and local DNA, enclosing symmetric banded `ksw2` (`w = b + |m - n|`), `--fastlocal`, 50 kb `WFA2 BiWFA` unrelated and `--wfa` 10% and unrelated runs, `1/2/4/8/16`-thread scaling curves, and unequal-length long-indel DNA pairs (Section 4.3 and Supplementary Table S4).
- **`benchmarks/ablation_cuts.c`** — C11 library-level controlled cuts-off vs cuts-on ablation driver (`unbanded`, `banded`, `linear`, `wfa`, and `strict_cmp` strict vs non-strict cut counting) (Supplementary Tables S1 and S6A).
- **`benchmarks/protein_inproc_matched.c`** — Matched-allocation in-process C library benchmark comparing Nucleics Align (`default`, `--linear`, `--scoreonly`) against `parasail` 16-bit `scan` and `striped` on the five BLOSUM62 protein orthologues (Supplementary Table S3).
- **`benchmarks/real_and_1mb_comparators.sh <wfa2_dir> <real_data_dir>`** — Runs exact 1T `WFA2 BiWFA` (`wf_heuristic_none`) comparators and mode-to-mode path/identity diffs on all six real biological DNA genomes (Table 2), plus matched 3-seed interleaved 1T 1 Mb 1% runs with wall time and peak RSS logging (Table 3).
- **`benchmarks/waypoint_suite.py --wfa2-dir <dir> [--reps 5]`** — Reproducible 34-pair Waypoint-inspired simulated long-read and tandem-repeat benchmark (`0 / -4 / -6 / -2`, separated alternating-order 1T and 8T passes, exact `WFA2 BiWFA` `wf_heuristic_none`, score-equality assertions) (Table 6 and Supplementary Table S5).
- **`benchmarks/mtdna_rotation.py --wfa2-dir <dir> [--reps 3]`** — Downloads Human/Chimp mtDNA and *M. genitalium*, detects the $-582$ bp circular origin shift, runs cuts-off vs cuts-on banding ablation (`ablation_cuts.c`), 1T/8T CLI vs exact `WFA2 BiWFA`, and strict vs non-strict cut counting (Supplementary Table S6A–B).
- **`benchmarks/bitfront_bench.py --bitfront <bin> [--reps 3]`** — 1T CLI comparison against pinned Rust `bitfront` (`v0.6.1`, commit `d2519eb`) on five representative Waypoint-inspired pairs with exact score assertions (Supplementary Table S6C).

## Archived results

- **`benchmarks/results/pop-os-5029a91-{waypoint,corridor-batch}.txt` & `mac-m5pro-5029a91-{waypoint,corridor-batch}.txt`** — Archived logs for the certified path-following corridor, 1 Mb 4%–5% scaling, and regular-file `--scoreonly` inter-sequence batch SIMD + WFA similarity gate across `pop-os` (portable AVX2) and Apple M5 Pro (`NATIVE=1` NEON).
- **`benchmarks/results/pop-os-31a7e3e*.txt`, `pop-os-0229c1e-protein.txt`, & `mac-m5pro-0229c1e-waypoint.txt`** — Archived v2.4.0 logs (anti-diagonal 8-bit score-only corridor kernel, full-width checkpointed fallback, and inverted disjoint-*k*-mer cut index) backing the tables in [docs/performance.md](../docs/performance.md) and [README.md](../README.md).
- **`benchmarks/results/pop-os-7fcfa91*.txt`, `pop-os-v2.3.0-revision.txt`, `pop-os-v2.3.0-council.txt`, `pop-os-v2.3.0-waypoint.txt`, `mac-m5pro-v2.3.0-waypoint.txt`, `mac-m5pro-v2.3.0-r3.txt`, & `mac-m5pro-v2.3.0-bitfront.txt`** — Archived v2.3.0 manuscript logs (source under `src/` unchanged from `7fcfa91` to `v2.3.0`) backing Tables 2–6 and Supplementary Tables S1–S6. Earlier `v2.2.0`, `v2.1.0` (`935cb0d`), `v1.3.0`, and `v1.2.0` logs remain archived for historical reference.
