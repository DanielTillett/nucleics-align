# Changelog

Nucleics Align is derived from Isaac Turner's
[seq-align](https://github.com/noporpoise/seq-align) (last commit dc41988,
2017). Output is the same as seq-align's, byte for byte, except for the
fixes listed under [Changes to output](#changes-to-output).

## [Unreleased]

### Added

- **Certified path-following corridor (`src/lib/alignment_corridor.h`, `src/lib/alignment_corridor.c`):**
  Partitions `A` into 512 bp disjoint pieces and computes provably admissible
  free-initial-`GAP_A` semi-global piece cost floors via an 8-mer pigeonhole
  prefilter paired with either a batched 16-bit SIMD candidate DP or a
  register-resident 2/4-piece Myers bit-parallel Levenshtein filter
  (parallelised across pthreads). Suffix sums of piece floors tightly prune
  each strip's active diagonal window around the true optimal path without
  dropping any optimal cell. Wired into `default` (`alignment_band.c`,
  preserving byte-identical canonical Gotoh tie-breaking), `--linear`
  (`hirschberg.c`, strictly capped at $O(m+n)$ checkpoint memory with OOM-clean
  result clearing and automatic fallback to Hirschberg on allocation failure),
  and `--scoreonly`.
- **Short-pair `--scoreonly` WFA similarity gate and length-bucketed inter-sequence batch SIMD (`src/lib/alignment_batch.h`, `src/lib/alignment_batch.c`, `src/lib/hirschberg.c`, `src/cli/alignment_cmdline.c`):**
  Adds `hb_wfa_likely_similar()` to skip doomed WFA probes on unrelated
  $\le 4,096$ bp single pairs, and adds a 16-bit inter-sequence batch SIMD
  scorer (8 lanes on NEON/SSE, 16 lanes on AVX2) with both a dual-chain uniform
  DNA kernel and a branchless padded general-matrix lookup kernel
  (`BLOSUM62`, `PAM`) with overflow fallback. Regular-file `--scoreonly` CLI
  runs (`--file` / `--files`, guarded by `stat` + `S_ISREG`) group short pairs
  ($\le 2,048$ letters) into 16 MiB chunks (releasing slot buffers above
  64 KiB between chunks), while pipes, FIFOs, and `--file -` remain on the
  existing streaming path.
- **Regression tests (`tests/test_corridor_batch.c`, `python/test_nucleics_align.py`):**
  15th C test suite verifying canonical byte-identical corridor traceback,
  linear/score-only corridor exactness, Myers filter parity, OOM recovery, and
  batch SIMD parity across DNA and BLOSUM62, plus a 5,000-pair multi-threaded
  and open-pipe streaming test in `python/test_nucleics_align.py`.

### Improved

- **Measured improvements (`5029a91` vs v2.4.0 / `affef06`, archived in `benchmarks/results/{pop-os,mac-m5pro}-5029a91-{waypoint,corridor-batch}.txt`):**
  - 1 Mb 5% divergence (`+1/-2/-4/-1`, `pop-os`, 8T): `--linear` **30,630.6 ms → 1,689.9 ms** (**18.1× faster**; **767.0 ms** on Apple M5 Pro), `--scoreonly` **23,671.6 ms → 1,164.1 ms** (**20.3× faster**; **475.3 ms** on M5 Pro), canonical `default 8T` **1,736.9 ms** (`pop-os`) / **796.1 ms** (M5 Pro).
  - Waypoint-inspired 30-pair long-read 1T median vs exact `WFA2 BiWFA` (`wf_heuristic_none`): `pop-os` `default` **1.53× → 2.02×** (27/30 wins, `--linear` **1.26× → 1.95×**, oracle **1.79× → 2.53×**; `ont_100k_10%` `504.2 → 184.5 ms`, **5.72× faster** than exact BiWFA); Apple M5 Pro `default` **1.78× → 2.10×** (26/30 wins, `--wfa` **1.82× → 2.16×**, `--linear` **0.95× → 1.67×**, oracle **2.13× → 2.61×**; `ont_100k_10%` `229.9 → 123.6 ms`, **5.92× faster** than exact BiWFA).
  - `--scoreonly --file` batch SIMD (`DNA 150bp unrel x4000`): `pop-os` 1T **297.6 → 16.1 ms** (**18.52×**), 8T **45.2 → 7.7 ms** (**5.86×**); Apple M5 Pro 1T **197.7 → 17.9 ms** (**11.06×**), 8T **51.5 → 8.6 ms** (**5.97×**).
  - `--scoreonly --file` batch SIMD (`BLOSUM62 300aa x2000`): `pop-os` 1T **148.8 → 65.8 ms** (**2.26×**), 8T **18.6 → 13.8 ms** (**1.35×**); Apple M5 Pro 1T **120.9 → 48.5 ms** (**2.49×**), 8T **19.5 → 12.5 ms** (**1.55×**).

## 2.4.0 - 26 Dec 2026

### Improved

- **Register-resident zero-lazy-F anti-diagonal 8-bit score-only kernel (`src/lib/alignment_adiag.inc`, `src/lib/alignment_kernel.c`):**
  Sweeps validated peeled-edge equivalence-class checkpointed corridors along
  anti-diagonals in 64-row slabs (32-row slabs when pipelined across threads)
  with zero lazy-F loop, keeping the steady-state sweep wholly in SIMD
  registers (4 vectors on ARM64 NEON, 2 vectors on x86-64, 1 vector for
  32-row MT AVX2 slabs) and lowering `adiag_max()` to single-instruction
  `vpmaxsb` / `smax.16b` while using `__builtin_memcpy` to avoid
  `_FORTIFY_SOURCE` PLT calls inside GCC `target_clones`. Traceback strips and
  Lemma 4(1) replays continue on the contiguous-row striped kernel
  (`alignment_fill_diff_8()`), preserving byte-identical canonical Gotoh
  tie-breaking.
- **Full-width checkpointed strip corridor (`src/lib/alignment_band.c`):**
  When `band_first_width()` or `band_plan()` declines a narrow band and
  `mn > band_keep_max()`, `alignment_fill_banded()` runs one full-width
  checkpointed strip pass (`strip ~= sqrt(12 * len_j)`) and replays visited
  strips via Lemma 4(1), avoiding multi-gigabyte `mn`-byte traceback
  allocations while preserving byte-identical canonical Gotoh traceback. Also
  adds overflow-checked `SIZE_MAX / sizeof(score_t)` guards on checkpoint
  allocation and growth for 32-bit platforms.
- **Inverted disjoint-*k*-mer witness index (`src/lib/alignment_cuts.c`):**
  Replaces the `|B|` overlapping *k*-mer hash table with a 10–14× smaller
  inverted table over `A`'s `|A|/k` disjoint *k*-mers backed by a 1-bit
  per-bucket prefilter, streaming `B` once to track unique vs multi-copy hits.
- **Measured improvements (`31a7e3e` vs `v2.3.0` / `7fcfa91`, archived in `benchmarks/results/pop-os-31a7e3e*.txt` and `mac-m5pro-0229c1e-waypoint.txt`):**
  - 50 kb unrelated `default` (`pop-os`, 5-seed median): **2,392–2,403 MiB → 63.3–64.0 MiB** (**37.8× less RAM**); Apple M5 Pro 1T **2.69× faster** (`31.5× less RAM`).
  - Human vs Chimp mtDNA `full` (`pop-os`, 8T): **268.8 MiB → 13.0 MiB** (**20.7× less RAM**, `49.57 → 44.77 ms`).
  - 1 Mb 0.1% (`pop-os`, 8T): **86.7–92.1 ms / 38 MiB → 45.9–50.0 ms / 10–11 MiB** (**1.8–1.9× faster**, **3.5–3.8× less RAM**, now faster than `WFA2 BiWFA` `80.4 ms`).
  - 1 Mb 1% (`pop-os`, 8T): `--wfa` **125.8 → 83.9 ms**, `full` **146.0 → 105.2 ms**, `--linear` **168.8 → 126.8 ms** in **10–11 MiB** (**3.5–3.8× less RAM**, **33.2–50.2× faster** than `WFA2 BiWFA`).
  - 197 kb Mpox (`pop-os`, 8T): **17.6–18.1 ms / 10.9 MiB → 10.2–10.9 ms / 3.9–4.1 MiB** (**1.7× faster**, **2.7× less RAM**).
  - 580 kb *M. genitalium* `--linear` (`pop-os`, 8T): **134.9 ms / 35.7 MiB → 105.6 ms / 10.2 MiB** (**1.28× faster**, **3.5× less RAM**).
  - Waypoint-inspired 30-pair long-read 1T median vs exact `WFA2 BiWFA` (`wf_heuristic_none`): `pop-os` `default` **1.37× → 1.53×** (`27/30` wins, `--wfa` **1.62×**); Apple M5 Pro `default` **1.38× → 1.78×** (`23/30` wins, `--wfa` **1.82×**, `ont_100k_10%` `448.6 → 229.9 ms`, **3.15× faster** than exact BiWFA).

## 2.3.0 - 24 Dec 2026

### Improved

- **Parallel recursive Hirschberg divide-and-conquer (`src/lib/hirschberg.c`):**
  Runs independent left and right recursive subproblems concurrently via
  `hb_diff_parallel()` when at least two pass threads are available and both
  subproblems meet or exceed `HB_THREAD_CELLS` cells (guarded by
  `#ifdef HB_STRIPED`, falling back to the serial path on allocation or thread
  creation failure).
- **Shortened and fused difference-encoded SIMD kernels (`src/lib/hirschberg_pass.c`, `src/lib/alignment_diff.inc`, `src/lib/alignment_kernel.c`):**
  Shortens the loop-carried `vf` dependency chain in `hb_block_pass_diff8()`
  and the `cb` dependency chain in `alignment_fill_diff()`, tightens the
  `alignment_band_diff_bits()` range guard to `floor - E - U >= INT_MIN`, and
  fuses Pass 1 and Pass 2 into single-pass sweeps over `k = 1..seg-1` in both
  kernels (eliminating `cm`/`ca` scratch buffers in `alignment_fill_diff()` and
  `cD` in `hb_block_pass_diff8()`).
- **Certified column windows for strip traceback replay (`src/lib/alignment_band.c`, `src/lib/needleman_wunsch.c`, `src/lib/smith_waterman_rect.c`, `src/lib/alignment.h`, `src/lib/alignment_kernel.c`):**
  Tracks the exact remaining score during checkpointed band and Smith-Waterman
  strip traceback and restricts replay to columns whose score upper bound can
  reach the entry cell, preserving identical canonical tie-breaking and
  `NO_SIMD=1` compatibility.
- **Measured speed-ups on `pop-os` (`7fcfa91` vs v2.2.0, AMD Ryzen 7 5700G, GCC 13.3.0 `-O3`):**
  - 50 kb 10% `--linear` (8T): `136.9 ms -> 57.65 ms` (**2.37× faster**)
  - 50 kb unrelated `--linear` (8T): `191.0 ms -> 92.40 ms` (**2.07× faster**; **107.6× faster** than single-threaded `WFA2 BiWFA`)
  - 50 kb 10% `default` (1T): `329.7 ms -> 195.52 ms` (**1.69× faster**)
  - 20 kb 10% local `smith_waterman --maxhits 1` (8T): `117.1 ms -> 63.27 ms` (**1.85× faster**, `22.8 -> 14.1 MiB` RSS)
  - 580 kb *M. genitalium* `--linear` (8T): `226.79 ms -> 134.91 ms` (**1.68× faster**)
  - 1 Mb 5% `--linear` (8T): `42.18 s -> 29.83 s` (**1.41× faster**)
  - Archived in `benchmarks/results/pop-os-7fcfa91*.txt`.
- **Documentation and manuscript updated for v2.3.0:**
  - Updated `README.md`, `docs/`, `benchmarks/README.md`, `paper/manuscript.md`,
    `paper/manuscript.tex`, `paper/manuscript.pdf`, and publication figures
    (`paper/make_figures.py`, `paper/figures/*.{svg,pdf,png}`) with v2.3.0
    algorithms and `pop-os` benchmarks.

### Added

- **Expanded unit-test suite (`tests/test_independent.c`, `tests/test_v2_api.c`, `tests/cli/cases`):**
  Added 38 tests (5 internal C suites with independent naive DP cross-checks
  and OOM sweeps, 4 public API test groups, and 29 CLI fixtures), raising line
  coverage from 94.4% to 96.0% (+169 lines; `na_api.c` 88.0% -> 97.6%,
  `nw_cmdline.c` 95.1% -> 100.0%).

## 2.2.1 - 20 Dec 2026

### Fixed

- **Result buffer cleared on every global alignment error path (`src/lib/needleman_wunsch.c`, `src/lib/alignment_wfa.c`, `src/lib/na_api.c`):**
  `_nw_cuts()`, `alignment_wfa_align()`, and `needleman_wunsch_align_checked()`
  (plus defensive clearing in `na_global_align()`) now always reset `result` to
  `length = 0`, `score = 0`, and NUL-terminated empty strings on any non-`ALN_OK`
  status, eliminating partial unterminated output after `NA_ERR_NOMEM`.
- **Reject embedded NUL bytes on final line without trailing newline (`src/cli/cli_seqio.c`):**
  Pre-fills each `<= 4 KB` `fgets()`/`gzgets()` chunk with a non-NUL sentinel so
  an embedded NUL byte on the final line at EOF (with or without a trailing
  newline) is reported as `"input contains a NUL byte"` instead of silently
  truncating the sequence.
- **Guard `--fastlocal` against literal `'-'` characters (`src/lib/smith_waterman_rect.c`):**
  Declines `sw_align_fast_rect()` when either hit slice contains a literal `'-'`
  so `_sw_verify_local_hit()` and fast-hit cell masking never confuse input
  `'-'` bytes with gap symbols, falling back to exact canonical DP masking.
- **Static-analysis and lint fixes (`src/lib/`, `src/cli/`, `tests/`, `benchmarks/`):**
  Guarded `alignment_try_create()` against `ROUNDUP2POW()` wraparound, fixed
  widening casts in `alignment_myers.c` and `alignment_wfa.c`, explicit
  `memcmp() != 0` in `hirschberg_pass.c`, const-correctness / overflow-checked
  `realloc()` / `NULL` guard / `format(printf)` attributes in CLI modules,
  removed `-Wcast-qual` in `alignment_scoring_parse.c`, converted 63 test
  helpers to `static`, added `NULL` guards in test fixtures, and removed unused
  benchmark imports.

### Added

- **Copyright and SPDX headers across the codebase:**
  Added `Copyright (c) 2026, Daniel Tillett` and
  `SPDX-License-Identifier: BSD-3-Clause` headers across 90 source, header,
  test, example, wrapper, and script files while preserving existing
  `original author: Isaac Turner` attributions.
- **Regression tests (`tests/test_regressions.c`):**
  Added OOM-clearing sweeps for certified cuts and recursive BiWFA plus a
  literal-`'-'` `fast_local` decline test.

## 2.2.0 - 19 Dec 2026

### Added

- **Certified interior waypoint cuts (`src/lib/alignment_cuts.h`, `src/lib/alignment_cuts.c`):**
  Splits long similar global alignments into independent exact sub-problems at
  provably optimal interior match cut points before matrix, linear-space, or
  wavefront DP (`alignment_find_cuts()`). Uses an exact open-addressing `k`-mer
  hash map, an `O(n log n)` longest-increasing-subsequence anchor chain, a
  narrow banded Gotoh pilot, and a disjoint-`k`-mer directional residual
  potential certificate (`sigma = gamma` or `sigma = 0`), requiring a strict
  cut margin (`> 0`) for canonical `AUTO` Gotoh traceback (so every
  equal-scoring tie-break remains byte-identical to scalar DP) and a non-strict
  margin (`>= 0`) for `--wfa`, `--linear`, and `--scoreonly`. Small segments
  (`<= 64 x 64`) use a stack-allocated scalar canonical kernel
  (`_nw_small_canonical()`), and explicit `--wfabudget` overrides bypass cut
  splitting so caller budgets remain strict.
- **Unit test suite `tests/test_cuts.c`:**
  13th test suite verifying certified cut decomposition against full scalar
  Gotoh across random mutations, block indels, repeats, free-gap flags,
  canonical tie-breaking, explicit WFA budgets, and OOM fallbacks (over 11.3M
  total assertions across all 13 suites).

### Improved

- **10x–30x faster similar global alignments (20 kb – 1 Mb & real genomes):**
  On `pop-os` (AMD Ryzen 7 5700G, default `make`, 8 threads), certified
  interior cuts cut 1 Mb 1% `full` from `3,062.0 -> 149.0 ms` (20.6x faster,
  `296 -> 38 MiB`), `--wfa` from `3,814.6 -> 127.8 ms` (29.8x faster, 31.0x
  faster than single-threaded `WFA2 BiWFA`'s `3,959.9 ms`), and `--linear` from
  `3,964.7 -> 165.9 ms` (23.9x faster). On 50 kb 1% (1 thread), `--wfa` drops
  from `41.8 -> 7.25 ms`, `default` from `67.4 -> 8.00 ms`, and `--linear` from
  `116.8 -> 8.33 ms`, beating `WFA2 BiWFA` (`17.78 ms`) in every mode. On real
  580 kb *M. genitalium* genomes, `full` drops from `1,680.6 ms / 3,234 MiB` to
  `226.2 ms / 59.8 MiB` (7.4x faster, 54x less RAM) and `--wfa` drops from
  `2,576.7 -> 213.0 ms` (12.1x faster).
- **256 MiB band checkpointing cap & loaded-strip fast path (`src/lib/alignment_band.c`):**
  Caps banded DP traceback storage at `min(phys_mem / 4, 256 MiB)` instead of
  allocating up to a quarter of system RAM, switching automatically to
  one-strip-at-a-time checkpointed refills with an `O(1)` loaded-strip fast
  path in `alignment_trace_load()`. On `pop-os`, 50 kb 10% `default` drops from
  `498.3 ms / 558.8 MiB` to `329.7 ms / 26.3 MiB` (1T, 21x less RAM and 1.5x
  faster from cache locality), and 100 kb 5% `full` drops from
  `415.3 ms / 1,141 MiB` to `209.7 ms / 69 MiB` (16.5x less RAM, 2.0x faster).
- **ARM64 NEON hybrid WFA extension, ring reuse & tightened termination (`src/lib/alignment_wfa.c`):**
  Added a hybrid 8-byte GPR / 16-byte little-endian NEON match-extension loop
  on ARM64, hoisted forward/reverse wavefront ring buffers for reuse across
  `biwfa_rec()` divide-and-conquer levels (`wf_ring_reset()`), and tightened
  BiWFA inner/outer termination bounds.
- **32-byte logical SIMD lanes for ARM64 NEON Hirschberg (`src/lib/hirschberg_internal.h`, `src/lib/hirschberg_pass.c`):**
  Doubled 8-bit difference-encoded Hirschberg vector width (`HB_VL8 = 32`,
  matching AVX2 lane count via paired NEON registers with 32-byte aligned
  buffers and overflow-checked sizing), speeding up single-threaded `--linear`
  on 60–100 kb 8–10% ONT reads on Apple M5 Pro by ~1.62–1.68x (e.g., 100 kb
  10% ONT: `1,637.5 -> 975.0 ms`).

## 2.1.0 - 12 Dec 2026

### Improved

- **Seed-guided banding & strip fill (`src/lib/alignment_seeds.c`, `src/lib/alignment_band.c`):**
  Early repeat cutoff in `seeds_find()` eliminates worst-case quadratic scans on
  repetitive/homopolymer inputs; `seeds_index_b()` replaces `qsort()` with an
  `O(n)` 11-bit stable LSD radix sort; `seeds_row()` uses a monotonic cursor and
  reusable per-`seeds_t` scratch buffers; forward kept strips (`y1 < len_j`)
  skip discarded traceback byte computation (`score_only`).
- **Vectorized & bidirectional WFA score-only (`src/lib/alignment_wfa.c`, `src/lib/hirschberg.c`):**
  `alignment_wfa_score()` now uses vectorized `wf_step()` and a bidirectional
  meet-in-the-middle path with 32-byte AVX2 match extension for `len_a > 4096`.
  Eligible affine `--scoreonly` (`hb_score()`) dispatches through budgeted WFA,
  and `hb_align()` / `hb_diff()` use a budgeted WFA root score to seed the
  initial lower bound (300 kb 0.1% `--scoreonly`: 141.9 -> 11.2 ms, 12.7x).
- **Peeled-edge 8-bit/16-bit difference-encoded banded NW (`src/lib/alignment_diff.inc`, `src/lib/alignment_band.c`, `src/lib/alignment_kernel.c`):**
  Banded NW strips peel row `y0` and column `c0 + 1` in exact 32-bit scalar,
  validate band-safe difference bounds, and run the 8-bit (DNA, 4x SIMD lanes)
  or 16-bit (BLOSUM62, 2x lanes) difference kernel on the interior while
  preserving byte-identical canonical traceback (50 kb 10% `full`: 1,308 ->
  128 ms on 16c/32t, 10.2x; 1-thread: 1,655 -> 357 ms, 4.6x).
- **Certified exact banded Smith-Waterman (`src/lib/smith_waterman_rect.c`, `src/lib/alignment_kernel.c`):**
  Large single-hit compact Smith-Waterman runs use a budgeted WFA lower bound
  `L` to certify an exact diagonal band `[qt - n, m - qt]` (`R = L - smax - 2P`,
  `qt = 1 + (R - 1)/smax`) that preserves exact optimal score and canonical
  traceback bytes (100 kb 1% `sw --maxhits 1`: 1,559 -> 185 ms, 8.4x).
  Opt-in `--fastlocal` uses the tighter `[q - n, m - q]` band for both forward
  and reverse scans (100 kb 1%: 1,055 -> 166 ms, 6.4x).
- **8-bit diff & peeled-edge banded Hirschberg + banded Myers split rows (`src/lib/hirschberg_pass.c`, `src/lib/alignment_myers.c`):**
  Added 8-bit Suzuki-Kasahara difference-encoded Hirschberg passes
  (`hb_block_pass_diff8()`), peeled-edge banded strips with A\*PA2
  computational-volume narrowing in `hb_pass_banded()`, and banded unit-cost
  Myers split rows (`alignment_myers_row_banded()`) for `--linear` (50 kb 1%
  unit-cost `--linear`: 87.1 -> 24.1 ms, 3.6x).
- **Threading & single-block overhead (`src/lib/alignment_kernel.c`, `src/lib/alignment.c`):**
  Added a zero-overhead single-block fast path in `alignment_fill_blocks()`,
  lane-width-aware strip threading thresholds, 64-byte aligned synchronization
  arrays (`aln_done_t`, `hb_boundary_t`), and a reusable per-aligner worker
  thread team (`aln_pool_t`).

## 2.0.0 - 26 Nov 2026

### Added

- A public C11 / C++ API, `include/nucleics_align.h`: opaque scoring,
  aligner and result objects (`na_scoring_t`, `na_aligner_t`,
  `na_alignment_t`), global and local alignment and scores, the scoring
  file formats from memory, and status codes in place of `exit()`. See
  [docs/library.md](docs/library.md)
- `libalign.a` is the library alone: the sources are split into `src/lib`
  (the library, which needs only pthreads) and `src/cli` (the tools, which
  add zlib), and the bundled `libs/` submodules are gone

### Fixed (25 Nov 2026 review)

- Smith-Waterman: a failed checked alignment drops the previous pair's
  hits; the index of later hits is sized to the cells that qualify, not
  the whole matrix; gaps scoring above 0 are refused
- Out of memory on the fast paths is reported as such; per-block thread
  state is on the heap, and threads are capped at 4096
- Public API: `na_score_alignment()` scores free start and end gaps as the
  aligner does; `na_scoring_set_flags()` checks its flags before changing
  anything
- Tools: input that cannot be read in pairs ends with a failure status;
  the sequence reader is stricter (plain-text trimming, NUL bytes, FASTQ
  shape); option values are not taken for options, `--` ends the options,
  and `--maxhits` and `--minscore` are range-checked; `--stdin` reads
  through standard input itself; `--printmatrices` refuses
  `--linearfallback`
- Perl and Python wrappers: sequences the tools would read as headers are
  refused, `smith_waterman` restarts after an error, and single-pair calls
  finish the run

### Improved

- Band strips are narrowed further by seeds (`src/lib/alignment_seeds.c`):
  words of `a` with no exact copy in `b` each cost an error, and matched
  words on different diagonals cost gap letters, the gap-chaining seed
  heuristic of A\*PA (Groot Koerkamp & Ivanov 2024) with affine scores as
  penalties. Strips also get shorter as they get narrower. The alignment is
  unchanged; `alignment_seeds_enabled` and `alignment_seed_length` are the
  tuning and test hooks. Band strips split into smaller thread blocks
  (`alignment_band_block_min_cols`, `alignment_band_block_min_cells`).
  1 Mb at 1%: 6.2 -> 3.1 s on 8 threads with a third of the CPU; 200 kb at
  1%: 0.62 -> 0.30 s and 657 -> 128 MB (same alignments)

### Fixed

- Builds without the SIMD kernels (a compiler without
  `__builtin_shufflevector`, or `make NO_SIMD=1`, new, which defines
  `ALN_NO_SIMD` and also leaves out the AVX2 wavefront extension) compile
  and link again: `alignment_grow_capacity()` and the `ALN_TARGET_CLONES`
  fallback were declared only under `ALN_STRIPED`. CI now runs the
  scalar-only build with the sanitisers
- `hirschberg_simd_available()` takes the options to answer for (NULL: the
  defaults); it read the process-wide `alignment_striped_enabled` whatever
  the aligner's options said
- The unchecked aligners `needleman_wunsch_align()`,
  `hirschberg_align_opts()` and `hirschberg_score_opts()` are now the
  `*_checked()` forms plus the printed error and `exit()`, so they make
  the same checks: the linear-space pair gains the sequence-length guard,
  and Needleman-Wunsch reports a pair the scoring lacks with the aligners'
  message instead of `scoring_lookup()`'s. `smith_waterman_align()` keeps
  skipping the checks on purpose: the test suite compares the full,
  compact and rectangle fills through it under gaps scoring 0 or above,
  which the checked form refuses
- Perl: a tool still running at a read timeout is terminated before it is
  waited for (the modules could hang in `waitpid`), and a write to a tool
  that has gone fails quietly instead of `SIGPIPE` ending the caller
- `benchmarks/compare_harness.sh`, `journal_v130_extra.sh`, `ablation.c`
  and `percore.c` built against the `libs/` tree removed in v2.0
- The Makefile probed the compiler for `-falign-loops` once per recipe
  (`OPT` is now `:=`); `.gitignore` covers the `src/lib` and `src/cli`
  dependency files
- README: the 1 Mb 0.1% `--wfa` figure now matches `docs/performance.md`
  (160.7 ms / 11 MiB)

### Changed

- Benchmarks: the harnesses share `benchmarks/bench_common.sh` (build and
  GNU `time` checks, the machine header, NCBI downloads) and
  `benchmarks/bench_common.py` (one GNU `time` runner with median and best
  summaries, SHA-256, FASTA reading, alignment and CIGAR re-scoring) in
  place of five runners, three digest helpers and two copies each of the
  rest. `journal_extra.py` takes the work directory as its argument. The
  same sequences, scores and digests as before; `protein_bench.sh` now
  checks for GNU `time` too, and `journal_v130_extra.sh` logs the Python
  version with the rest of its header
- Perl: `NeedlemanWunsch.pm` and `SmithWaterman.pm` share a base package,
  `perl/NucleicsAlign/Tool.pm` (options, starting, writing to, reading from
  and stopping the tool, the sequence checks), which they load from beside
  themselves. Their methods and messages are unchanged, except that both
  now warn by the tools' own rule (both of `match` and `mismatch` or
  neither, but `match` may come alone with `nomismatches`), so
  `NeedlemanWunsch` no longer warns about `match` alone with
  `nomismatches`. A tool that stops answering is timed out and terminated,
  and killed outright if it ignores that, so it can never hang the caller;
  `perl/test.pl` checks this for both modules and for the empty-sequence
  path
- One parser for the scoring file formats, in the library
  (`scoring_parse_matrix()`, `scoring_parse_pairs()`,
  `scoring_parse_strerror()` in `alignment_scoring.h`): the public API's
  `na_scoring_parse_*()` and the tools' `--substitution_matrix` and
  `--substitution_pairs` read through it. It is the tools' grammar, as
  before: a matrix score is read as a number prefix (`strtol()`) with the
  separator or the end of the row checked after it, and a pairs score
  must be the rest of its line. So the public API (new in this release)
  now reads files exactly as the tools do, with their messages. Two
  differences for the tools: a matrix file with headings and no rows is
  refused ("No rows in matrix") instead of being accepted empty, and a
  NUL byte ends its line's text, where the old line reader stopped reading
  the file at a line starting with one. A damaged gzip file still reports
  a parse error on a line before the damage first, then the read error.
  Loads are transactional. `align_scoring_load_*()` take the case setting
  from the scoring
- The banded compact fill (`alignment_fill_banded()`) runs as its phases:
  the cost model (`band_cost_init()`, `band_first_width()`), the plan of a
  band's strips (`band_plan()`), their room (`band_alloc()`) and the strip
  fill (`band_fill_strips()`), and `seeds_build()` as its (classes, seed
  length, the index of b, the seeds' copies, the chains), with one
  interpolation for sampled rows. Same alignments, timed the same
- The linear-space passes and the wavefront aligner pass argument
  structs (`hb_block_args_t`, `hb_pass_args_t`; `wf_dir_t`, `biwfa_ctx_t`,
  `biwfa_sub_t`, `biwfa_meet_t`) where 15 to 20 arguments went before; the
  kernels copy the fields to locals at entry. Same output; timed the same
  on 200 kb linear-space and banded fills and on wavefront alignment
- The tools' option parser is a table: one entry per option with its
  name, how many values it takes, which tool takes it and a handler, so
  the "only valid with" and "requires an argument" checks are made once,
  in one place. The same options, values, messages and exit statuses as
  before (every command line fixture is unchanged)
- The unit tests are one file per subject (`tests/test_*.c`, twelve
  suites) on a shared harness (`tests/test_common.h`): one random
  generator reseeded for every test from the run's seed and the test's
  name, so `NUCLEICS_ALIGN_TEST_SEED` repeats a run and a failing test
  repeats on its own; the library's tuning globals saved before and
  restored after each test, with a note for any a test left changed; one
  random sequence generator, mutator and alignment comparison in place of
  three or four each; a failed assertion names its test. The v1.3.0
  targeted tests (`tests/test_v130.c`) are folded into the suites. The
  unit tests no longer link the command line objects or zlib: the
  scoring-file loader and the option parsers' ranges are pinned by the
  command line fixtures instead, which gain cases for `--help`,
  `--fastlocal`, `--wfabudget`, `--threads 0` and out-of-range values
- `NA_VERSION_STR` is built from `NA_VERSION_MAJOR/MINOR/PATCH`, and
  `NA_VERSION_NUMBER` (0x020000) is new, for `#if` checks. The unused
  `NUCLEICS_ALIGN_VERSION` and `NUCLEICS_ALIGN_VERSION_STR` macros are gone,
  as are the unused `scoring_print()`, `alignment_colour_print_against()`
  and `alignment_print_spacer()` (the `f`-variants taking a `FILE *` stay)
- `scoring_try_lookup()` (new) returns false for a pair the scoring does not
  cover; `scoring_lookup()` wraps it and exits as before. The public API no
  longer reaches an `exit()` through `na_scoring_lookup()` or
  `na_score_alignment()`
- Internal tidying with no change in output: `sub_table_t` records its
  highest and lowest score (`smax`, `smin`) once, in place of five loops;
  `alignment_options_resolve()`, `alignment_lane_bits()`,
  `alignment_striped_applies()`, `band_strip_rows()`, `sw_trace_step()` and
  `sw_describe()` replace three to five copies each; the scoring-text
  parsers share one failure path; the three `na_*` aligner calls share one
  argument check

## 1.3.0 - 24 Nov 2026

### Added

- `needleman_wunsch --wfabudget <n>` (`alignment_wfa_budget`): configurable
  diagonal-update cap for `--wfa` BiWFA, separate from `alignment_band_wfa_budget`
- `smith_waterman --fastlocal` (`smith_waterman_fast_rect`): opt-in best-hit
  reconstruction for single-hit compact runs (`--maxhits 1`) using forward and
  reverse $O(|B|)$-memory scans to locate a joint optimal start/end pair,
  followed by BiWFA or linear-space alignment and exact local score + strict
  positive-prefix verification (automatic fallback to exact Gotoh on mismatch;
  default Gotoh tie-breaking unchanged)
- Ukkonen exponential diagonal banding in `alignment_myers_score()` and
  `alignment_myers_score_banded()`, plus full-row `alignment_myers_row()` wired
  into single-threaded unit-cost Hirschberg (`--linear`)
- `alignment_sw_scan_hint()` to skip narrow 8/16-bit lane retries when a lower
  bound on the optimal score is already known

### Improved

- BiWFA (`src/alignment_wfa.c`): fixed `wf_compute_interior` pointer-offset UB
  and candidate bounds-check order, added reusable all-`WFA_NONE` null
  wavefront for empty sources, added leading/trailing `WFA_NONE` trimming
  (`wf_trim`), `gcd(px, po, pe)` penalty normalisation, 32-byte sentinel
  padding on forward and reversed buffers, runtime-dispatched 32-byte AVX2
  match extension, and empty-ring bailout (~2.0–2.3x faster on 20 kb–1 Mb DNA)
- Multi-threaded wave synchronisation (`alignment.c`, `hirschberg.c`): replaced
  unbounded `sched_yield()` spin-waits with bounded 512-`pause` spin +
  per-boundary condition-variable waits, cutting 8-thread full-matrix CPU time
  by ~25% while keeping wall time fast
- Small-input setup: cached online CPU count and physical RAM quarter, added
  early single-thread band rejection before WFA/k-mer probing, and made
  Hirschberg SIMD scratch allocation lazy

## 1.2.0 - 22 Nov 2026

### Added

- $O(s)$-space Bidirectional Wavefront Alignment (BiWFA) with decoupled
  AVX2/SSE4.1/SSE2 multi-versioned compute and extend loops for `--wfa`
  (`alignment_wfa_align()`), lifting the retained-wavefront memory ceiling so
  long similar pairs (50 kb--1 Mb at ~1% divergence) align in a few megabytes
  of RAM while returning the exact optimal score

### Improved

- Eliminated cache-line false sharing on multi-threaded block progress counters
  (`_Alignas(64)` in `alignment.c` and `hirschberg.c`), cached observed row
  progress, batched publication to every 16 rows, and added x86 `pause` hints
  to cut spin-wait CPU overhead on multi-threaded full-matrix fills
- `smith_waterman --maxhits 1` strip refills now reuse the precomputed
  substitution table and select 8- or 16-bit SIMD lanes whenever the known
  optimal score fits safely, preserving byte-identical traceback
- Capped traceback buffer growth above 1 MiB at 1.25x instead of power-of-two
  doubling to avoid over-allocating multi-gigabyte buffers

## 1.1.0 - 22 Nov 2026

### Added

- Unit-cost scores (match 0, mismatch and gap letter -1, no gap open
  penalty) on one thread, from `--scoreonly` or `hirschberg_score()`, use
  Myers' bit-vector algorithm where the band does not pay: the same score,
  2.5 times as fast for unrelated pairs
- `needleman_wunsch --linearabove <n>` (`linear_above` in
  `alignment_options_t`): pairs where either sequence has at least n
  letters are aligned in linear space, the faster and far smaller choice
  for long pairs, others with the matrices. Off by default, as linear space
  may choose another of several equal-scoring alignments
- `needleman_wunsch --wfa` (`wfa_align` in `alignment_options_t`,
  `alignment_wfa_align()`): aligns similar pairs by the wavefront algorithm
  where the scoring allows (one match and one mismatch score, with gap
  penalties), falling back to the matrices otherwise. Off by default, as WFA
  may choose another of several equal-scoring alignments

### Fixed

- Fixed memory-safety and edge-case bugs across WFA, Hirschberg, striped
  banding, Smith-Waterman fetch, and CLI parsing (including OOM handling in
  `alignment_wfa_align()`)

### Documentation

- Rewrote README and `docs/` guides with five SVG diagrams and updated
  high-resolution benchmarks up to 1 Mb (including `--wfa`)

## 1.0.0 - 21 Nov 2026

The first release of Nucleics Align.

### Added

- Striped SIMD fills (8-, 16- and 32-bit lanes, x86 and Arm) for both
  aligners, with run-time selection of AVX2, SSE4.1 or plain SSE2 on x86-64
  Linux
- Global alignment in linear memory (`needleman_wunsch --linear`,
  `--linearfallback`) and the score alone (`--scoreonly`)
- Exact banding, one traceback byte per cell, and bands kept in strips for
  long global alignments; strip alignments and rectangles for the best local
  hit
- Threads within an alignment and across pairs from a file (`--threads`),
  with output in input order
- `*_checked()` library functions that return errors instead of ending the
  program, and per-aligner settings (`alignment_options_t`)
- `--nogapsinlongest`
- A Python module, `python/nucleics_align.py`, with examples and tests
- Tests: unit tests, command line fixtures, and CI on Linux (x86 and Arm)
  and macOS

See [docs/performance.md](docs/performance.md) for what each change gained.

### Changed

- The version header is `nucleics_align.h` (was `seq_align.h`), with
  `NUCLEICS_ALIGN_*` macros; the test binary is `bin/nucleics_align_tests`
  and its seed variable `NUCLEICS_ALIGN_TEST_SEED`
- `aligner_t` gained fields (for one traceback byte per cell), so code
  built against seq-align's `alignment.h` must be recompiled
- The Perl modules take every tool option, add
  `NeedlemanWunsch::do_score()` and `SmithWaterman::get_all_hits()`, wait
  without a time limit unless `timeout` is set, and refuse unknown options
  and scoring names
- Licensed under the BSD 3-Clause License (seq-align was released under the
  Unlicense)

### Fixed

- The Perl modules passed mixed-case options twice, accepted any scoring
  name, numbered alignments from -1, scored empty sequences with a formula
  that ignored free end gaps, and left stopped tools as zombie processes
- macOS builds failed to compile `alignment_cmdline.c`

### Changes to output

These fix bugs:

- `--case_sensitive` now makes comparisons case sensitive with
  match/mismatch scoring and with substitution files. It used to change only
  how substitution files were loaded, so their upper-case entries were
  never found. Built-in scoring systems (`--scoring`) keep their scores for
  both cases; only a character against the other case of itself changes
- `--linear` scores sequences containing `-` or `\0` as the full-matrix
  aligner does (it used to read a `-` in the alignment as a gap)
- Empty number arguments (e.g. `--match ""`, once read as 0), scores beyond
  plus or minus 536870911, and alignments whose scores could overflow are
  refused with an error, instead of giving wrong scores
- Global alignments set the result's `pos_a`, `pos_b`, `len_a` and `len_b`
  (to the whole sequences), where they kept the values of an earlier local
  alignment
- The error for sequences too long to address reads `Error: Sequences too
  long to align`, without a source file and line in front
- Running out of memory while aligning prints `Error: Out of memory`,
  without a source file and line, and the tools stop the same way as for
  other errors (in batch mode, after the output of the pairs before)
- `--freeendgap` makes the whole of a sequence aligned against an empty one
  free (score 0), as `--freestartgap` already did: that gap ends the
  alignment as well as starting it. It used to cost a gap
