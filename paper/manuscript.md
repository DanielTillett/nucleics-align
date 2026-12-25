# Nucleics Align: fast, exact affine-gap pairwise alignment with deterministic traceback

**Daniel Tillett**¹\*

¹ Nucleics Pty Ltd · \*Correspondence: daniel@nucleics.com · ORCID: 0000-0003-1061-0489 · 24 Dec 2026 · Preprint (v2.3.0)

---

## Abstract

**Motivation:** Exact single-piece affine-gap pairwise alignment remains essential for comparing viral, organelle, and bacterial genomes, verifying variants across complex indels, and aligning full-length proteins under substitution matrices such as BLOSUM62. Existing exact aligners impose steep trade-offs: wavefront aligners slow down on divergent sequences and do not support general protein matrices, whereas general-purpose dynamic-programming libraries require gigabytes of memory on 50 kb global alignments.

**Results:** Nucleics Align (v2.3.0) is a portable C11 library, CLI suite, and Python/Perl toolkit with zero external alignment-library dependencies. Its `default` path combines strict-margin certified interior cuts (extending `Waypoint`'s residual-potential framework), certified global and local diagonal banding, fused 8/16-bit difference-encoded SIMD, and checkpointed strip replay with certified column windows—preserving byte-identical deterministic Gotoh traceback. Optional `--linear` (parallel recursive Hirschberg), `--wfa` (budgeted BiWFA), `--scoreonly`, and `--fastlocal` guarantee the identical optimal score while relaxing canonical tie-breaking. On six public NCBI genome pairs (8-core Linux), single-threaded Nucleics Align aligns 580 kb *Mycoplasma genitalium* in 228.6–234.3 ms (1.80–1.85-fold faster than exact `WFA2 BiWFA`; 134.9 ms in a single 8T `--linear` run, 35.7 MiB) and SARS-CoV-2 vs SARS-CoV-1 in 103.9 ms 1T `default` (4.88-fold faster), ties on SARS-CoV-2 Wuhan/Omicron, and trails `WFA2 BiWFA` on 99.92%-identical 197 kb Mpox (3.0-fold) and as-deposited Human/Chimp mtDNA (where a 582 bp circular origin offset widens the band and prevents cuts). On i.i.d. uniform random simulated 1 Mb DNA at 1% substitution (3 seeds, 3 interleaved 1T reps), `--wfa`, `default`, and `--linear` are 23.1–29.8-fold faster than exact `WFA2 BiWFA` (paired-ratio medians; `BiWFA` wins at 0.1%). On a reconstructed 30-pair simulated long-read suite against exact `WFA2 BiWFA` (`wf_heuristic_none`), fixed-mode 1T `default` and `--wfa` achieve 1.37–1.38× median speedups on x86-64 AVX2 (22–25/30 wins) and 1.38–1.45× on Arm64 NEON (22–23/30 wins), whereas Rust `bitfront` (`v0.6.1`, tested on five Arm64 pairs) is 6.9-fold faster than 1T `default` (11.3-fold over `--linear`) on 100 kb 10% ONT. On the four larger of five BLOSUM62 protein orthologues, `--linear` cuts peak CLI RAM 3.0–7.2-fold over `parasail`, whereas `parasail scan` remains 2.7–4.8-fold faster than `default` (2.9–3.7-fold over `--linear`) in matched in-process library calls.

**Availability and implementation:** BSD 3-Clause C11/C++ source, CLI, Python/Perl wrappers, and benchmark harnesses at https://github.com/DanielTillett/nucleics-align (Supplementary Information in `paper/supplement.pdf`).

---

## 1. Introduction

Exact pairwise sequence alignment by dynamic programming (DP) [@needleman1970general; @smith1981identification; @gotoh1982improved; @altschul1986optimal] remains indispensable when comparing viral, organelle, and bacterial genomes, validating variants across complex indels, aligning proteins under BLOSUM [@henikoff1992amino] or PAM [@dayhoff1978model] matrices, or establishing ground truth for heuristic mappers [@altschul1990blast; @camacho2009blastplus; @li2018minimap2]. Four families of exact acceleration have emerged:

1. **SIMD vectorisation and multi-threading:** Farrar's striped SIMD layout [@farrar2007striped] underpins `SSW` [@zhao2013ssw; @sswrepo] and `parasail` [@daily2016parasail] (alongside prefix-scan kernels [@khajehsaeed2010acceleration; @liu2023block], where `Block Aligner` is an adaptive heuristic). Suzuki–Kasahara difference encoding [@suzuki2018introducing] keeps lane differences in 8 or 16 bits (`ksw2` [@li2018minimap2; @ksw2repo]; `BSAlign` [@shao2024bsalign]). `SeqAn` [@rahn2018seqan] provides batch C++ SIMD, and `CUDAlign` [@sandes2010cudalign] targets GPU megabase local alignment.
2. **Linear-space and checkpointed DP:** Hirschberg [@hirschberg1975linear] and Myers–Miller [@myers1988optimal] (in `EMBOSS stretcher` [@rice2000emboss]) achieve linear space, extended to local alignment [@huang1990space; @huang1991time], banded linear space [@chao1992aligning], divide-and-conquer affine alignment [@powell1999fast], checkpointed reduced-space DP [@grice1997reduced], and parallel linear-space recursion (`FastLSA` [@driga2006fastlsa]).
3. **Output-sensitive, volume-pruning, and anchoring methods:** Fickett [@fickett1984fast] restricted DP using an adaptive score bound, Ukkonen [@ukkonen1985algorithms] introduced exponential band doubling, and Spouge [@spouge1989speeding] formalised computational volumes. Wavefront Alignment (`WFA` [@marcosola2021fast; @wfa2lib]), generalised in scoring and complexity by Eizenga and Paten [@eizenga2022improving], led to $O(s)$-space `BiWFA` [@marcosola2023optimal], `Singletrack` [@lopezvillellas2026singletrack], `WFA-GPU` [@aguadopuig2023wfagpu], and Rust `bitfront` [@bitfront]. For edit distance, `A*PA`/`A*PA2` [@grootkoerkamp2024apa; @grootkoerkamp2024apa2] and `QuickEd` [@doblas2025quicked] combine admissible heuristics with band/volume pruning. Unique-match anchoring dates to `MUMmer` [@delcher1999mummer]; recently, the non-peer-reviewed `Waypoint` preprint [@dambrosio2026waypoint] introduced a disjoint-$k$-mer directional residual-potential certificate proving that an optimal affine alignment passes through certified interior cuts.
4. **Bit-vector parallelism:** Myers' 64-bit algorithm [@myers1999fast] underpins `edlib` [@sosic2017edlib] for unit-cost edit distance.

Existing libraries each excel in part of this space, but none combines general substitution matrices, low memory, multi-threading, and deterministic canonical traceback in a dependency-free C library. Extending Isaac Turner's `seq-align` [@turner2017seqalign], Nucleics Align separates three layers of contribution:

- **Inherited and adapted primitives:** Gotoh's canonical tie-breaking from `seq-align`; striped SIMD [@farrar2007striped]; Suzuki–Kasahara difference encoding [@suzuki2018introducing]; checkpointed strip storage [@grice1997reduced]; Hirschberg/Myers–Miller [@hirschberg1975linear; @myers1988optimal; @chao1992aligning]; `BiWFA` [@marcosola2023optimal]; `A*PA`/`A*PA2` seed/strip pruning [@grootkoerkamp2024apa; @grootkoerkamp2024apa2]; Myers bit-vectors [@myers1999fast]; and `Waypoint`'s disjoint-$k$-mer residual-potential cut framework [@dambrosio2026waypoint].
- **Original algorithmic extensions and proofs:** (i) strict-margin canonical interior cut decomposition for equivalence-class single-affine tables (Proposition 2(ii), extending `Waypoint` Theorem 1 to preserve *every* tied-optimal path); (ii) affine gap-chaining seed admissibility (Proposition 1); (iii) strict global and canonical local diagonal band certificates (Lemmas 1–3); (iv) certified column-window strip replay for both global and local checkpointed traceback (Lemma 4); and (v) separate peeled-edge range-safety proofs for both fused compact-band and Hirschberg 8-bit SIMD kernels (Supplementary Section S4).
- **Systems integration:** Combining these layers in one portable C11 library with a documented reproducibility contract.

---

## 2. System and Methods

### 2.1 Architecture, modes, and practical mode selection

Nucleics Align is a standalone C11 library (`src/lib/`, public C11/C++ header `include/nucleics_align.h`), CLI suite (`needleman_wunsch`, `smith_waterman`, `lcs`), and Python/Perl wrappers. Only POSIX threads are required by the library (`zlib` is linked by the CLI for `.gz` input); scoring matrices in `scoring/` derive from the NCBI BLAST archive. The Python wrapper (`python/nucleics_align.py`) spawns a CLI subprocess per `align()` call or streams a batch through one subprocess via `align_pairs()`, whereas the Perl wrapper (`perl/NeedlemanWunsch.pm`) maintains persistent `--stdin` subprocesses. On x86-64 Linux, GCC/Clang function multi-versioning (`target_clones`) dispatches AVX2, SSE4.1, or SSE2 at runtime (`NATIVE=1` enables AVX-512; Arm64 uses NEON; `NO_SIMD=1` builds scalar-only).

**Table 1. Execution modes, reproducibility contracts, fallback paths, and memory bounds ($m, n$ sequence lengths; $w$ band width; $s$ WFA penalty; $T$ active threads).** All modes guarantee the identical optimal single-piece affine score.

| Mode (CLI / C API) | Canonical traceback | Fallback path | Typical working memory | Worst-case memory |
|---|---|---|---|---|
| `default` (`NA_METHOD_AUTO`) | Byte-identical Gotoh | Unbanded compact DP | Cuts/band ($\le$256 MiB trigger) | $mn$ B (unbanded unrelated) |
| Full 3-matrix (`NA_METHOD_FULL`) | Byte-identical Gotoh | None | $12mn$ B (debug/matrices) | $12mn$ B |
| `--linear` (`NA_METHOD_LINEAR`) | Same score; path may differ | None (refuses free/no-gap, no-mismatch, $g_o > 0$) | $O(T(m + n))$ | $O(T(m + n))$ |
| `--wfa` (`NA_METHOD_WFA`) | Same score; path may differ | `default` on budget exhaustion or ineligible flags | $O(s) + O(m + n)$ | $mn$ B (if fallback unbanded) |
| `--scoreonly` (`na_global_score`) | Score only | Banded/striped SIMD | $O(T(m + n))$ | $O(T(m + n))$ ($mn$ B on free/no-gap flags) |
| `local --maxhits 1` | Byte-identical SW | Unbanded 2-pass + strip replay | $O(m + n)$ + checkpoints | $O(m + n)$ + strip ($\le 12mn$ on 2nd hit) |
| `local --maxhits 1 --fastlocal` | Same score; path may differ | `local --maxhits 1` | $O(m + n) + O(s)$ | $O(m + n)$ + strip |

![Figure 1. Global alignment execution paths in Nucleics Align v2.3.0. Solid blue boxes mark the `default` canonical path; dashed boxes mark opt-in modes guaranteeing the identical optimal score. Budget exhaustion or ineligible flags in `--wfa` fall back to `default` (which may allocate up to $mn$ bytes on wholly unbanded unrelated pairs unless an eligible `--linearabove` threshold or conditional `--linearfallback` recovery triggers, which can change tied alignments).](figures/fig1_architecture.svg)

**Practitioner mode selection:** (1) Use `default` when byte-identical canonical Gotoh traceback is required; on large unrelated pairs, unbanded fallback can allocate $mn$ bytes unless `--linearabove <N>` (proactive length threshold for eligible scorings) or `--linearfallback` (conditional OOM recovery) is set, either of which relaxes canonical tie-breaking when triggered. (2) Only explicit `--linear` on eligible global scorings (excluding free-end-gap, no-gap, no-mismatch, and positive gap-open flags) guarantees strict $O(T(m+n))$ memory. (3) Use `--wfa` on closely related uniform-scoring DNA ($\le 2\text{--}5\%$ total error depending on length and repeats); ineligible flags (e.g. `--freeendgap`) or budget exhaustion redirect to `default` (incurring probe overhead). (4) For canonical best-hit local alignment, request a single hit explicitly across interfaces (CLI: `--maxhits 1 --minscore 1` without matrix printing, since the CLI applies a length-dependent default threshold whereas the C API defaults to `min_local_score = 1` and defers $12mn$-byte matrix rebuilding until a second hit is requested; Python: `SmithWaterman(max_hits=1, min_score=1)`; Perl: `maxhits => 1, minscore => 1`); add `--fastlocal` (`fast_local=True` / `fastlocal => 1`) when tie-breaking may relax.

### 2.2 Reproducibility guarantees and traceback tie-breaking

Nucleics Align separates three guarantees:
1. *Optimal-score exactness:* Every mode guarantees the exact single-piece affine Gotoh optimum.
2. *Run-to-run determinism:* For a fixed mode, inputs, and scoring, output is invariant across thread counts and SIMD widths.
3. *Byte-identical canonical Gotoh traceback:* `default`, `NA_METHOD_FULL`, and single-hit `local --maxhits 1` preserve `seq-align`'s fixed predecessor priority (`GAP_A > GAP_B > MATCH`) and minimum-$(x, y)$ local end-cell selection, shifting gaps rightward in the input orientation.

Crucially, equal optimal scores do *not* guarantee identical sequence identity, mismatch positions, or biological interchangeability across tied optimal paths. For example, under default DNA scoring (`+1/-2/-4/-1`), aligning `GGATTAC` against `TCTGGTT` yields score $-13$ in both `default` (`---GGATTAC` / `TCTGGTT---`, identity $3/10 = 30.00\%$) and `--linear` (`G--GATTAC` / `TCTGGTT--`, identity $3/9 = 33.33\%$); on divergent protein pairs under BLOSUM62, tied paths frequently differ in match count as well. On the six biological genome pairs in Table 2, `--linear` selects a different tied path from `default` on all 6/6 pairs (and `--wfa` on 1/6, *M. genitalium*), though all 6 DNA genome pairs showed zero difference in match count. When aligning within a continuous reference sequence in its described orientation, canonical right-shifted placement agrees with the HGVS 3'-rule [@den2016hgvs] (except where HGVS restricts shifting across exon/intron boundaries; minus-strand transcripts and VCF 5' left-alignment [@tan2015unified] require dedicated downstream reference-aware normalisation).

### 2.3 Compact storage, fused difference-encoded SIMD, and range safety

Each DP cell stores 6 packed traceback bits in one byte (12× smaller than three 32-bit score matrices). Global and local DP fills use Farrar striped SIMD [@farrar2007striped] and Suzuki–Kasahara difference encoding [@suzuki2018introducing] across 8-bit (DNA) or 16-bit (protein) lanes. Inside banded strips, peeling top row $y_0$ and left column $c_0 + 1$ in exact 32-bit scalar eliminates out-of-band floor values from interior lanes. In v2.3.0, both the compact fill (`alignment_fill_diff()`) and 8-bit Hirschberg pass (`hb_block_pass_diff8()`, `HB_VL8 = 32` on AVX2 and Arm64 NEON) shorten the intra-lane horizontal-gap dependency chain and fuse the two inner row passes into a single sweep over segments $k = 1 \dots \text{seg} - 1$ (deferring $k = 0$ until after lazy-F correction). Separate range-safety proofs for the compact-band guard ($F - E - U \ge \text{INT}_{\min}$) and the Hirschberg guard (`HB8_NEG` $- U \ge -128$, where $\max(\text{vp}, x + g_o) + g_e \ge -2P \ge -63$ via exact $+E/-E$ cancellation) are given in Supplementary Section S4.

### 2.4 Certified interior cuts, global/local banding, and strip-window replay

**Certified interior waypoint cuts (`alignment_cuts.c`).** Extending `Waypoint`'s residual-potential framework [@dambrosio2026waypoint] to equivalence-class single-affine scoring (where every matching pair scores $s_{\max}$ and every cross-class pair scores $\le \mu < s_{\max}$; general protein matrices such as BLOSUM62/PAM are automatically excluded), Nucleics Align selects disjoint $k$-mer anchors ($k \in [8, 14]$, $k \ge 2$) of the shorter sequence $A$ occurring uniquely in $B$, bounds each inter-anchor segment via a pilot alignment ($\Pi_z$), counts absent $k$-mer witnesses ($W_{\text{abs}}$), and evaluates residual potentials $\Phi_z = \Pi_z - c(W_{\text{abs}}(z) + z) - \sigma(j_z - i_z)$ with tilted credit $c > 0$.

**Proposition 2 (Certified interior cut decomposition; Part (i) after `Waypoint` Theorem 1 [@dambrosio2026waypoint]).** *Assume $k \ge 2$ and $c > 0$. At interior anchor $1 \le h < r$: (i) if $\min_{a < h} \Phi_a \ge \max_{b > h} \Phi_b + c$, a globally optimal alignment passes simultaneously through all certified mid-word vertices $(i_h, j_h)$ in intact `MATCH` without straddling gaps (used by `--wfa`, `--linear`, `--scoreonly`); (ii) if $\min_{a < h} \Phi_a > \max_{b > h} \Phi_b + c$, **every** optimal and tied-optimal alignment visits every certified $(i_h, j_h)$ intact, preserving byte-identical canonical Gotoh traceback (used by `default`).* (Proof in Supplementary Section S2.)

**Certified global banding, affine seed pruning, and checkpointed column-window replay.** Under $g_o, g_e \le 0$ and $\Delta = s_{\max} - 2g_e > 0$ with $C = s_{\max}\min(m, n) + g_e|m - n|$, **Lemma 1** proves that choosing band half-width $b \ge \lfloor(C - L)/\Delta\rfloor$ for any feasible global score $L$ guarantees $S_{\text{out}}(b) < L$, preserving byte-identical canonical traceback (Supplementary Section S1). Horizontal strip fills prune unreachable diagonals inductively [@grootkoerkamp2024apa2; @spouge1989speeding] and tighten strip bounds with an affine gap-chaining seed heuristic (**Proposition 1**, Supplementary Section S2). When estimated band traceback exceeds $\min(\text{RAM}/4, 256\text{ MiB})$ (a storage-strategy trigger rather than a hard process RSS cap), forward strips store only boundary rows in `score_only` mode; during traceback replay, **Lemma 4(1)** (Supplementary Section S1) restricts refilled columns to $[c_{\text{first}} - 1, c_1]$ using the exact remaining score $S$, preserving canonical traceback identically.

**Budgeted BiWFA, parallel linear-space Hirschberg, and certified local alignment.** `--wfa` normalises uniform affine penalties [@eizenga2022improving] and runs `BiWFA` [@marcosola2023optimal] with hoisted ring buffers, AVX2/NEON match extension, and diagonal-update cap $\min(2^{28}, 256(m+n))$ (adjustable via `--wfabudget`). `--linear` runs Hirschberg/Myers–Miller with cuts, fused 8/16-bit passes, Ukkonen-banded Myers bit-vectors on unit-cost inputs, and parallel recursive splitting (`hb_diff_parallel()`) whenever $\ge 2$ threads remain and both subproblems meet `HB_THREAD_CELLS` ($10^6$ cells). Single-hit local alignment (`--maxhits 1`) certifies a diagonal band $[q - n, m - q]$ (**Lemma 2**) and canonical traceback band $[q_t - n, m - q_t]$ (**Lemma 3**, Supplementary Section S3) from a global WFA lower bound $L > 0$, and applies **Lemma 4(2)** (including the interior zero-restart bound $u_{\text{zero}}$) during checkpointed local strip replay.

### 2.5 Multi-threading and verification

CLI tools default to half of logical CPUs (`--threads <n>`). Single alignments above $4 \times 10^6$ cells partition columns across a reusable thread pool with 64-byte-aligned progress counters. CI builds Linux (x86-64, Arm64) and macOS under GCC/Clang with `SANITIZE=1`, `NO_SIMD=1`, and `NATIVE=1`, running 14 C suites (~11.4 million randomised differential assertions against scalar Gotoh), 9 API test groups, Python (19) and Perl (48) tests, and 148 CLI fixtures (96.0% line coverage across `src/lib/` and `src/cli/`).

---

## 3. Experimental Setup

Primary benchmarks ran on an 8-core / 16-thread Linux desktop (AMD Ryzen 7 5700G, 62 GiB RAM, Pop!_OS 24.04, GCC 13.3.0, default `make -O3`, `powersave` governor, SMT active) using Nucleics Align v2.3.0 (source unchanged between `7fcfa91` and tag `v2.3.0`; logs in `benchmarks/results/pop-os-7fcfa91*.txt`, `pop-os-v2.3.0-revision.txt`, `pop-os-v2.3.0-council.txt`, and `pop-os-v2.3.0-waypoint.txt`). Cross-architecture v2.3.0 Waypoint-inspired, circular-mtDNA, and `bitfront` runs also executed on an Apple M5 Pro (macOS 27.3 / Darwin 27.3.0, Apple Clang 21.0, `NATIVE=1` NEON; `mac-m5pro-v2.3.0-waypoint.txt`, `mac-m5pro-v2.3.0-r3.txt`, and `mac-m5pro-v2.3.0-bitfront.txt`).

- **Datasets:** Six NCBI RefSeq/GenBank DNA genome pairs (16.6–580 kb, aligned as deposited without automatic origin rotation; only Human mtDNA contains a single `N` base, 0 elsewhere; we additionally evaluate circular origin rotation of Chimp mtDNA by $-582$ bp), five full-length BLOSUM62 protein orthologues (390–3,066 aa, 49–99% identity), deterministic i.i.d. uniform random simulated DNA pairs (`benchmarks/gen_pairs.py`, substitution rate $p \in \{0.1\%, 1\%, 5\%, 10\%\}$ *plus* $p/5$ single-base indels, so $5\%$ substitution corresponds to $\sim 6\%$ total error, plus unrelated pairs), three unequal-length long-indel pairs (20 kb vs 18.9–19.3 kb), and a reconstructed 34-pair Waypoint-inspired simulated suite (`benchmarks/waypoint_suite.py`, where the labelled rate is *total* error split 60% substitutions / 40% indels, so `SynthLng 5%` has $3\%$ substitutions + $2\%$ indels: 30 i.i.d. uniform random long-read pairs across `OrigHiFi`, `ExtRevio`, `CompHiFi`, `SynthLng`, `ONTlong`—including 6 sub-1% pairs—plus 4 central period-7 tandem-repeat pairs).
- **Scoring and ambiguity codes:** Global DNA `+1/-2/-4/-1`; local DNA `+2/-2/-2/-1`; unit-cost `0/-1/0/-1`; Waypoint-protocol `0/-4/-6/-2`; proteins `BLOSUM62` (`-10/-1`, charging 11 for the first gap residue, matching `parasail` `open=11, extend=1`). Default DNA scoring treats case-insensitive equal symbols (including `N/N`) as matches and unequal symbols (including `N/A`, `R/A`, `U/T`) as mismatches. For `N`-masked viral consensus genomes, pass `--wildcard N 0` (setting `N` against all bases to 0) or supply a custom matrix via `--substitution_matrix` / `--substitution_pairs` (`--scoring` selects built-in presets; custom non-equivalence matrices disable cuts). Percentage identity is reported as $\text{matches} / \text{alignment\_columns}$.
- **Comparators and harnesses:** Pinned builds of `ksw2` (`289609b`, SSE4.1), `parasail` (`v2.6.2`, AVX2), `WFA2-lib` (`v2.3.5` / `cf3eb92`, `-O3 -march=native`, **explicit `wf_heuristic_none`**), `edlib` (`v1.2.7`), `SSW` (`a66636b`), and Rust `bitfront` (`v0.6.1`, `d2519eb`, Arm64 NEON). All supplementary drivers (`ablation_cuts.c`, `protein_inproc_matched.c`, `waypoint_suite.py`, `real_and_1mb_comparators.sh`, `mtdna_rotation.py`, `bitfront_bench.py`) are archived in `benchmarks/` under manuscript tag `v2.3.0-paper`. Every comparator was asserted to return the identical optimal score on every completed pair except the saturated 16-bit `SSW` 1% local runs (Table 4).

---

## 4. Results

### 4.1 Real biological DNA genomes

On six public genome pairs (Table 2), single-threaded Nucleics Align v2.3.0 outperforms exact `WFA2 BiWFA` (`wf_heuristic_none`) on 580 kb *M. genitalium* (228.6–234.3 vs 422.1 ms, 1.80–1.85-fold; 134.9 ms on 8T `--linear`), divergent SARS-CoV-2 vs SARS-CoV-1 (103.9 ms 1T `default` vs 507.0 ms, 4.88-fold; 35.0 ms on 8T `--linear`), and Human/Neanderthal mtDNA (3.8–4.2 vs 4.6 ms). Both tools tie on SARS-CoV-2 Wuhan/Omicron (4.0 ms); on as-deposited Human/Chimp mtDNA, `--linear` 1T nearly matches `BiWFA` (69.9 vs 68.1 ms; 19.4 ms 8T), whereas `default` 1T (108.8 ms, 266 MiB) and `--wfa` 1T (135.1 ms) are slower because `NC_012920.1` and `NC_001643.1` are linearised 582 bp apart on the circular mtDNA molecule, disabling cuts. Rotating `NC_001643.1` by $-582$ bp to a shared circular origin raises identity from 85.19% to 90.93% (score 10,632 to 12,051): in a cuts-off vs cuts-on library ablation on Apple M5 Pro (`benchmarks/mtdna_rotation.py`; Supplementary Table S6B), tighter certified banding alone cuts 1T runtime **4.6-fold** (130.4 to 28.1 ms) and peak RSS **6.1-fold** (269.1 to 44.2 MiB), while the 25 restored strict cuts (largest uncut segment 13,925 bp) add a further 1.25-fold speedup and 1.30-fold RSS reduction (22.5 ms, 33.9 MiB; end-to-end 1T CLI 28.0 vs 29.3 ms for exact `BiWFA`). On 99.92%-identical 197 kb Mpox, exact `WFA2 BiWFA` is 3.0-fold faster (5.5 vs 16.5 ms) because it skips $k$-mer indexing. Certified banded `local --maxhits 1` completes 197 kb Mpox in 178.4 ms (18.5 MiB).

**Table 2. Real biological DNA genome pairs (`pop-os`, `+1/-2/-4/-1`; 1T columns are 3-rep medians with exact `WFA2 BiWFA` `wf_heuristic_none`; 8T columns are fastest of 3 runs [1 run for *M. genitalium*], wall ms / peak RSS MiB).** Bold marks the fastest 1T exact global aligner; italic marks faster 8T `--linear`.

| Pair (NCBI Accessions) | Len. | Id. | `default` (1T) | `--wfa` (1T) | `--linear` (1T) | `BiWFA` (1T) | `--linear` (8T) | Local (8T) | Score |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Human/Neanderthal mtDNA (`NC_012920.1`, `NC_011137.1`) | 16.6 kb | 98.72% | 4.2 / 3.2 | 4.1 / 3.2 | **3.8** / 3.2 | 4.6 / 4.3 | 3.9 / 3.3 | 25.1 / 4.1 | 15,928 |
| Human/Chimp mtDNA (`NC_012920.1`, `NC_001643.1`) | 16.6 kb | 85.19% | 108.8 / 266.0 | 135.1 / 266.0 | 69.9 / 4.1 | **68.1** / 7.9 | *19.4* / 5.1 | 45.0 / 11.7 | 10,632 |
| SARS-CoV-2 Wuhan/Omicron (`NC_045512.2`, `OL672836.1`) | 29.9 kb | 99.03% | **4.0** / 3.3 | **4.0** / 3.4 | **4.0** / 3.2 | **4.0** / 4.2 | *3.7* / 3.3 | 38.3 / 5.3 | 29,240 |
| SARS-CoV-2/SARS-CoV-1 (`NC_045512.2`, `NC_004718.3`) | 29.9 kb | 79.54% | **103.9** / 19.8 | 146.6 / 19.6 | 140.2 / 4.2 | 507.0 / 16.6 | *35.0* / 6.9 | 130.0 / 23.8 | 11,467 |
| Mpox Ref/2022 (`NC_063383.1`, `ON563414.3`) | 197.2 kb | 99.92% | 17.5 / 10.9 | 16.5 / 10.8 | 17.4 / 10.9 | **5.5** / 6.3 | 18.1 / 10.9 | 178.4 / 18.5 | 196,823 |
| *M. genitalium* G37/M2288 (`NC_000908.2`, `CP003773.1`) | 580.1 kb | 99.09% | 234.3 / 59.8 | **228.6** / 60.1 | 258.3 / 35.9 | 422.1 / 18.9 | *134.9* / 35.7 | — | 564,775 |

### 4.2 Ablations and scaling from 5 kb to 1 Mb

Fresh-process nine-configuration ablations on 20 kb DNA (5 seeds; Figure 2a, Supplementary Tables S1–S2) isolate each layer. At 10% substitution (where no cuts certify), compact 1-byte traceback + 32-bit SIMD cuts peak RSS 11.9-fold (4,580.2 to 385.7 MiB) and runtime 6.6-fold (2,824.4 to 427.4 ms); 8-bit difference lanes add 3.0-fold (140.5 ms); certified banding with seed narrowing reaches 79.7–80.7 ms in 94.1 MiB (41.0 ms on 8T); and `--linear` reaches 62.4 ms (1T, 3.6 MiB) and 17.8 ms (8T, 5.1 MiB; 158.8-fold over scalar). At 1% substitution, a controlled cuts-off vs cuts-on ablation (Supplementary Table S1) shows certified cuts contribute 64.8-fold on unbanded 1T (144.0 to 2.2 ms), 8.6-fold on banded 1T (20.4 to 2.4 ms), 12.9-fold on `--linear` 1T (32.1 to 2.5 ms), and 3.4-fold on `--wfa` 1T (6.8 to 2.0 ms). Comparing Proposition 2(ii)'s strict-margin cut criterion against non-strict Proposition 2(i) (Supplementary Table S6A) shows that strict canonical cuts retain 97.6–98.2% of certified interior cuts on 20 kb–1 Mb 1% simulated DNA (402/411, 966/990, 17,517/17,836; max segments 380–702 bp) and 95.2% on 580 kb *M. genitalium* (1,827/1,919; max uncut segment 31,764 bp), and 78.1% on origin-rotated Human/Chimp mtDNA (25/32; max segment 13,925 bp), with zero increase in maximum subproblem length. A paired v2.2.0 vs v2.3.0 release comparison (Supplementary Table S2) shows combined v2.3.0 speedups of 1.73-fold on 50 kb 10% `default` 1T, 1.27-fold on `--linear` 1T, 1.96–2.18-fold on `--linear` 8T, and 1.57–1.82-fold on 20 kb 10% local.

![Figure 2. (a) Nine-configuration ablation on 20 kb DNA (C library, fresh processes, 5 seeds): median wall time with min–max range and peak RSS; cuts are active across 2–9 at 1%. (b) Median wall time vs peak RSS on 50 kb DNA (Table 4; `parasail` at ~5.6–5.7 s / 9.3 GiB, externally banded `ksw2`, and 50 kb unrelated—where unbanded `default` reaches 2.34 GiB—are omitted for axis legibility).](figures/fig2_ablation_compare.svg)

Across 5 kb to 1 Mb simulated DNA (Table 3, Figure 3a), certified cuts keep 1 Mb 1% DNA in 132.5–175.5 ms single-threaded. In matched 3-repetition interleaved 1T runs across three independent 1 Mb 1% seeds (seeds 11–13; `pop-os-v2.3.0-council.txt`), `--wfa` completes in 132.5–136.2 ms (**29.7–30.8-fold** faster than exact `WFA2 BiWFA` at 4,006.4–4,084.1 ms), `default` in 151.9–155.5 ms (**26.1–26.7-fold**), and `--linear` in 173.9–175.5 ms (**23.0–23.3-fold**; medians of paired within-seed ratios: **23.1–29.8-fold**, vs 30.1-fold from dividing aggregate medians). Conversely, at 0.1% substitution across 100 kb–1 Mb, exact `WFA2 BiWFA` is faster (4.6–76.7 vs 8.4–92.1 ms) because it skips $k$-mer indexing. On divergent 5% substitution sequences ($\sim 6\%$ total error) where cuts do not certify, `--linear` 8T completes 300 kb in 728.2 ms (35 MiB) and 1 Mb in 29.8 s (133 MiB).

**Table 3. Scaling on i.i.d. uniform random simulated DNA from 5 kb to 1 Mb (`pop-os`; wall ms / peak RSS MiB).** Nucleics Align ran with 8 requested threads (best of 3 at 5–50 kb; 1 run at 100 kb–1 Mb except 1 Mb 1%, which shows 3-seed matched 1T interleaved medians with `BiWFA` 4,054.0 ms; `--scoreonly` 89.1 ms is from the seed-11 run). Bold marks the fastest full-alignment mode. `†` = `--wfa` fell back; `—` = not run.

| Length | Sub. rate | `default` (ms / MiB) | `--wfa` (ms / MiB) | `--linear` (ms / MiB) | `--scoreonly` (ms / MiB) | Local (8T) | `WFA2 BiWFA` (1T) |
|---|---|---:|---:|---:|---:|---:|---:|
| 5 kb | 1% / 10% | 2.6/3 \| 11.0/9 | **2.4**/2 \| 19.0†/9 | 2.5/2 \| **6.0**/3 | 2.2/2 \| 5.2/3 | 4.9/3 \| 22.5/31 | — |
| 20 kb | 1% / 10% | 4.2/3 \| 44.0/96 | **3.9**/3 \| 73.2†/97 | 4.4/3 \| **19.2**/5 | 3.4/3 \| 14.7/4 | 29.2/5 \| 59.7/14 | — |
| 50 kb | 1% / 10% | 7.8/4 \| 134.6/27 | **7.1**/4 \| 199.4†/27 | 7.9/4 \| **58.4**/10 | 5.5/4 \| 41.3/7 | 60.7/8 \| 323.8/47 | — |
| 100 kb | 0.1% / 1% / 5% | 9.3/7 \| 14.3/7 \| 163.9/70 | 8.4/7 \| **12.5**/7 \| 269.2†/70 | 8.5/7 \| 15.4/7 \| **77.4**/7 | 8.6/6 \| 9.6/6 \| 59.7/7 | — | **4.6**/5 \| 55.4/8 \| — |
| 300 kb | 0.1% / 1% / 5% | 28.3/19 \| 45.1/19 \| 1,150/91 | 28.6/19 \| **43.2**/19 \| 1,531†/91 | 28.3/19 \| 49.6/19 \| **728.2**/35 | 25.3/19 \| 31.4/19 \| 417/21 | — | **12.4**/7 \| 373.8/16 \| — |
| 1 Mb | 0.1% / 1% (1T) / 5% | 92.1/38 \| 152.9/38 \| — | 88.9/38 \| **134.7**/38 \| — | 86.7/38 \| 175.2/38 \| **29.8 s**/133 | 75.5/38 \| 89.1/38 \| 23.6 s/91 | — | **76.7**/16 \| 4,054/45 \| — |

![Figure 3. (a) Scaling from 5 kb to 1 Mb (Table 3); at 1 Mb 1%, matched 1T interleaved medians (3 seeds) give a 29.8× speedup for `--wfa` over exact `WFA2 BiWFA`, whereas `WFA2 BiWFA` is faster at 0.1%. (b) Median CLI wall time on five BLOSUM62 protein orthologue pairs (Table 5).](figures/fig3_scaling_proteins.svg)

### 4.3 Five-seed comparators, proteins, and thread scaling

Across five seeds at 20 kb and 50 kb (Table 4, Figure 2b), Nucleics Align v2.3.0 is faster than every single-threaded comparator in Table 4 across all six global affine workloads. At 1% substitution, 1T `--wfa` (4.2 and 7.2 ms) is 1.53–2.56-fold faster than exact `WFA2 BiWFA` (6.4 and 18.5 ms), and 1T `default` (4.6 and 8.0 ms) is 3.7–10.4-fold faster than externally banded `ksw2` (16.9 and 83.4 ms) with 5.0–20.4-fold lower peak RSS. On divergent and unrelated pairs, 1T `--linear` (3.7–6.5 MiB) is 5.3–8.3-fold faster than unbanded `ksw2` (128–511-fold lower RSS; externally banded `ksw2` was evaluated only at 1%—at 10% the Lemma 1 band covers $\sim$30% of the matrix), 11.7–19.9-fold faster than 32-bit `parasail` (373–1,766-fold lower RSS), and 2.39–29.8-fold faster than `WFA2 BiWFA` (107.6-fold on 8T at 50 kb unrelated). On unit-cost edit distance, `--scoreonly` edges `edlib` at 50 kb 1% (5.0 vs 5.8 ms) while `edlib` is faster at 10% and on unrelated pairs. On 20 kb best-hit local alignment, 1T `default` is 33.3-fold faster than 32-bit `parasail` at 1% (where 16-bit `SSW` saturates at `32,767`), 1T `SSW` leads at 10% (125.6 vs 215.1 ms 1T; 8T `default` reaches 63.3 ms), and 1T `--fastlocal` leads on unrelated pairs (401.9 vs 523.6 ms `SSW`; 8T `default` 99.0 ms).

**Table 4. Five-seed comparator benchmark (`pop-os`; median wall ms).** Bold marks the lowest 1T median wall time per column; italic marks faster 8T runs. `†` = `--wfa` fell back; `§` = 1 seed; `*` = `SSW` saturated at `32,767` on all 5 seeds.

| Benchmark & tool | 1% sub. (ms) | 10% sub. (ms) | Unrelated (ms) | Peak RSS (1% / 10% / unrel.) |
|---|---:|---:|---:|---:|
| **Global affine, 20 kb / 50 kb (`+1/-2/-4/-1`)** | | | | |
| Nucleics Align `default` (1T) | 4.6 / 8.0 | 84.3 / **195.5** | 101.0 / 533.8 | 3.3–4.4 / 94.4–26.7 / 386–2,392 MiB |
| Nucleics Align `--linear` (1T) | 4.4 / 8.1 | **64.9** / 281.8 | **80.1** / **334.0** | 3.2–4.4 / 3.7–5.4 / 4.1–6.5 MiB |
| Nucleics Align `--wfa` (1T) | **4.2** / **7.2** | 112.4† / 262.0† | 130.3† / 601.9† | 3.4–4.4 / 94.5–26.8 / 386–2,392 MiB |
| Nucleics Align `default` (8T) | 4.4 / 7.7 | 44.2 / 131.0 | 68.4 / 343.7 | 3.4–4.3 / 94.4–26.8 / 387–2,403 MiB |
| Nucleics Align `--linear` (8T) | 4.4 / 8.3 | *19.7* / *57.7* | *24.6* / *92.4* | 3.3–4.4 / 5.3–9.3 / 5.5–10.1 MiB |
| `ksw2` (unbanded SSE4.1, 1T) | 424.9 / 2,359.1 | 417.0 / 2,353.0 | 421.2 / 2,349.1 | 523–2,762 MiB |
| `ksw2` (enclosing $w = b + \|D\|$, 1T) | 16.9 / 83.4 | — | — | 16.6–89.6 MiB |
| `parasail` (scan32 AVX2, 1T) | 930.0 / 5,586.6 | 938.8 / 5,612.1 | 940.4 / 5,672.1 | 1,527–9,541 MiB |
| `WFA2` (high-memory, 1T) | 18.5 / 70.8 | 876.9 / 5,072.7 | 9,527§ / — | 29–121 / 1,491–9,225 / 17,029 MiB |
| `WFA2 BiWFA` (exact, 1T) | 6.4 / 18.5 | 155.1 / 855.5 | 1,635.7 / 9,938.6 | 4.0–5.5 / 9.7–18.5 / 24.0–44.4 MiB |
| **Unit-cost edit distance, 20 kb / 50 kb (`0/-1/0/-1`, 1T)** | | | | |
| Nucleics Align `--scoreonly` | 3.5 / **5.0** | 8.2 / 23.9 | 27.9 / 140.3 | 3.1–4.4 MiB |
| `edlib` (`v1.2.7`) | **3.4** / 5.8 | **6.2** / **18.3** | **18.0** / **72.5** | 3.8–4.0 MiB |
| **Best-hit local, 20 kb (`--maxhits 1 --minscore 1`, `+2/-2/-2/-1`)** | | | | |
| Nucleics Align `default` (1T / 8T) | **41.9** / 27.7 | 215.1 / *63.3* | 485.0 / *99.0* | 4.5 / 13.2–14.1 / 13.4–14.5 MiB |
| Nucleics Align `--fastlocal` (1T / 8T) | 45.3 / *18.5* | 440.8 / 122.6 | **401.9** / 99.2 | 3.0–3.3 / 4.5–6.0 / 4.6–6.7 MiB |
| `parasail` (sw32 AVX2, 1T) | 1,394.8 | 1,056.7 | 1,000.3 | 1,528 MiB |
| `SSW` (16-bit, 1T) | 2,176.9* | **125.6** | 523.6 | 884.6 / 7.8 / 95.6 MiB |

On five BLOSUM62 protein orthologues (Table 5, Figure 3b), 1T `default` is 1.18–1.29-fold faster than `parasail scan` and 2.5–3.2-fold faster than `parasail striped` in end-to-end CLI runs on the four larger proteins, while `--linear` cuts peak CLI RSS 3.0–7.2-fold on those four proteins (TP53 uses 2.5 vs 2.0 MiB). In matched-allocation in-process C library calls (15 warm reps; Supplementary Table S3), `parasail scan` is 2.7–4.8-fold faster than 1T `default` (`0.063–2.668` vs `0.304–7.498 ms`) and 2.9–3.7-fold faster than `--linear` (`0.236–7.817 ms`), whereas 1T `default` (1.3–3.0-fold) and `--linear` (1.7–2.9-fold) outperform `parasail striped`. Across six thread-scaling curves (Supplementary Table S4), 8T `--linear` achieves 3.28–4.79-fold scaling (41–60% efficiency on 8 cores), and on three unequal-length 20 kb long-indel pairs, 1T `--wfa` (14.0 ms) and `default` (18.0 ms) are 1.86–2.39-fold faster than exact `WFA2 BiWFA` (33.5 ms).

**Table 5. Real protein orthologues under BLOSUM62 (`-10/-1`, `pop-os`; median CLI wall ms / peak RSS MiB of 3 runs; matched-allocation 1T in-process medians in Supplementary Table S3).** Bold marks fastest 1T CLI global mode; italic marks faster 8T runs.

| Protein pair (NCBI Accessions) | Len. (aa) | Id. | `parasail` scan | `parasail` str. | `default` (1T) | `--linear` (1T) | `--linear` (8T) | `--scoreonly` | Local (8T) | Score |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Human/Mouse TP53 (`NP_000537.3`, `NP_035770.2`) | 393/390 | 76.77% | **2.1**/2.0 | 2.3/2.0 | 2.3/2.8 | 2.2/2.5 | 2.3/2.4 | 2.0/2.5 | 2.3/2.9 | 1,540 |
| Human POLR2A/Yeast Rpo21 (`NP_000928.1`, `NP_010141.1`) | 1,970/1,733 | 49.09% | 6.5/8.2 | 13.7/8.1 | **5.6**/6.9 | 6.0/2.6 | 6.1/2.6 | 4.0/2.6 | 7.3/7.2 | 4,630 |
| Human/Mouse BRCA1 (`NP_009225.1`, `NP_033894.3`) | 1,863/1,812 | 55.76% | 6.4/8.0 | 13.6/8.0 | **5.3**/6.7 | 5.8/2.7 | 5.9/2.7 | 3.9/2.6 | 7.0/7.5 | 4,827 |
| Human/Mouse MTOR (`NP_004949.1`, `NP_064393.2`) | 2,549/2,549 | 98.94% | 10.1/14.1 | 24.1/14.0 | 8.0/10.8 | **8.0**/2.6 | *5.8*/2.6 | 4.0/2.6 | 11.4/11.9 | 13,042 |
| Human/Mouse ATM (`NP_000042.3`, `NP_031525.2`) | 3,056/3,066 | 83.84% | 13.9/19.5 | 34.3/19.4 | 10.8/12.8 | **10.4**/2.7 | *6.9*/2.7 | 4.7/2.7 | 15.1/14.6 | 13,333 |

### 4.4 Cross-architecture v2.3.0 Waypoint-inspired long-read benchmark

Because `Waypoint`'s source code and replay scripts are not publicly released [@dambrosio2026waypoint], we benchmarked Nucleics Align v2.3.0 against exact `WFA2 BiWFA` (`cf3eb92`, `-O3 -march=native`, **explicit `wf_heuristic_none`**) on our reconstructed 34-pair Waypoint-inspired simulated suite (`benchmarks/waypoint_suite.py`, i.i.d. uniform random references, `0/-4/-6/-2`, 3 interleaved 1T reps) on x86-64 AVX2 (`pop-os`) and Arm64 NEON (Apple M5 Pro; representative rows in Table 6, full 34-pair table in Supplementary Table S5). Note that omitting `wf_heuristic_none` in `WFA2-lib` silently activates its default adaptive heuristic (`wf_heuristic_wfadaptive`), which is not guaranteed exact.

**Table 6. Representative v2.3.0 Waypoint-inspired simulated long-read and tandem-repeat timings (i.i.d. uniform random references, `0/-4/-6/-2`, median ms; 3 interleaved 1T reps on `pop-os` AVX2 and 5 separated alternating-order 1T reps on Apple M5 Pro NEON; exact `WFA2 BiWFA` with explicit `wf_heuristic_none`; full 34-pair data in Supplementary Table S5).** Bold marks the fastest 1T exact aligner per host.

| Bucket & case | `pop-os` AVX2: BiWFA / `default` / `--wfa` / `--linear` | Apple M5 Pro NEON: BiWFA / `default` / `--wfa` / `--linear` |
|---|---:|---:|
| `OrigHiFi` 20k 1.0% | 1.36 / 1.65 / **1.22** / 1.50 | 0.51 / 0.55 / **0.49** / 0.85 |
| `ExtRevio` 30k 2.0% | 6.28 / 3.59 / **2.78** / 4.12 | 3.73 / 1.71 / **1.35** / 2.81 |
| `CompHiFi` 100k 1.0% | 16.12 / 9.31 / **6.67** / 8.64 | 9.75 / 3.68 / **3.20** / 5.56 |
| `CompHiFi` 500k 0.5% | 100.02 / 33.09 / **31.44** / 34.34 | 61.42 / 15.99 / **15.37** / 18.57 |
| `SynthLng` 100k 5% | 299.38 / 61.94 / **14.85** / 67.61 | 197.78 / 33.97 / **7.84** / 50.02 |
| `ONTlong` 30k 8% | **68.03** / 115.67 / 150.77 / 91.54 | **44.88** / 82.71 / 102.18 / 78.47 |
| `ONTlong` 100k 10% (8T `--linear`) | 1,163.75 / **492.64** / 606.87 / 782.21 (*146.4*) | 740.06 / **448.62** / 507.10 / 730.61 (*121.0*) |
| `Tandem` 60k p=7 2% / 8% | **22.5**/267.8 \| 131.8/**174.7** \| 33.2/244.4 \| 142.4/271.5 | **13.7**/175.6 \| 84.7/**136.0** \| 18.5/174.8 \| 122.7/237.8 |
| `Tandem` 100k p=7 2% / 5% | **57.0**/329.7 \| 193.2/**306.8** \| 87.5/422.9 \| 297.9/491.2 | **36.6**/**212.5** \| 137.3/242.8 \| 47.7/308.1 \| 254.2/428.2 |
| **Pooled 30-pair 1T median (wins)** | **1.37×** (22/30) \| **1.38×** (25/30) \| **1.17×** (21/30) | **1.38×** (22/30) \| **1.45×** (23/30) \| 0.94× (13/30) |

At the 30-pair long-read median (paired per-pair ratios), fixed 1T `default` and `--wfa` outperform exact `WFA2 BiWFA` on both architectures: canonical `default` reaches **1.37×** (22/30 wins) on AVX2 and **1.38×** (22/30) on NEON; `--wfa` reaches **1.38×** (25/30) on AVX2 and **1.45×** (23/30) on NEON (up to 20.2–25.2× on 100 kb 5% total-error `SynthLng`); and `--linear` reaches **1.17×** (21/30) on AVX2 and near-parity **0.94×** (13/30) on NEON (pooled medians depend on suite mix; on AVX2, `default` bucket medians are 0.82× `OrigHiFi`, 1.13× `ExtRevio`, 2.15× `CompHiFi`, 4.10× `SynthLng`, and 1.45× `ONTlong`). On 40–100 kb 8–10% ONT pairs, fused peeled-edge 8-bit DP makes 1T `default` 1.34–2.36-fold faster than exact `WFA2 BiWFA` on AVX2 (492.6 vs 1,163.8 ms at 100 kb 10%; 8T `--linear` reaches 146.4 ms, 7.95-fold) and 1.09–1.65-fold faster on NEON (448.6 vs 740.1 ms; 8T `--linear` 121.0 ms, 6.12-fold), whereas exact `BiWFA` wins on 30 kb 8% ONT, on low-divergence 2% tandem-repeat pairs, and on NEON 100 kb 5% tandem repeats. In a 5-pair 1T CLI comparison on Apple M5 Pro against Rust `bitfront` (`v0.6.1`, `benchmarks/bitfront_bench.py`; Supplementary Table S6C), Nucleics Align `default` and `--wfa` show 1.11–3.86× lower CLI latency on 20–100 kb 1–5% pairs (where small-pair times include $\sim 4$ ms CLI startup), whereas `bitfront` beats `--linear` on 3/5 pairs and is 6.9× faster than 1T `default` (11.3× faster than `--linear`) on 100 kb 10% ONT (64.2 vs 442.5 / 726.9 ms, 5.6 MiB). For context, the non-peer-reviewed `Waypoint` preprint reports author-claimed single-affine medians of 11.67× (AVX2) and 12.25× (M1 Max) over `BiWFA` (and 21.71× over Nucleics Align v2.1.0, which lacked interior cuts) using additional envelope, plateau, and tandem-repeat certificates not implemented here (author-reported, not independently reproduced).

---

## 5. Discussion

Nucleics Align demonstrates that byte-identical canonical Gotoh traceback can be preserved across strict-margin interior cuts, certified global and local banding, affine seed pruning, fused peeled-edge difference-encoded SIMD, and checkpointed column-window strip replay, while providing explicit linear-space and wavefront alternatives when tie-breaking may relax.

The empirical crossovers follow algorithmic structure. On 1–5% divergence DNA where unique $k$-mers certify cuts, Nucleics Align avoids full-length quadratic wavefront or DP growth: 1T `--wfa` and `default` beat exact `WFA2 BiWFA` by 1.80–1.85× on 580 kb *M. genitalium* (Table 2; tying on 29.9 kb SARS-CoV-2 Wuhan/Omicron), 1.7–25.2× on 100–500 kb simulated long reads (Table 6), and 23.1–29.8× on i.i.d. uniform random 1 Mb 1% DNA (Table 3). At ultra-low divergence ($\le 0.1\%$, e.g. 197 kb Mpox and 100 kb–1 Mb 0.1% DNA), exact `WFA2 BiWFA` is faster because it skips $k$-mer indexing. On divergent and unrelated pairs where cuts do not certify, fused 8-bit SIMD and parallel recursive Hirschberg avoid quadratic wavefront blow-up (4.88× 1T on 79.54%-identity SARS-CoV-2/SARS-CoV-1, up to 29.8× 1T and 107.6× 8T faster than exact `BiWFA` at 50 kb unrelated, and 1.34–2.36× 1T faster on 40–100 kb 8–10% ONT, though `bitfront` leads 1T on 100 kb 10% ONT). On full-length BLOSUM62 proteins, `parasail scan` remains 2.7–4.8× faster than `default` (2.9–3.7× over `--linear`) in matched in-process library calls, while Nucleics Align offers lower CLI latency and 3.0–7.2× lower peak CLI RAM in `--linear` mode on the four larger proteins.

### Limitations and future work

1. **Scoring model and biological scope:** Nucleics Align implements single-piece affine gaps rather than dual-piece convex affine gaps (`minimap2`/`ksw2` [@li2018minimap2], `WFA2-lib` `affine2p` [@wfa2lib], `Waypoint`'s dual-affine cuts [@dambrosio2026waypoint], and piecewise-linear formulations [@gotoh1990optimal]), which are biologically preferable for kilobase-scale structural variants; extending Lemmas 1–3 and Propositions 1–2 requires substituting the smaller second extension penalty $g_{e2}$, widening certified bands. Protein benchmarks cover five full-length orthologues (49–99% identity) rather than twilight-zone ($<30\%$) domain searches, and long-read benchmarks use reconstructed simulated reads rather than empirical sequencing reads.
2. **Memory versus canonical traceback:** Although cuts and the 256 MiB band checkpoint trigger keep most workloads compact, wholly unbanded unrelated pairs in `default` (or `--wfa` after budget exhaustion) still allocate $mn$ bytes (2.34 GiB at 50 kb). Only explicit `--linear` guarantees $O(T(m+n))$ global memory, and requesting a second local hit rebuilds $12mn$-byte matrices.
3. **Comparator scope:** `Waypoint` [@dambrosio2026waypoint] (no source located in the Zenodo record as of December 2026) and GPU-only `WFA-GPU` [@aguadopuig2023wfagpu] could not be benchmarked on our CPU harness; `bitfront` [@bitfront] was evaluated on five Arm64 long-read pairs (Supplementary Table S6C); open-source `Singletrack` [@lopezvillellas2026singletrack], Rust `A*PA2` [@grootkoerkamp2024apa2], `QuickEd` [@doblas2025quicked], `BSAlign` [@shao2024bsalign], and C++ `SeqAn` [@rahn2018seqan] were outside the C comparator harness.

---

## Availability, acknowledgements, and declarations

- **Code and data availability:** Nucleics Align v2.3.0 (BSD 3-Clause) is at https://github.com/DanielTillett/nucleics-align (citation metadata in `CITATION.cff`; immutable manuscript artefact tag `v2.3.0-paper` archives all benchmark harnesses, logs, and PDFs for Zenodo DOI deposition). All biological sequences are public NCBI RefSeq/GenBank records.
- **Acknowledgements:** Extends Isaac Turner's `seq-align` (Unlicense); matrices in `scoring/` derive from NCBI BLAST.
- **Funding & competing interests:** Funded by Nucleics Pty Ltd. Daniel Tillett is founder and director of Nucleics Pty Ltd; the software is open-source (BSD 3-Clause) with no patents or commercial restrictions.
- **AI-assisted technologies:** Large language models (Claude, Codex, and Gemini) assisted with software optimisation, code auditing, testing, and language editing. All code changes passed the ~11.4 million-assertion differential test suite, no proprietary data were shared, and all algorithms, proofs, benchmarks, and claims were verified by the author.

---

## References

*(Rendered from `paper/references.bib` via BibTeX / Pandoc `--citeproc`.)*
