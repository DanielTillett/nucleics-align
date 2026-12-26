# Nucleics Align: fast, exact affine-gap pairwise alignment with deterministic traceback

**Daniel Tillett**¹\*

¹ Nucleics Pty Ltd · \*Correspondence: daniel@nucleics.com · ORCID: 0000-0003-1061-0489 · 26 Dec 2026 · Revised preprint

---

## Abstract

**Motivation.** Several alignments can share the optimal affine-gap score. When researchers compare variants across insertions or deletions, the position of a gap can affect how they describe a difference. We asked whether an exact aligner could reduce computation and memory use while preserving the gap placement of a specified scalar algorithm.

**Methods.** Nucleics Align is a C11 library with command-line tools and Python and Perl wrappers. Its default mode divides an alignment at certified interior points, restricts the search to provably sufficient bands and reconstructs the path from checkpoints. It preserves the traceback that scalar Gotoh alignment selects under the same tie-breaking rules. Optional linear-space and wavefront modes preserve the score but can choose different paths.

**Results.** In the v2.3.0 study, single-threaded Nucleics Align took 228.6–234.3 ms to align a 580 kb *Mycoplasma genitalium* pair. Exact WFA2 BiWFA was faster on the 197 kb mpox virus pair. On 30 simulated long-read pairs, the median ratio of BiWFA time to default-mode time was 1.37 on x86-64 and 1.38 on Arm64. In a separate follow-up at commit `5029a91`, these ratios were 2.02 and 2.10. For five protein pairs scored with BLOSUM62, parasail scan was faster in matched library calls.

**Availability.** The [repository](https://github.com/DanielTillett/nucleics-align) contains the source code, benchmark scripts and [supplement](supplement.pdf). The software uses the BSD 3-Clause licence.

---

## 1. Introduction

Dynamic programming (DP) computes an optimal alignment for a specified scoring model [@needleman1970general; @smith1981identification; @gotoh1982improved; @altschul1986optimal]. Researchers use it to compare genomes and to align proteins with substitution matrices such as BLOSUM [@henikoff1992amino] and PAM [@dayhoff1978model]. Exact alignments also provide a reference for evaluating heuristic searches [@altschul1990blast; @camacho2009blastplus; @li2018minimap2].

For two sequences of lengths $m$ and $n$, conventional DP evaluates a matrix with $(m+1)(n+1)$ cells. A score calculation can reuse rows, but recovering the alignment requires enough information to reconstruct the path. Four approaches reduce the time or memory needed for this calculation.

1. **SIMD vectorisation and multi-threading:** Farrar's striped SIMD layout [@farrar2007striped] underpins `SSW` [@zhao2013ssw; @sswrepo] and `parasail` [@daily2016parasail] (alongside prefix-scan kernels [@khajehsaeed2010acceleration; @liu2023block], where `Block Aligner` is an adaptive heuristic). Suzuki–Kasahara difference encoding [@suzuki2018introducing] keeps lane differences in 8 or 16 bits (`ksw2` [@li2018minimap2; @ksw2repo]; `BSAlign` [@shao2024bsalign]). `SeqAn` [@rahn2018seqan] provides batch C++ SIMD, and `CUDAlign` [@sandes2010cudalign] targets GPU megabase local alignment.
2. **Linear-space and checkpointed DP:** Hirschberg [@hirschberg1975linear] and Myers–Miller [@myers1988optimal] (in `EMBOSS stretcher` [@rice2000emboss]) achieve linear space, extended to local alignment [@huang1990space; @huang1991time], banded linear space [@chao1992aligning], divide-and-conquer affine alignment [@powell1999fast], checkpointed reduced-space DP [@grice1997reduced], and parallel linear-space recursion (`FastLSA` [@driga2006fastlsa]).
3. **Output-sensitive, volume-pruning, and anchoring methods:** Fickett [@fickett1984fast] restricted DP using an adaptive score bound, Ukkonen [@ukkonen1985algorithms] introduced exponential band doubling, and Spouge [@spouge1989speeding] formalised computational volumes. Wavefront Alignment (`WFA` [@marcosola2021fast; @wfa2lib]), generalised in scoring and complexity by Eizenga and Paten [@eizenga2022improving], led to $O(s)$-space `BiWFA` [@marcosola2023optimal], `Singletrack` [@lopezvillellas2026singletrack], `WFA-GPU` [@aguadopuig2023wfagpu], and Rust `bitfront` [@bitfront]. For edit distance, `A*PA`/`A*PA2` [@grootkoerkamp2024apa; @grootkoerkamp2024apa2] and `QuickEd` [@doblas2025quicked] combine admissible heuristics with band/volume pruning. Unique-match anchoring dates to `MUMmer` [@delcher1999mummer]; recently, the non-peer-reviewed `Waypoint` preprint [@dambrosio2026waypoint] introduced a disjoint-$k$-mer directional residual-potential certificate proving that an optimal affine alignment passes through certified interior cuts.
4. **Bit-vector parallelism:** Myers' 64-bit algorithm [@myers1999fast] underpins `edlib` [@sosic2017edlib] for unit-cost edit distance.

Nucleics Align extends Isaac Turner’s `seq-align` [@turner2017seqalign]. We distinguish the methods that we adapted from the results that we prove here.

- **Inherited and adapted primitives:** Gotoh's canonical tie-breaking from `seq-align`; striped SIMD [@farrar2007striped]; Suzuki–Kasahara difference encoding [@suzuki2018introducing]; checkpointed strip storage [@grice1997reduced]; Hirschberg/Myers–Miller [@hirschberg1975linear; @myers1988optimal; @chao1992aligning]; `BiWFA` [@marcosola2023optimal]; `A*PA`/`A*PA2` seed/strip pruning [@grootkoerkamp2024apa; @grootkoerkamp2024apa2]; Myers bit-vectors [@myers1999fast]; and `Waypoint`'s disjoint-$k$-mer residual-potential cut framework [@dambrosio2026waypoint].
- **Original algorithmic extensions and proofs:** (i) strict-margin canonical interior cut decomposition for equivalence-class single-affine tables (Proposition 2(ii), extending `Waypoint` Theorem 1 to preserve *every* tied-optimal path); (ii) affine gap-chaining seed admissibility (Proposition 1); (iii) strict global and canonical local diagonal band certificates (Lemmas 1–3); (iv) certified column-window strip replay for both global and local checkpointed traceback (Lemma 4); and (v) separate peeled-edge range-safety proofs for both fused compact-band and Hirschberg 8-bit SIMD kernels (Supplementary Section S4).
- **Systems integration:** The C11 library documents which modes preserve the scalar traceback.

---

## 2. System and methods

### 2.1 Software and alignment modes

We describe v2.3.0 throughout Sections 2 and 3. Section 4.5 reports a separate follow-up.

The C11 library uses POSIX threads and exposes a C and C++ interface in `include/nucleics_align.h`. The command-line tools use zlib to read compressed files. The substitution matrices come from the NCBI BLAST archive.

In Python, `align()` starts a process for each call and `align_pairs()` sends a batch through one process. The Perl wrapper keeps a process open with `--stdin`.

On x86-64 Linux, the portable build selects AVX2, SSE4.1 or SSE2 at run time. A native build can use AVX-512 on supported processors. Arm64 builds use NEON. The `NO_SIMD=1` build uses scalar operations.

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

**Choice of mode.** Use the default mode to reproduce scalar Gotoh traceback. In v2.3.0, a full-width fallback can require $mn$ bytes for traceback. Both `--linearabove` and `--linearfallback` can change how the program resolves ties if they select linear space.

For eligible global alignments, `--linear` bounds memory use by $O(T(m+n))$. It excludes free ends, forbidden gaps or mismatches and positive gap-opening scores. For closely related DNA with uniform scores, `--wfa` can reduce run time. The program switches to the default method if the scoring rules are incompatible or the calculation exceeds its budget.

For the best local hit, set `--maxhits 1 --minscore 1` and omit matrix printing. The command line otherwise sets a length-dependent threshold. The C API defaults to a minimum score of 1 and rebuilds the full matrices only if the caller requests another hit. The equivalent Python settings are `max_hits=1` and `min_score=1`. In Perl, use `maxhits => 1` and `minscore => 1`. Use `--fastlocal` if any optimal path is acceptable.

### 2.2 How the program resolves ties

The v2.3.0 implementation distinguishes three properties.

1. *Optimal score.* Each mode returns the optimal score for the specified single-piece affine model.
2. *Repeatability.* For a fixed mode, input and scoring model, changing the thread count or SIMD width preserves the output.
3. *Canonical traceback.* `default`, `NA_METHOD_FULL`, and single-hit `local --maxhits 1` preserve `seq-align`'s fixed predecessor priority (`GAP_A > GAP_B > MATCH`) and minimum-$(x, y)$ local end-cell selection, shifting gaps rightward in the input orientation.

Equal optimal scores do *not* guarantee identical sequence identity, mismatch positions, or biological interchangeability across tied optimal paths. For example, under default DNA scoring (`+1/-2/-4/-1`), aligning `GGATTAC` against `TCTGGTT` yields score $-13$ in both `default` (`---GGATTAC` / `TCTGGTT---`, identity $3/10 = 30.00\%$) and `--linear` (`G--GATTAC` / `TCTGGTT--`, identity $3/9 = 33.33\%$); on divergent protein pairs under BLOSUM62, tied paths frequently differ in match count as well.

On the six biological genome pairs in Table 2, `--linear` selects a different tied path from `default` on all six pairs (and `--wfa` on 1/6, *M. genitalium*), though all 6 DNA genome pairs showed zero difference in match count.

When aligning within a continuous reference sequence in its described orientation, canonical right-shifted placement agrees with the HGVS 3'-rule [@den2016hgvs] (except where HGVS restricts shifting across exon/intron boundaries; minus-strand transcripts and VCF 5' left-alignment [@tan2015unified] require dedicated downstream reference-aware normalisation).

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

## 3. Experimental setup

Primary benchmarks ran on an 8-core / 16-thread Linux desktop (AMD Ryzen 7 5700G, 62 GiB RAM, Pop!_OS 24.04, GCC 13.3.0, default `make -O3`, `powersave` governor, SMT active) using Nucleics Align v2.3.0 (source unchanged between `7fcfa91` and tag `v2.3.0`; logs in `benchmarks/results/pop-os-7fcfa91*.txt`, `pop-os-v2.3.0-revision.txt`, `pop-os-v2.3.0-council.txt`, and `pop-os-v2.3.0-waypoint.txt`). Cross-architecture v2.3.0 Waypoint-inspired, circular-mtDNA, and `bitfront` runs also executed on an Apple M5 Pro (macOS 27.3 / Darwin 27.3.0, Apple Clang 21.0, `NATIVE=1` NEON; `mac-m5pro-v2.3.0-waypoint.txt`, `mac-m5pro-v2.3.0-r3.txt`, and `mac-m5pro-v2.3.0-bitfront.txt`).

- **Datasets.** We aligned six genome pairs from NCBI RefSeq and GenBank (16.6–580 kb) as deposited. Only the human mitochondrial sequence contained an `N` (one base). We also tested a rotation of the chimpanzee sequence by −582 bp. The protein set comprised five pairs of full-length orthologues (390–3,066 amino acids, 49–99% identity).

We used two simulation protocols. In `gen_pairs.py`, each reference base has substitution probability $p$ (0.1%, 1%, 5% or 10%). Insertion and deletion each have probability $p/5$. The events are mutually exclusive. At 5% substitution, the probability of any edit is therefore 7% per reference base. We also tested independent random pairs and three unequal-length pairs with long indels (20 kb against 18.9–19.3 kb).

In `waypoint_suite.py`, the labelled rate is the total probability of an edit. Substitutions account for 60% of edits and indels for 40%. Thus the SynthLng 5% setting assigns 3% to substitutions and 2% to indels. The suite comprises 30 long-read pairs in five groups (OrigHiFi, ExtRevio, CompHiFi, SynthLng and ONTlong), including six below 1% error, and four pairs with a central tandem repeat of period seven.
- **Scoring and ambiguity codes:** Global DNA `+1/-2/-4/-1`; local DNA `+2/-2/-2/-1`; unit-cost `0/-1/0/-1`; Waypoint-protocol `0/-4/-6/-2`; proteins `BLOSUM62` (`-10/-1`, charging 11 for the first gap residue, matching `parasail` `open=11, extend=1`). Default DNA scoring treats case-insensitive equal symbols (including `N/N`) as matches and unequal symbols (including `N/A`, `R/A`, `U/T`) as mismatches. For `N`-masked viral consensus genomes, pass `--wildcard N 0` (setting `N` against all bases to 0) or supply a custom matrix via `--substitution_matrix` / `--substitution_pairs` (`--scoring` selects built-in presets; custom non-equivalence matrices disable cuts). Percentage identity is reported as $\text{matches} / \text{alignment\_columns}$.
- **Comparators and harnesses:** Pinned builds of `ksw2` (`289609b`, SSE4.1), `parasail` (`v2.6.2`, AVX2), `WFA2-lib` (`v2.3.5` / `cf3eb92`, `-O3 -march=native`, **explicit `wf_heuristic_none`**), `edlib` (`v1.2.7`), `SSW` (`a66636b`), and Rust `bitfront` (`v0.6.1`, `d2519eb`, Arm64 NEON). All supplementary drivers (`ablation_cuts.c`, `protein_inproc_matched.c`, `waypoint_suite.py`, `real_and_1mb_comparators.sh`, `mtdna_rotation.py`, `bitfront_bench.py`) are archived in `benchmarks/` under manuscript tag `v2.3.0-paper`. Every comparator was asserted to return the identical optimal score on every completed pair except the saturated 16-bit `SSW` 1% local runs (Table 4).

---

## 4. Results

### 4.1 Genome pairs

The relative speed of the two aligners varied across the six genome pairs (Table 2). On one thread, Nucleics Align took 228.6–234.3 ms for *M. genitalium* compared with 422.1 ms for exact BiWFA. For SARS-CoV-2 against SARS-CoV-1, the default mode took 103.9 ms and BiWFA took 507.0 ms. Both took 4.0 ms for Wuhan against Omicron. BiWFA was faster for the 197 kb mpox virus pair (5.5 versus 16.5 ms).

The two human and chimpanzee mitochondrial records start 582 bases apart on the circular genome. This offset prevented certified cuts. On the deposited sequences, single-threaded `--linear` took 69.9 ms and BiWFA took 68.1 ms. The default mode took 108.8 ms and used 266 MiB.

Rotating `NC_001643.1` by −582 bp to match the origin of `NC_012920.1` increased alignment identity from 85.19% to 90.93% and the score from 10,632 to 12,051. In a separate Apple M5 Pro experiment with cuts disabled, rotation reduced time from 130.4 to 28.1 ms and peak memory from 269.1 to 44.2 MiB. Enabling the 25 certified cuts reduced these figures further to 22.5 ms and 33.9 MiB (Supplementary Table S6B).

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

We measured scaling from 5 kb to 1 Mb (Table 3 and Figure 3a). For the 1 Mb pairs with 1% substitution, we interleaved three single-thread runs for each of seeds 11–13. Exact BiWFA took 4,006.4–4,084.1 ms. Nucleics Align took 132.5–136.2 ms with `--wfa`, 151.9–155.5 ms in the default mode and 173.9–175.5 ms with `--linear`. We calculated the speed ratio within each seed before taking the median. This gave 29.8 for `--wfa`. Dividing the aggregate medians would give 30.1.

At 0.1% substitution, BiWFA took less time across the 100 kb to 1 Mb range. At 5% substitution, the program could not certify cuts. With eight threads, v2.3.0 in linear space took 728.2 ms and 35 MiB for 300 kb, and 29.8 s and 133 MiB for 1 Mb.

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

### 4.3 Comparisons across five seeds, proteins and thread counts

For each of the six global affine workloads, at least one single-threaded Nucleics Align mode had a lower median time than the other libraries (Table 4 and Figure 2b). At 1% substitution, `--wfa` took 4.2 ms at 20 kb and 7.2 ms at 50 kb. Exact BiWFA took 6.4 and 18.5 ms respectively. We tested externally banded ksw2 only at 1% substitution. At 10%, the band from Lemma 1 covered about 30% of the matrix.

For divergent and unrelated pairs, single-threaded `--linear` used 3.7–6.5 MiB. Unbanded ksw2 took 5.3–8.3 times as long and 32-bit parasail took 11.7–19.9 times as long.

For unit-cost edit distance at 50 kb and 1% substitution, `--scoreonly` took 5.0 ms and edlib took 5.8 ms. Edlib was faster at 10% and on unrelated pairs. For local alignment at 20 kb, 16-bit SSW saturated at 32,767 at 1% substitution. At 10%, SSW took 125.6 ms compared with 215.1 ms for single-threaded default mode. On unrelated pairs, `--fastlocal` took 401.9 ms compared with 523.6 ms for SSW.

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

In command-line tests on the four larger proteins, parasail scan took 1.18–1.29 times as long as the single-threaded default mode (Table 5 and Figure 3b). For TP53, `--linear` used 2.5 MiB compared with 2.0 MiB for parasail.

We also timed 15 warm library calls, including allocation and release of the results for both libraries (Supplementary Table S3). Across the five proteins, parasail scan took 0.063–2.668 ms, default mode took 0.304–7.498 ms and single-threaded `--linear` took 0.236–7.817 ms.

Across six workloads, eight threads reduced the run time of `--linear` by a factor of 3.28–4.79 (Supplementary Table S4). On three unequal-length pairs with long indels, single-threaded `--wfa` took 14.0 ms, default mode took 18.0 ms and BiWFA took 33.5 ms.

**Table 5. Real protein orthologues under BLOSUM62 (`-10/-1`, `pop-os`; median CLI wall ms / peak RSS MiB of 3 runs; matched-allocation 1T in-process medians in Supplementary Table S3).** Bold marks fastest 1T CLI global mode; italic marks faster 8T runs.

| Protein pair (NCBI Accessions) | Len. (aa) | Id. | `parasail` scan | `parasail` str. | `default` (1T) | `--linear` (1T) | `--linear` (8T) | `--scoreonly` | Local (8T) | Score |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Human/Mouse TP53 (`NP_000537.3`, `NP_035770.2`) | 393/390 | 76.77% | **2.1**/2.0 | 2.3/2.0 | 2.3/2.8 | 2.2/2.5 | 2.3/2.4 | 2.0/2.5 | 2.3/2.9 | 1,540 |
| Human POLR2A/Yeast Rpo21 (`NP_000928.1`, `NP_010141.1`) | 1,970/1,733 | 49.09% | 6.5/8.2 | 13.7/8.1 | **5.6**/6.9 | 6.0/2.6 | 6.1/2.6 | 4.0/2.6 | 7.3/7.2 | 4,630 |
| Human/Mouse BRCA1 (`NP_009225.1`, `NP_033894.3`) | 1,863/1,812 | 55.76% | 6.4/8.0 | 13.6/8.0 | **5.3**/6.7 | 5.8/2.7 | 5.9/2.7 | 3.9/2.6 | 7.0/7.5 | 4,827 |
| Human/Mouse MTOR (`NP_004949.1`, `NP_064393.2`) | 2,549/2,549 | 98.94% | 10.1/14.1 | 24.1/14.0 | 8.0/10.8 | **8.0**/2.6 | *5.8*/2.6 | 4.0/2.6 | 11.4/11.9 | 13,042 |
| Human/Mouse ATM (`NP_000042.3`, `NP_031525.2`) | 3,056/3,066 | 83.84% | 13.9/19.5 | 34.3/19.4 | 10.8/12.8 | **10.4**/2.7 | *6.9*/2.7 | 4.7/2.7 | 15.1/14.6 | 13,333 |

### 4.4 Simulated long reads and tandem repeats (v2.3.0)

We generated 34 simulated pairs from independent, uniformly distributed reference bases. We used the Waypoint study [@dambrosio2026waypoint] as a guide because we could not obtain its replay scripts. We used scores of `0/-4/-6/-2` and disabled the adaptive heuristic in WFA2 BiWFA with `wf_heuristic_none`. We ran three repetitions on AVX2 and five on NEON (Supplementary Table S5).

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

For each long-read pair, we divided the time for exact BiWFA by the time for each Nucleics Align mode. We then took the median of the 30 ratios for each host and mode. We analysed the four tandem-repeat pairs separately. Table 6 summarises the results. The mix of inputs matters. On AVX2, the median for the default mode ranged from 0.82 for OrigHiFi to 4.10 for SynthLng.

On the 100 kb simulated ONT pair with 10% error, the default mode took 492.6 ms on AVX2 and 448.6 ms on NEON. BiWFA took 1,163.8 ms and 740.1 ms respectively. BiWFA was faster on the 30 kb ONT pair with 8% error and on both tandem-repeat pairs with 2% divergence.

In a separate command-line test on Apple M5 Pro, we compared five pairs with bitfront v0.6.1 (Supplementary Table S6C). On the 100 kb ONT pair with 10% error, bitfront took 64.2 ms compared with 442.5 ms for the default mode and 726.9 ms for `--linear`. These measurements include process startup, which took about 4 ms on small inputs.

The Waypoint authors reported median speed ratios of 11.67 on AVX2 and 12.25 on M1 Max against BiWFA. Their preprint describes additional certificates for envelopes, plateaux and tandem repeats. We did not independently reproduce those measurements.

### 4.5 Follow-up at commit `5029a91`

We repeated the 34-pair comparison at commit `5029a91` after changes to checkpointing, indexing and search bounds. The new corridor calculation divides the first sequence into disjoint pieces of up to 512 bases. Lower bounds on the cost of aligning the remaining pieces restrict the diagonals that can still lead to an optimal score. For short pairs in regular files, the score-only mode can also process several pairs of similar length in parallel using SIMD.

On one thread, the default mode took less time than exact BiWFA for 27 of 30 long-read pairs on the Ryzen 7 5700G and 26 of 30 on the Apple M5 Pro. The median time ratios were 2.02 and 2.10 respectively. BiWFA remained faster than the default mode on both 2% tandem-repeat pairs on both hosts.

For 4,000 unrelated 150 bp pairs, single-threaded batch scoring took 16.1 ms on the Ryzen and 17.9 ms on the M5 Pro. The corresponding v2.4.0 times were 297.6 ms and 197.7 ms. These are whole-batch command-line times. Supplementary Table S7 separates these measurements from the in-process long-read results. The comparison covers all intervening changes and does not isolate the contribution of any one optimisation.

---

## 5. Discussion

An optimal score alone does not determine where a gap appears. The default mode retains all tied paths that can affect the scalar traceback. This distinction matters when two programs agree on a score but place a gap at different positions in a repeat.

Sequence similarity affects the work that each algorithm performs. When unique matches certify interior cuts, the program can solve shorter subproblems. In the v2.3.0 study, the three global modes were 23.1–29.8 times as fast as exact BiWFA on simulated 1 Mb DNA at 1% substitution. At 0.1%, BiWFA was faster. It can process these closely related pairs without first building a *k*-mer index.

The choice also depends on whether the caller starts a process for each pair. For the five protein pairs, parasail scan was 2.7–4.8 times as fast as the default mode in matched library calls. In the command-line tests on the four larger proteins, parasail used 3.0–7.2 times as much peak resident memory as `--linear`.

### Limitations and future work

1. **Scoring model and biological scope:** Nucleics Align implements single-piece affine gaps rather than dual-piece convex affine gaps (`minimap2`/`ksw2` [@li2018minimap2], `WFA2-lib` `affine2p` [@wfa2lib], `Waypoint`'s dual-affine cuts [@dambrosio2026waypoint], and piecewise-linear formulations [@gotoh1990optimal]), which are biologically preferable for kilobase-scale structural variants; extending Lemmas 1–3 and Propositions 1–2 requires substituting the smaller second extension penalty $g_{e2}$, widening certified bands. Protein benchmarks cover five full-length orthologues (49–99% identity) rather than twilight-zone ($<30\%$) domain searches, and long-read benchmarks use reconstructed simulated reads rather than empirical sequencing reads.
2. **Memory versus canonical traceback:** In v2.3.0, although cuts and the 256 MiB band checkpoint trigger keep most workloads compact, wholly unbanded unrelated pairs in `default` (or `--wfa` after budget exhaustion) still allocate $mn$ bytes (2.34 GiB at 50 kb). Only explicit `--linear` guarantees $O(T(m+n))$ global memory, and requesting a second local hit rebuilds $12mn$-byte matrices.
3. **Comparator scope:** `Waypoint` [@dambrosio2026waypoint] (no source located in the Zenodo record as of December 2026) and GPU-only `WFA-GPU` [@aguadopuig2023wfagpu] could not be benchmarked on our CPU harness; `bitfront` [@bitfront] was evaluated on five Arm64 long-read pairs (Supplementary Table S6C); open-source `Singletrack` [@lopezvillellas2026singletrack], Rust `A*PA2` [@grootkoerkamp2024apa2], `QuickEd` [@doblas2025quicked], `BSAlign` [@shao2024bsalign], and C++ `SeqAn` [@rahn2018seqan] were outside the C comparator harness.

---

## Availability, acknowledgements, and declarations

- **Code and data availability.** The repository tag `v2.3.0-paper` identifies the original study. The follow-up uses commit `5029a91`. The repository includes the benchmark logs in `benchmarks/results/` and citation details in `CITATION.cff`. The biological sequences come from public NCBI RefSeq and GenBank records.
- **Acknowledgements:** Extends Isaac Turner's `seq-align` (Unlicense); matrices in `scoring/` derive from NCBI BLAST.
- **Funding & competing interests:** Funded by Nucleics Pty Ltd. Daniel Tillett is founder and director of Nucleics Pty Ltd; the software is open-source (BSD 3-Clause) with no patents or commercial restrictions.
- **AI-assisted technologies:** Large language models (Claude, Codex, and Gemini) assisted with software optimisation, code auditing, testing, and language editing. All code changes passed the ~11.4 million-assertion differential test suite, no proprietary data were shared, and all algorithms, proofs, benchmarks, and claims were verified by the author.

---

## References

*(Rendered from `paper/references.bib` via BibTeX / Pandoc `--citeproc`.)*
