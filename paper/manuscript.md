---
title: "Nucleics Align: fast, exact affine-gap pairwise alignment with certified deterministic traceback"
author: "Daniel Tillett^[Nucleics Pty Ltd; daniel@nucleics.com; ORCID: 0000-0003-1061-0489]"
date: "12 Dec 2026"
bibliography: references.bib
---

## Abstract

**Background:** Exact pairwise sequence alignment with affine gap penalties remains necessary whenever heuristic mappers may miss optimal alignments or when reproducible scores and deterministic tie-breaking are required. Existing exact libraries face steep trade-offs in runtime and memory across sequence lengths, divergence levels, and substitution matrices.

**Results:** Nucleics Align (v2.1.0) is a portable C11 library and command-line suite for exact global and local pairwise alignment with no external alignment-library dependencies. Its default matrix paths combine 1-byte-per-cell traceback, peeled-edge 8- and 16-bit difference-encoded striped SIMD with prefix-scan carry propagation, strict global and local band certificates, an affine gap-chaining seed bound, and checkpointed strip storage—preserving byte-identical deterministic Gotoh traceback across every default optimisation. Optional linear-space (`--linear`), budgeted bidirectional wavefront (`--wfa`), score-only (`--scoreonly`), and verified fast-local (`--fastlocal`) modes guarantee the identical optimal score. On 20–50 kb DNA on an 8-core Linux desktop (AMD Ryzen 7 5700G), single-threaded `--linear` uses 3.1–6.3 MiB peak resident set size (RSS) and is 3.9–21.7-fold faster than unbanded `ksw2` (SSE4.1) and 8.5–52.1-fold faster than 32-bit `parasail` AVX2 `scan`. `WFA2 BiWFA` is 1.7–2.1-fold faster than `--wfa` at 1% nominal substitution, whereas single-threaded `--linear` is 2.1–2.4-fold faster at 10% and 14.8–19.1-fold faster on unrelated pairs (up to 54.6-fold on 8 threads). At 1 Mb and 1% substitution, 8-thread default alignment (3.06 s, 296 MiB) and `--linear` (3.96 s, 50 MiB) both outperform single-threaded `WFA2 BiWFA` (4.29 s). On 197 kb Mpox genomes, certified banded best-hit local alignment finishes in 180.5 ms (18.1 MiB) and global `--wfa` in 7.4 ms (3.9 MiB). On five BLOSUM62 protein orthologues, `parasail` `scan` is fastest in-process (2.3–3.7-fold), while `--linear` cuts peak CLI RSS 3.4–7.8-fold on the four larger proteins.

**Conclusions:** Nucleics Align unifies deterministic certified banding, difference-encoded SIMD, linear-space divide-and-conquer, and bidirectional wavefront alignment in one C11 package, giving explicit control over traceback determinism, memory, and speed from multi-thousand-residue proteins to megabase DNA.

**Availability:** Source code, C11/C++ API, CLI tools, Python 3 and Perl wrappers, and benchmark harnesses are released under the BSD 3-Clause licence at https://github.com/DanielTillett/nucleics-align.

---

## 1. Introduction

Exact pairwise sequence alignment by dynamic programming (DP) has underpinned sequence comparison for more than five decades. Needleman and Wunsch formulated optimal global alignment [@needleman1970general], Smith and Waterman formulated optimal local alignment [@smith1981identification], Gotoh reduced affine gap-penalty alignment from cubic to quadratic time using three coupled states [@gotoh1982improved], and Altschul and Erickson clarified the path-level subtleties of optimal affine traceback [@altschul1986optimal]. Under an affine model, a contiguous insertion or deletion of $\ell \ge 1$ residues scores $g_o + \ell g_e$, penalising gap initiation more heavily than extension so that contiguous indels are preferred over scattered single-residue gaps.

While heuristic seed-and-extend mappers such as BLAST+ [@altschul1990blast; @camacho2009blastplus] and minimap2 [@li2018minimap2] dominate database search and read mapping, exact pairwise alignment remains essential when comparing viral and organelle genomes, validating variants across complex indels, aligning proteins with BLOSUM [@henikoff1992amino] or PAM [@dayhoff1978model] matrices, or establishing ground-truth references for heuristic tools.

Four main families of exact acceleration have been developed:

1. **SIMD vectorisation and multi-threading.** Early vectorised aligners exploited anti-diagonal or query-profile parallelism [@wozniak1997using; @rognes2000sixfold]. Farrar's striped SIMD layout [@farrar2007striped] moved intra-row gap dependencies into a lazy-F correction pass and underpins `SSW` [@zhao2013ssw; @sswrepo] and `parasail` [@daily2016parasail]. Prefix-scan carry propagation was introduced for GPU Smith--Waterman [@khajehsaeed2010acceleration], used in `parasail`'s scan kernels [@daily2016parasail], and adapted inside Block Aligner [@liu2023block]. Suzuki and Kasahara [@suzuki2018introducing] showed that storing vertical and horizontal score differences keeps lane values within 8 or 16 bits independently of sequence length, as used in `ksw2` [@li2018minimap2; @ksw2repo]. `SeqAn` [@rahn2018seqan] combines vectorised DP with multi-threading in C++.
2. **Linear-space divide-and-conquer.** Hirschberg [@hirschberg1975linear] solved longest common subsequence in linear space, Myers and Miller [@myers1988optimal] extended the method to affine-gap global alignment (also available in EMBOSS `stretcher` alongside full-matrix `needle` [@rice2000emboss]), Huang, Hardison and Miller [@huang1990space] introduced linear-space local alignment (with improved time efficiency by Huang and Miller [@huang1991time]), and Chao et al. [@chao1992aligning] combined linear-space alignment with diagonal banding.
3. **Output-sensitive and volume-pruning methods.** Fickett [@fickett1984fast] introduced band-doubling with an out-of-band score bound, Ukkonen [@ukkonen1985algorithms] bounded edit-distance work by $O(s\min(m, n))$, and Spouge [@spouge1989speeding] formalised computational volumes. For affine gaps, Wavefront Alignment (`WFA`) [@marcosola2021fast; @wfa2lib] runs in $O(ns)$ worst-case time and $O(s^2)$ space; Eizenga and Paten [@eizenga2022improving] generalised its scoring; Bidirectional WFA (`BiWFA`) [@marcosola2023optimal] reduces auxiliary wavefront space to $O(s)$; and `Singletrack` [@lopezvillellas2026singletrack] demonstrated a 3-fold reduction in affine backtrace storage inside a modified `WFA2-lib`. For unit-cost edit distance, `A*PA` [@grootkoerkamp2024apa] introduced admissible chaining seed heuristics and `A*PA2` [@grootkoerkamp2024apa2] added strip-based computational volumes.
4. **Bit-vector parallelism.** For unit-cost Levenshtein edit distance, Myers' bit-vector algorithm [@myers1999fast] computes 64 DP cells per machine word and underlies `edlib` [@sosic2017edlib].

Existing libraries each excel in part of this space. `edlib` is restricted to unit-cost edit distance. `WFA2` and `BiWFA` excel on closely related DNA pairs, but their work grows with normalised penalty $s$ and they do not support general protein substitution matrices. `parasail` and `ksw2` support general scoring well, yet run single-threaded per pair and require gigabytes of peak RSS for 50 kb global traceback. `SSW` targets 16-bit local alignment without global affine alignment, `EMBOSS` is scalar, and `SeqAn` is a C++ template library.

Nucleics Align extends Isaac Turner's `seq-align` [@turner2017seqalign], preserving its exact Gotoh recurrence and deterministic tie-breaking while integrating all four exact acceleration families into one portable C11 library and CLI suite. Its central design invariant is strict: every default global and local optimisation produces the exact same score and alignment, byte for byte, as the scalar Gotoh baseline.

---

## 2. System and Methods

Nucleics Align (v2.1.0) is implemented in portable C11 with no external alignment-library dependencies and no bundled third-party code. The static library (`src/lib`, `libalign.a`) links only against POSIX threads and exposes an opaque C11/C++ API (`include/nucleics_align.h`) returning status codes rather than calling `exit()`. The CLI suite (`needleman_wunsch`, `smith_waterman`, `lcs`) adds `zlib` for compressed input, accompanied by Python 3 and Perl wrappers.

### 2.1 Alignment modes and dispatch

Let $A$ and $B$ be sequences of lengths $m = |A|$ and $n = |B|$, with length difference $D = m - n$. Table 1 summarises all alignment modes, their scoring scope, complexity, and traceback guarantees.

**Table 1. Summary of Nucleics Align v2.1.0 execution modes, complexity, and traceback guarantees.** $s$ denotes the normalised wavefront penalty (Section 2.5); $w$ denotes active band width and $h$ strip height.

| Mode | Scoring scope | Time complexity | Storage / working memory | Threaded | Canonical traceback |
|---|---|---|---|---|---|
| Full three-matrix global (`--printmatrices` or non-striped flags) | All supported scoring & flags | $O(mn)$ | $O(mn)$, 12 score bytes/cell | Yes (striped) / No (scalar flags) | Yes |
| Compact global (`full`, unbanded) | Striped-eligible affine scoring | $O(mn)$ | $O(mn)$, 1 trace byte/cell + row buffers | Yes | Yes |
| Certified global band (`full`, default) | Penalised affine ($g_o, g_e \le 0$) | Proportional to pruned band area + retries | 1 byte/cell in band, or $wh + 12w\lceil n/h\rceil$ checkpointed | Yes | Yes |
| Linear space (`--linear`) | Penalised affine ($g_o \le 0$, no free-end/no-gap flags) | $O(mn)$ worst case; banded / Myers accelerated | $O(m + n)$ working + output strings | Yes | May differ |
| Wavefront (`--wfa`) | Uniform match/mismatch + affine ($p_x, p_e > 0, p_o \ge 0$) | $O(ns)$ bounded by work budget | $O(s)$ ring buffers + $O(m+n)$ I/O (exceptional base case) | No | May differ |
| Score-only (`--scoreonly`) | Unit-cost or linear-eligible affine (else matrix fallback) | Banded Myers, budgeted WFA, or banded/full SIMD | $O(m + n)$ on linear/WFA/Myers paths | Yes (SIMD) | No traceback |
| Certified best-hit local (`--maxhits 1`) | Compact local ($g_o, g_e \le 0$, $s_{\max} > 0$) | Band-area scan + traceback (quadratic worst case) | Band checkpoints + replay buffers | Yes | Yes |
| Fast local (`--fastlocal`) | Compact single-hit local ($g_e \le 0, g_o + g_e \le 0$) | Banded/full scans + BiWFA or linear reconstruction | $O(m + n)$ scans + sub-rectangle reconstruction | Yes (scans) | May differ |

Global dispatch in `needleman_wunsch` routes `--scoreonly` through Ukkonen-banded Myers bit-vector alignment under unit costs (`0 / -1 / 0 / -1`), then budgeted score-only WFA on eligible affine scoring, then banded or full striped linear-space passes (falling back to the matrix aligner only on unsupported flags). Explicit `--linear` invokes Hirschberg/Myers--Miller directly. Default alignment optionally attempts `--wfa` (within its diagonal-update budget) or `--linearabove <n>`; if either is unsupported or exhausts its budget (excluding allocation failure, which returns immediately), control proceeds to the compact 1-byte-per-cell matrix aligner. The matrix aligner probes band profitability with a short score-only WFA pass (default 16 diagonal updates per residue of $A$) or a 12-mer heuristic, fills a certified band if estimated work improves upon an unrestricted fill, and otherwise executes an unrestricted 8/16-bit difference-encoded or 32-bit compact striped fill (Figure 1). When `--linearfallback` is enabled, allocation failure during matrix setup redirects to `--linear` (note that checked entry points reject unrepresentable `size_t` dimensions prior to matrix allocation).

![Figure 1. Global alignment dispatch in `needleman_wunsch` (v2.1.0). The default compact path (blue) estimates a trial band via a WFA probe or 12-mer guess, certifies exactness posteriorly ($S_{\text{out}}(b) < L$, Section 2.4), and fills pruned peeled-edge 8/16-bit difference-encoded strips (or an unrestricted compact matrix when banding is unprofitable); unsupported scoring flags use the scalar three-matrix fill. All matrix paths preserve byte-identical Gotoh tie-breaking. Opt-in `--wfa` (dashed), `--linear`, and `--scoreonly` guarantee the identical optimal score.](figures/fig1_architecture.svg)

### 2.2 Compact traceback and deterministic tie-breaking

Standard Gotoh DP maintains three 32-bit matrices (`MATCH`, `GAP_A`, `GAP_B`; 12 bytes/cell, or ~4.47 GiB for $20{,}000^2$ cells). Compact mode packs the three 2-bit predecessor states into one byte per cell while retaining only active frontier rows, cutting matrix storage 12-fold. Above 1 MiB, traceback buffers grow by 1.25-fold rather than doubling to avoid multi-gigabyte over-allocation.

Every default matrix path—scalar, unbanded compact, certified banded, checkpointed strip-kept, and difference-encoded—enforces identical deterministic traceback. At each step, the current state fixes the coordinate step (`GAP_A`: $(x, y-1)$; `GAP_B`: $(x-1, y)$; `MATCH`: $(x-1, y-1)$), and the predecessor state is selected in strict priority `GAP_A`, `GAP_B`, `MATCH`. Global alignment starts at $(m, n)$ using the same state priority; local alignment starts in `MATCH` at the highest-scoring cell, breaking ties by lowest end coordinate $x$, then $y$. This rule shifts gaps consistently toward the right end of homopolymer runs.

### 2.3 Portable striped SIMD and peeled-edge difference encoding

Striped DP kernels use portable GCC/Clang vector extensions rather than architecture-specific intrinsics (only WFA match extension uses runtime-dispatched AVX2 intrinsics on x86-64 with a portable 8-byte fallback). On x86-64 Linux, function multi-versioning (`target_clones` for `avx2`, `sse4.1`, and `default` SSE2) embeds all three paths in one portable binary (8 × 32-bit lanes under GCC; 4 × 32-bit under Clang). `NATIVE=1` (`-march=native`) enables 16 × 32-bit AVX-512 vectors where present, and Arm64 builds target NEON automatically.

Each fill follows Farrar's striped layout [@farrar2007striped] with prefix-scan inter-lane carry propagation [@khajehsaeed2010acceleration; @daily2016parasail; @liu2023block] for the horizontal `GAP_B` dependency along each row, reducing lazy-F sweeps along banded rows to a single pass. To maximise lane density without sacrificing exactness:

- **Global full and banded compact fills** encode vertical and horizontal score differences [@suzuki2018introducing], fitting 8-bit lanes (32 lanes under AVX2) for standard DNA scoring and 16-bit lanes for wider matrices such as BLOSUM62 independently of sequence length (subject to absolute-score and allocation limits). Inside banded strips, out-of-band floor values would violate bounded-difference invariants; Nucleics Align therefore peels the strip's top row and leftmost column in exact 32-bit scalar, validates that adjacent boundary differences lie in $[-P, S + P]$ (where $S = s_{\max}$, $T = -s_{\min}$, $P = -(g_o + g_e)$), checks the banded range conditions $U = S + 2P$, $D' = U + \max(T, 2P)$, $F - U \ge \text{INT}_{\min}$, $2U \le \text{INT}_{\max}$, and $F < -(D' + U)$ for lane floor $F$, and executes the 8- or 16-bit difference kernel on the interior (falling back to 32-bit striped blocks whenever validation fails; proof in Appendix D).
- **Local fills** start in 8-bit lanes when scores may fit and widen to 16- or 32-bit lanes on saturation risk (the certified banded forward scan uses 32-bit striped blocks).
- **Linear-space passes** use 8-bit difference-encoded blocks for DNA when the same range invariants hold and 16-bit relative score blocks for wider matrices such as BLOSUM62, including inside peeled-edge banded strips.

### 2.4 Certified global banding, strip pruning, affine seeds, and strip-kept storage

Assume standard affine scoring with fully penalised terminal gaps, $g_o \le 0$, $g_e \le 0$, $s_{\max} = \max(0, \max_{a,b} S(a,b))$, and $\Delta = s_{\max} - 2g_e > 0$ (if $\Delta = 0$, banding is disabled). Define $C = s_{\max}\min(m, n) + g_e|D|$ and the closed diagonal band $B(b) = \{(x, y) : \min(0, D) - b \le x - y \le \max(0, D) + b\}$ for $b \in \mathbb{Z}_{\ge 0}$.

**Lemma 1 (Strict global band certificate).** *Let $S_{\text{out}}(b)$ be the maximum score of any global path visiting a cell outside $B(b)$. Given any feasible global alignment score $L$ achieved inside $B(b)$ (or any certified lower bound $L$ on the optimum), choosing*
$$b \ge \left\lfloor \frac{C - L}{\Delta} \right\rfloor$$
*guarantees the strict inequality $S_{\text{out}}(b) < L$. Consequently, every optimal and tied-optimal global path lies wholly inside $B(b)$, and deterministic Gotoh traceback inside $B(b)$ is byte-identical to unrestricted full-matrix traceback.* (Proof in Appendix A.)

Heuristic 12-mer sampling is used solely to decide whether to attempt banding; exactness depends exclusively on the posterior check of Lemma 1 against the achieved score $L$. If Lemma 1 fails with required half-width $\text{need} = \lfloor (C - L)/\Delta \rfloor > b$, the band is widened to $\max(\text{need}, 2b)$ and re-run until certified or abandoned for an unrestricted compact fill.

**Computational-volume strip pruning.** Following `A*PA2` [@grootkoerkamp2024apa2] and Spouge [@spouge1989speeding], banded fills proceed in horizontal strips. Once a feasible lower bound $L$ is known and $g_e < 0$, any completion from a strip-bottom cell $(x, y)$ with best state score $v$ and remaining lengths $r_i = m - x$, $r_j = n - y$ scores at most $U(x, y) = v + s_{\max}\min(r_i, r_j) + g_e|r_i - r_j|$. Cells with $U(x, y) < L$ are pruned; each surviving cell on diagonal $d = x - y$ can deviate by at most
$$k = \left\lfloor \frac{U(x, y) - L}{s_{\max} - 2g_e} \right\rfloor$$
diagonals beyond $[\min(d, D), \max(d, D)]$ while still reaching score $\ge L$. The next strip's column window is the enclosing interval of surviving diagonal intervals clipped to $B(b)$, preserving all qualifying prefixes inductively (Appendix A).

**Affine gap-chaining seed bound.** Band strips are tightened further by an affine generalisation of the `A*PA` chaining seed heuristic [@grootkoerkamp2024apa]. Non-overlapping $k$-letter words of $A$ are matched against $B$ indexed by an 11-bit stable LSD radix sort ($\lceil k\cdot\text{bits}/11 \rceil$ passes, with `qsort` fallback) and located by binary search with an early repeat cutoff (`SEEDS_MAX_COPIES`) to prevent quadratic scans on repetitive inputs; strips advance a monotonic seed cursor using reusable scratch buffers. Converting scores to non-negative penalties $O = -2g_o$, $\gamma = s_{\max} - 2g_e$, and $X = 2(s_{\max} - s_{\text{mis},\max})$ [@eizenga2022improving], each disrupted seed incurs at least $c = \min\big(X,\; O + \gamma,\; \lfloor(O + 2\gamma)/2\rfloor,\; k\gamma\big)$.

**Proposition 1 (Affine seed admissibility).** *Combining consecutive matched-seed diagonal shifts and skipped-seed costs via their maximum (refunding one gap-open penalty $O$ for an active gap at the strip boundary, discounting between boundary samples by the per-column Lipschitz bound $L_{\text{lip}} = \max(O + \gamma, c)$, and intersecting with $U(x, y)$) yields an admissible upper bound on every completion score; excluding high-copy seeds and relaxing seeds beyond the 64-seed lookahead window preserves admissibility.* (Proof in Appendix B.)

**Checkpointed strip-kept storage.** When estimated band traceback exceeds one quarter of physical RAM (defaulting to 1 GiB if unavailable), Nucleics Align keeps only strip boundary rows during the forward pass (running forward strips `score_only` to skip discarded traceback stores) and refills one strip at a time during traceback. For strip width $w$, strip height $h$, and $n$ rows, principal memory is approximately $wh + 12w\lceil n/h \rceil$ bytes, motivating $h \approx \sqrt{12n}$.

### 2.5 Budgeted bidirectional wavefront alignment (`--wfa`, `--wfabudget`)

When scoring reduces to one match score $\ell$, one mismatch score $\mu$, and affine penalties $g_o, g_e$ satisfying $p_x = 2(\ell - \mu) > 0$, $p_o = -2g_o \ge 0$, and $p_e = \ell - 2g_e > 0$ [@eizenga2022improving], Nucleics Align normalises penalties by $g = \gcd(p_x, p_o, p_e)$, advances wavefronts by normalised penalty $s$ [@marcosola2021fast], and recovers the exact global score via $S^* = (\ell(m + n) - gs)/2$.

For progressing splits above $m + n = 2{,}048$, Nucleics Align uses Bidirectional WFA (`BiWFA`) [@marcosola2023optimal], freeing both directional rings before recursive descent so auxiliary wavefront state is $O(s)$ (in addition to $O(m + n)$ sentinel-padded sequence and output storage; short sub-problems $m + n \le 2{,}048$ and exceptional non-progressing endpoint splits fall back to retained-wavefront traceback). Each wavefront step separates a branch-free `target_clones` interior compute loop (using a reusable null wavefront) from 32-byte AVX2 `pcmpeqb`/`movemask` match extension (8-byte portable fallback), trims empty outer diagonals, and caps total diagonal updates at $\min(2^{28},\; 256(m + n))$ (adjustable via `--wfabudget`). The same vectorised step and bidirectional meet-in-the-middle extension (activated when $m + n > 4{,}096$) power `alignment_wfa_score()`, serving affine `--scoreonly`, global band probing, Hirschberg root lower-bound seeding, and local diagonal certificates.

### 2.6 Linear-space global alignment (`--linear`) and banded Myers bit-vector

The `--linear` aligner implements Hirschberg/Myers--Miller divide-and-conquer [@hirschberg1975linear; @myers1988optimal] with budgeted WFA root lower-bound seeding, peeled-edge 8-bit difference-encoded (DNA) and 16-bit relative (protein) banded passes [@chao1992aligning; @farrar2007striped], `A*PA2` strip narrowing, two-level intermediate row reuse, and lazy SIMD scratch allocation. Working memory is $O(n)$ (with constant-factor overhead for row reuse and per-thread buffers) plus $O(m + n)$ for output strings.

Under unit-cost edit distance (`0 / -1 / 0 / -1`), `--scoreonly` invokes Myers' 64-bit bit-vector algorithm [@myers1999fast] inside an Ukkonen exponential band [@ukkonen1985algorithms] starting at $K_0 = \max(64, |m - n|)$ and doubling while $K < \lfloor \min(m, n)/2 \rfloor + |m - n|$ (requiring $> 4$ machine words), falling back to full-width Myers (1 thread) or multi-threaded striped SIMD. In `--linear`, eligible unit-cost sub-problems with a usable score bound and empty reuse chains compute split rows via banded Myers (`alignment_myers_row_banded()`), masking unreachable columns outside the edit-distance bound; unbanded 1-thread unit-cost sub-problems use full-row Myers.

### 2.7 Certified exact banded local alignment (`--maxhits 1` and `--fastlocal`)

For compact single-hit local alignment (`--maxhits 1`) above $2^{24}$ matrix cells, Nucleics Align first checks whether a budgeted global WFA score $L > 0$ certifies a narrow diagonal band under $s_{\max} > 0$, $g_o \le 0$, $g_e \le 0$ and unrestricted affine transitions. Let $P = -(g_o + g_e) \ge 0$.

**Lemma 2 (Certified local score band).** *Setting $q = \lceil L / s_{\max} \rceil$, every local alignment scoring at least $L$ stays wholly within diagonals $q - n \le x - y \le m - q$.*

**Lemma 3 (Certified canonical local traceback band).** *Let $R = L - s_{\max} - 2P$. Whenever $R > 0$ and $1 \le q_t = \lceil R / s_{\max} \rceil \le \min(m, n)$, restricting the Smith--Waterman recurrence to $[q_t - n, m - q_t]$ (with out-of-band predecessors clamped to $0$) preserves the optimal score, canonical end cell, and every tied-optimal predecessor decision along the traceback, yielding byte-identical deterministic Gotoh output.* (Proofs of Lemmas 2 and 3 in Appendix C.)

When the widened band of width $w = (m - q_t) - (q_t - n) + 1$ satisfies $w + \max(64, w/4) < 0.65m$, Nucleics Align runs a checkpointed banded 32-bit forward scan and canonical traceback inside $[q_t - n, m - q_t]$, yielding byte-identical Gotoh output (and replaying `_follow_hit()` on rebuilt full matrices if a second hit is later fetched). Otherwise, forward and reverse scans (working space $O(m + n)$ before checkpoints) locate the optimal sub-rectangle, switching to periodic checkpoints above $2^{28}$ cells. Opt-in `--fastlocal` uses Lemma 2's tighter $[q - n, m - q]$ band for the forward scan (and the exact forward optimum on reversed prefixes for the reverse scan), reconstructs the sub-rectangle with BiWFA or `--linear`, and verifies optimal local score, span coverage, non-gap endpoints, and strictly positive local prefixes before accepting (masking the actually returned path if a subsequent hit is requested).

### 2.8 Multi-threading and verification

By default, CLI tools use half of logical CPUs (`--threads <n>` overrides). Single alignments exceeding $4 \times 10^6$ cells and 2,048 columns per block on whole fills (with lane-width-aware thresholds for 8- and 16-bit banded strips) partition columns into pipelined wavefront blocks across a reusable per-aligner worker thread pool (`aln_pool_t`), while single-block fills take a zero-overhead path (stack-allocated column buffers up to 513 rows). Per-block progress counters (`aln_done_t`, `hb_boundary_t`) are 64-byte aligned, progress publishes every 16 rows, and waiters combine bounded 512-`pause` spins with condition-variable waits. Batch files (`--file`, `--files`) align independent pairs concurrently and emit output in input order.

Continuous integration builds on Linux (x86-64 and Arm64) and macOS under GCC and Clang, including ASan/UBSan (`SANITIZE=1`), scalar-only (`NO_SIMD=1`), and native x86 (`NATIVE=1`) builds. The test suite runs ~11.0 million randomised differential checks across 12 suites against the scalar Gotoh baseline (e.g., 10,958,838 assertions on seed `1797049959`), targeted regression tests (deep BiWFA recursion, budget overflow, seed admissibility, Myers bounds, 8-bit Hirschberg execution, literal-dash and `--fastlocal` multi-hit local alignment), public API tests, Python (19) and Perl (48) wrapper tests, and 98 CLI fixtures (119 runs).

---

## 3. Experimental Setup

All benchmarks ran on an 8-core / 16-thread Linux desktop (AMD Ryzen 7 5700G, 62 GiB RAM, Pop!_OS 24.04, GCC 13.3.0, default `make` `-O3`, `powersave` governor, SMT active, no manual core pinning) using Nucleics Align v2.1.0 (`935cb0d` library code; logs archived in `benchmarks/results/pop-os-935cb0d*.txt`).

- **Datasets:** Six public NCBI RefSeq/GenBank DNA genome pairs (16.6–580 kb, circular genomes aligned without origin rotation), five RefSeq BLOSUM62 protein orthologue pairs (390–3,066 amino-acid residues), deterministic simulated DNA pairs generated by `benchmarks/gen_pairs.py` (nominal per-base substitution probability $p \in \{0.1\%, 1\%, 5\%, 10\%\}$ with single-base insertion and deletion probabilities $p/5$ each, plus unrelated pairs; note that a given seed shares the same reference sequence $A$ across divergence rates), and three unequal-length long-indel pairs (20 kb vs 18.9–19.3 kb: 1% substitutions plus 12 deletions of 50–200 bp and 4 insertions of 50–150 bp).
- **Scoring:** Global DNA used `+1 / -2 / -4 / -1`; local DNA used `+2 / -2 / -2 / -1`; unit-cost edit distance used `0 / -1 / 0 / -1`; proteins used `BLOSUM62` (`-10 / -1`). Under default DNA scoring, case-insensitive equal symbols (including `N/N`) score as matches, whereas `N/A` scores as a mismatch.
- **Comparators:** Pinned builds of `ksw2` (`289609b`, SSE4.1 `ksw_extz2_sse`, as `ksw2` lacks AVX2; unbanded `w=-1` and an enclosing symmetric banded control `w = b + |m - n|`), `parasail` (`v2.6.2` / `600fb26`, AVX2 32-bit DNA `nw_trace_scan` / `sw_trace_striped` and 16-bit protein `nw_trace_scan` and `nw_trace_striped`), `WFA2-lib` (`v2.3.5` / `cf3eb92`, `-O3 -march=native`, exact high-memory and `BiWFA` with penalties `0, 6, 8, 3`), `edlib` (`v1.2.7` / `ec2310e`), and `SSW` (`a66636b`). Exact build commands, wrapper boundaries, and replication protocols are detailed in Appendix E.
- **Timing, memory, and validation:** CLI process benchmarks measured wall time via `time.perf_counter()` around GNU `time -v`, which also supplied CPU time (10 ms resolution) and peak RSS in binary MiB/GiB ($1\text{ MiB} = 1024^2$ B); C-library benchmarks (`benchmarks/ablation.c` and the in-process protein benchmark in `benchmarks/journal_v130_extra.sh`) timed alignment calls directly with `clock_gettime(CLOCK_MONOTONIC)`. Nucleics Align CLI emits full gapped strings whereas comparator CLI wrappers emit score and CIGAR length; in the in-process protein benchmark, `parasail` allocates and frees its result and CIGAR structures inside the timed loop, whereas Nucleics Align creates and frees fresh aligner and result objects for each repetition outside the timed call. All derived ratios were computed from the archived log values before table rounding. Every global and unit-cost comparator was programmatically asserted to return the identical optimal score on every completed pair, and `benchmarks/journal_bench.sh` independently re-scored returned alignments/CIGARs and verified input span coverage on all 5 proteins and 20 kb DNA (seed 1: 1%, 10%, unrelated).

---

## 4. Results

### 4.1 Real biological DNA genomes

Six public genome pairs were timed with 8 requested threads (`--wfa` runs on 1 thread; best of 3 runs for $\le 200$ kb, 1 run for *M. genitalium*; Table 2). On closely related viral and mitochondrial genomes, `--wfa` completes in 4.9–7.4 ms (2.7–3.9 MiB), reaching 15.7-fold lower wall time than `full` on 197 kb Mpox (7.4 vs 117.2 ms), while budgeted WFA `--scoreonly` finishes in 3.1–5.3 ms and certified exact banded `local --maxhits 1` completes 197 kb Mpox in 180.5 ms (18.1 MiB). On divergent pairs (79.5–85.2% identity) and 580 kb *M. genitalium*, `--linear` achieves the lowest full-alignment wall time while cutting peak RSS 55- to 115-fold (e.g., 1.47 s and 28.2 MiB vs 1.68 s and 3.16 GiB on *M. genitalium*).

**Table 2. Real biological DNA genome pairs (`pop-os`, AMD Ryzen 7 5700G, 8 requested threads; fastest-run wall ms / peak RSS MiB).** Bold marks the fastest global mode returning a full alignment. `†` = `--wfa` fell back to matrices; `—` = not run.

| Pair (NCBI Accessions) | Lengths | Identity | `full` (ms / MiB) | `--wfa` (ms / MiB) | `--linear` (ms / MiB) | `--scoreonly` (ms / MiB) | Best-hit local (ms / MiB) | Global score |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Human/Neanderthal mtDNA (`NC_012920.1`, `NC_011137.1`) | 16.6 / 16.6 kb | 98.72% | 19.8 / 7.4 | **5.5** / 2.8 | 24.0 / 3.3 | 3.1 / 2.8 | 26.0 / 4.0 | 15,928 |
| Human/Chimp mtDNA (`NC_012920.1`, `NC_001643.1`) | 16.6 / 16.6 kb | 85.19% | 49.8 / 268.4 | 74.3† / 268.2 | **35.7** / 3.8 | 16.4 / 3.9 | 94.6 / 17.9 | 10,632 |
| SARS-CoV-2 Wuhan/Omicron (`NC_045512.2`, `OL672836.1`) | 29.9 / 29.7 kb | 99.03% | 23.0 / 8.2 | **4.9** / 2.7 | 37.6 / 3.6 | 3.2 / 2.9 | 39.2 / 5.0 | 29,240 |
| SARS-CoV-2/SARS-CoV-1 (`NC_045512.2`, `NC_004718.3`) | 29.9 / 29.8 kb | 79.54% | 80.7 / 241.6 | 129.9† / 241.0 | **77.6** / 4.4 | 23.2 / 4.7 | 251.9 / 40.0 | 11,467 |
| Mpox Ref/2022 isolate (`NC_063383.1`, `ON563414.3`) | 197.2 / 197.2 kb | 99.92% | 117.2 / 21.9 | **7.4** / 3.9 | 246.3 / 10.3 | 5.3 / 5.0 | 180.5 / 18.1 | 196,823 |
| *M. genitalium* G37/M2288 (`NC_000908.2`, `CP003773.1`) | 580.1 / 579.6 kb | 99.09% | 1,680.6 / 3,233.9 | 2,576.7† / 3,234.5 | **1,469.3** / 28.2 | 344.4 / 26.7 | — | 564,775 |

### 4.2 Fresh-process nine-configuration ablation

To isolate each optimisation layer without cross-run allocator reuse, `benchmarks/ablation.c` timed nine C-library configurations in fresh processes across five 20 kb seeds (Table 3, Figure 2a). Compact 1-byte traceback plus 32-bit striped SIMD cuts peak RSS 11.9-fold (4,580 to 386 MiB) and reduces median runtime 6.4–6.8-fold. Difference-encoded 8-bit lanes provide a further 3.4–3.5-fold reduction (129–131 ms). At 1% substitution, peeled-edge certified banding adds a 6.1-fold reduction (21.6 ms, 7.9 MiB) and `--wfa` reaches 8.6 ms (2.9 MiB). At 10% substitution, peeled-edge 8-bit banding with seed narrowing remains faster than unbanded 8-bit DP even on 1 thread (88.4 vs 129.3 ms) while cutting peak RSS 4.1-fold (94.4 vs 385.4 MiB); 8 threads reach 50.2 ms, and `--linear` reaches 75.0 ms (1T) and 44.2 ms (8T) in 3.4–3.8 MiB.

**Table 3. Fresh-process nine-configuration ablation on 20 kb DNA (C11 library API, 5 seeds; median [min–max] wall ms / median peak RSS MiB).** `†` = `--wfa` fell back to matrices after exhausting its budget.

| Configuration | 20 kb, 1% sub. (ms / MiB) | 20 kb, 10% sub. (ms / MiB) |
|---|---:|---:|
| 1. Scalar 3-matrix baseline (1T) | 2,901.3 [2,893.8–2,906.2] / 4,580.2 | 2,990.1 [2,982.4–3,009.6] / 4,580.2 |
| 2. + Compact 1-byte & striped 32-bit SIMD (1T) | 453.9 [452.6–460.1] / 385.7 | 439.1 [437.2–448.3] / 385.7 |
| 3. + Difference-encoded 8-bit lanes (1T) | 130.9 [127.7–139.2] / 385.4 | 129.3 [126.9–132.0] / 385.4 |
| 4. + Certified banding, 12-mer probe only (1T) | 21.6 [20.0–22.8] / 7.9 | 88.9 [85.6–92.7] / 93.9 |
| 5. + Certified banding, WFA probe enabled (1T) | 23.3 [22.2–23.9] / 8.2 | 88.4 [86.7–92.7] / 94.4 |
| 6. + Multi-threading (8T) | 22.8 [22.3–23.8] / 8.3 | 50.2 [49.1–56.6] / 94.3 |
| 7. Linear space `--linear` (1T) | 36.2 [35.2–37.6] / 3.1 | 75.0 [73.4–76.5] / 3.4 |
| 8. Linear space `--linear` (8T) | 28.8 [28.3–30.1] / 3.6 | 44.2 [42.4–45.1] / 3.8 |
| 9. Bidirectional wavefront `--wfa` (1T) | 8.6 [7.5–9.6] / 2.9 | 120.5† [118.1–128.8] / 94.1 |

![Figure 2. (a) Nine-configuration ablation on 20 kb DNA (C library, fresh processes, 5 seeds): median wall time with min–max range and median peak RSS; the dashed line separates cumulative matrix optimisations (1–6) from alternative exact modes (7–9); † `--wfa` fell back to matrices. (b) Median wall time against peak RSS for selected exact global aligners on 50 kb DNA (Table 5; `parasail` at ~6 s / 9.3 GiB and externally banded `ksw2` omitted for axis legibility). Colour marks program, shape substitution rate, and hollow marks 8 threads.](figures/fig2_ablation_compare.svg)

### 4.3 Scaling from 5 kb to 1 Mb

Simulated DNA pairs from 5 kb to 1 Mb (`seed=11`; best of 3 for 5–50 kb, 1 run for 100 kb–1 Mb) show the crossover between wavefront, certified banded, and linear-space modes (Table 4, Figure 3a). At 0.1% substitution, `--wfa` aligns 1 Mb in 174.2 ms (11 MiB)—10.0-fold faster than `full` (1,742 ms, 234 MiB)—while `WFA2 BiWFA` reaches 79.0 ms (16 MiB), and budgeted WFA `--scoreonly` closely tracks `WFA2 BiWFA` at 100 kb (5.6 vs 5.4 ms) and 300 kb (13.5 vs 13.1 ms). At 1 Mb and 1% substitution, both 8-thread `full` (3.06 s, 296 MiB in strip-kept mode) and 8-thread `--linear` (3.96 s, 50 MiB) outperform single-threaded `WFA2 BiWFA` (4.29 s, 44 MiB), while `--linear` aligns 1 Mb at 5% substitution in 48.1 s using 96 MiB (full matrix and `--wfa` were skipped at 1 Mb 5% because their unbanded or fallback footprints exceed desktop practicality).

**Table 4. Scaling on simulated DNA from 5 kb to 1 Mb (`pop-os`, seed 11; wall ms / peak RSS MiB).** Nucleics Align ran with 8 requested threads (`--wfa` uses 1T); `WFA2 BiWFA` uses 1T. Bold marks the fastest Nucleics Align mode returning a full alignment. `†` = `--wfa` fell back; `—` = not run.

| Length | Sub. rate | `full` (ms / MiB) | `--wfa` (ms / MiB) | `--linear` (ms / MiB) | `--scoreonly` (ms / MiB) | Best-hit local (8T) | `WFA2 BiWFA` (1T) |
|---|---|---:|---:|---:|---:|---:|---:|
| 5 kb | 1% | 5.1 / 3 | **3.0** / 2 | 7.3 / 3 | 2.3 / 2 | 5.4 / 3 | — |
| 5 kb | 10% | 12.0 / 9 | 20.7† / 9 | **9.9** / 3 | 5.4 / 3 | 22.6 / 31 | — |
| 5 kb | Unrelated | 15.9 / 25 | 23.1† / 25 | **11.7** / 3 | 5.5 / 3 | 32.7 / 31 | — |
| 20 kb | 1% | 25.7 / 8 | **10.0** / 3 | 30.7 / 4 | 5.2 / 3 | 33.5 / 4 | — |
| 20 kb | 10% | 52.8 / 96 | 86.5† / 96 | **44.1** / 4 | 14.6 / 4 | 128.0 / 23 | — |
| 20 kb | Unrelated | 73.7 / 387 | 106.5† / 387 | **56.5** / 4 | 21.3 / 4 | 180.7 / 23 | — |
| 50 kb | 1% | 65.8 / 23 | **42.7** / 3 | 86.9 / 5 | 29.0 / 5 | 86.5 / 8 | — |
| 50 kb | 10% | 202.6 / 559 | 273.6† / 559 | **142.8** / 6 | 45.5 / 6 | 694.5 / 83 | — |
| 50 kb | Unrelated | 397.5 / 2,403 | 464.7† / 2,403 | **204.2** / 6 | 85.8 / 7 | 917.9 / 82 | — |
| 100 kb | 0.1% | 60.0 / 14 | **7.8** / 3 | 148.3 / 6 | 5.6 / 4 | — | 5.4 / 5 |
| 100 kb | 1% | 161.5 / 82 | **138.4** / 4 | 206.8 / 7 | 69.4 / 7 | — | 58.4 / 8 |
| 100 kb | 5% | 415.3 / 1,141 | 569.6† / 1,141 | **286.9** / 8 | 89.5 / 8 | — | — |
| 300 kb | 0.1% | 222.3 / 35 | **24.7** / 5 | 472.2 / 13 | 13.5 / 7 | — | 13.1 / 7 |
| 300 kb | 1% | **648.2** / 728 | 1,038.5† / 728 | 744.6 / 16 | 192.6 / 15 | — | 411.8 / 17 |
| 300 kb | 5% | 1,951.4 / 116 *(strips)* | 2,353.4† / 118 | **1,490.3** / 20 | 536.9 / 20 | — | — |
| 1 Mb | 0.1% | 1,742.3 / 234 | **174.2** / 11 | 2,169.6 / 46 | 534.2 / 44 | — | 79.0 / 16 |
| 1 Mb | 1% | **3,062.0** / 296 *(strips)* | 3,814.6† / 297 | 3,964.7 / 50 | 1,230.0 / 47 | — | 4,286.5 / 44 |
| 1 Mb | 5% | — | — | **48,091.8** / 96 | 33,522.8 / 91 | — | — |

![Figure 3. (a) Wall time against sequence length from 5 kb to 1 Mb (Table 4): Nucleics Align `full` and `--linear` on 8 requested threads, `--wfa` and `WFA2 BiWFA` on 1T; † above 100 kb at 1%, `--wfa` exceeds its default budget and falls back. (b) Median CLI wall time on five BLOSUM62 protein orthologue pairs for `parasail striped` (1T), `parasail scan` (1T), and Nucleics Align (Table 6).](figures/fig3_scaling_proteins.svg)

### 4.4 Five-seed comparator benchmark

Across five independent seeds at 20 kb and 50 kb (Table 5, Figure 2b), clear regime boundaries emerge:

- **Global affine alignment:** At 1% substitution, `WFA2 BiWFA` achieves the lowest median wall time (6.7 and 19.6 ms), 1.7–2.1-fold faster than single-threaded Nucleics `--wfa` (11.0 and 41.8 ms, which itself is 1.8–1.9-fold faster than `WFA2` high-memory mode in 10–38-fold lower peak RSS). Giving `ksw2` the enclosing symmetric half-width $w = b + |m - n|$ externally yields 16.4 ms (16.6 MiB) at 20 kb 1% and 84.6 ms (89.7 MiB) at 50 kb 1%; at 50 kb 1%, single-threaded Nucleics default (67.4 ms, 22.7 MiB—including band discovery, certification, and gapped output) requires less wall time and 4.0-fold less peak RSS. Across all six 20–50 kb workloads, single-threaded Nucleics `--linear` is 3.9–21.7-fold faster than unbanded `ksw2` (134–642-fold lower peak RSS) and 8.5–52.1-fold faster than 32-bit `parasail` AVX2 `scan` (392–2,219-fold lower peak RSS). On the four divergent and unrelated workloads (10% and unrelated at 20–50 kb), single-threaded `--linear` leads every single-threaded comparator: 3.9–6.7-fold faster than unbanded `ksw2` (134–587-fold lower peak RSS), 8.5–16.0-fold faster than 32-bit `parasail` AVX2 `scan` (392–2,029-fold lower peak RSS), 2.1–2.4-fold faster than `WFA2 BiWFA` at 10%, and 14.8–19.1-fold faster on unrelated pairs (54.6-fold faster on 8 threads at 50 kb unrelated).
- **Unit-cost edit distance:** Both tools agreed on all 30 pairs. `--scoreonly` requires less median wall time than `edlib` at 20 kb 1% (3.08 vs 3.49 ms) and 50 kb 1% (6.19 vs 6.47 ms), has comparable median wall time at 20 kb 10% (6.72 vs 6.68 ms) and is 3.4% slower at 50 kb 10% (20.46 vs 19.78 ms), whereas `edlib` leads on unrelated pairs (18.7 vs 26.5 ms at 20 kb; 74.8 vs 138.4 ms at 50 kb).
- **Best-hit local alignment (20 kb):** Nucleics default, `--fastlocal`, and 32-bit `parasail` agreed on all 15 pairs, and agreed with `SSW` on all 10% and unrelated pairs (`ssw_flag = 0`). Certified exact banding brings 20 kb 1% down to 44.5 ms / 4.2 MiB on 1T (34.7-fold faster than 32-bit `parasail`) and 31.6 ms on 8T, while `--fastlocal` 8T reaches 21.3 ms / 2.8 MiB (72-fold faster than `parasail`). On 10% substitution, 16-bit `SSW` leads on 1T (132.3 vs 346.1 ms) and matches 8T Nucleics default (133.0 ms); on unrelated pairs, `--fastlocal` beats `SSW` on both 1T (458.3 vs 542.7 ms, 4.2 vs 95.6 MiB) and 8T (153.8 ms). On 1% pairs, true optimal scores (38,776–38,940) exceed `SSW`'s 16-bit limit (`INT16_MAX = 32,767`), saturating all five seeds.

**Table 5. Five-seed comparator benchmark (`pop-os`, AMD Ryzen 7 5700G; median wall ms [min–max] and median CPU ms in parentheses).** Bold marks the lowest archived median wall time per column among comparable exact runs within each block. `†` = `--wfa` fell back; `§` = 1 seed; `*` = `SSW` saturated at `32,767` on all 5 seeds (`ssw_flag = [1, 1, 0, 1, 0]`).

| Benchmark & tool | 1% sub. (ms) | 10% sub. (ms) | Unrelated (ms) | Median peak RSS (1% / 10% / unrel.) |
|---|---|---|---|---|
| **Global affine, 20 kb (`+1/-2/-4/-1`)** | | | | |
| Nucleics Align default (1T) | 25.8 [23.8–27.4] (20) | 95.7 [90.7–100.2] (80) | 122.4 [118.9–127.6] (110) | 8.2 / 94.3 / 386.0 MiB |
| Nucleics Align `--linear` (1T) | 38.2 [37.5–39.3] (30) | 78.9 [76.3–82.0] (70) | 117.4 [117.0–119.0] (110) | 3.1 / 3.3 / 3.9 MiB |
| Nucleics Align `--wfa` (1T) | 11.0 [10.0–11.6] (<10) | 126.4† [123.4–131.5] (110) | 151.6† [149.1–157.7] (140) | 2.8 / 94.2 / 385.9 MiB |
| Nucleics Align default (8T) | 24.3 [24.2–24.5] (20) | 54.9 [52.7–57.0] (130) | 75.0 [74.4–75.7] (360) | 8.3 / 94.2 / 386.8 MiB |
| Nucleics Align `--linear` (8T) | 32.3 [31.8–32.8] (30) | **46.0** [45.1–47.2] (70) | **57.8** [55.8–59.8] (150) | 3.3 / 3.8 / 4.0 MiB |
| `ksw2` (unbanded SSE4.1, 1T) | 462.4 [444.4–470.2] (460) | 455.8 [447.5–461.8] (450) | 462.7 [461.1–473.3] (450) | 523.2 / 523.2 / 523.1 MiB |
| `ksw2` (enclosing band $w = b + \|D\|$, 1T) | 16.4 [15.6–16.7] (<10) | — | — | 16.6 / — / — MiB |
| `parasail` (scan32 AVX2, 1T) | 967.2 [955.4–982.4] (950) | 970.8 [962.9–989.2] (960) | 1,000.8 [994.1–1,040] (990) | 1,527 / 1,528 / 1,528 MiB |
| `WFA2` (high-memory, 1T) | 20.5 [17.9–23.8] (10) | 950.3 [923.3–1,046] (940) | 10,359§ (10,310) | 29.2 / 1,491 / 17,028 MiB |
| `WFA2 BiWFA` (1T) | **6.7** [6.5–7.1] (<10) | 161.9 [159.9–174.3] (150) | 1,733.7 [1,694–1,761] (1,720) | 4.1 / 9.6 / 24.0 MiB |
| **Global affine, 50 kb (`+1/-2/-4/-1`)** | | | | |
| Nucleics Align default (1T) | 67.4 [65.1–67.9] (50) | 498.3 [480.7–508.9] (490) | 665.9 [651.5–705.2] (650) | 22.7 / 558.8 / 2,392 MiB |
| Nucleics Align `--linear` (1T) | 116.8 [114.4–119.2] (110) | 378.3 [367.4–389.3] (370) | 581.8 [573.9–624.1] (570) | 4.3 / 4.7 / 6.3 MiB |
| Nucleics Align `--wfa` (1T) | 41.8 [38.2–46.9] (30) | 610.3† [597.4–807.0] (600) | 718.1† [695.0–741.6] (710) | 3.2 / 558.6 / 2,392 MiB |
| Nucleics Align default (8T) | 66.5 [65.3–68.4] (60) | 199.7 [192.8–207.5] (810) | 396.5 [392.1–398.4] (2,080) | 22.7 / 558.7 / 2,403 MiB |
| Nucleics Align `--linear` (8T) | 86.5 [85.2–89.7] (110) | **143.1** [142.3–145.7] (410) | **203.3** [195.1–209.6] (810) | 4.8 / 5.6 / 6.8 MiB |
| `ksw2` (unbanded SSE4.1, 1T) | 2,540.0 [2,510–2,580] (2,520) | 2,537.5 [2,525–2,581] (2,520) | 2,502.7 [2,486–2,521] (2,490) | 2,762 / 2,759 / 2,762 MiB |
| `ksw2` (enclosing band $w = b + \|D\|$, 1T) | 84.6 [79.3–87.0] (70) | — | — | 89.7 / — / — MiB |
| `parasail` (scan32 AVX2, 1T) | 6,086.1 [5,951–6,202] (6,060) | 6,066.8 [6,049–6,148] (6,050) | 6,210.4 [6,144–6,262] (6,170) | 9,541 / 9,534 / 9,540 MiB |
| `WFA2` (high-memory, 1T) | 75.5 [70.6–82.2] (60) | 5,573.6 [5,420–5,738] (5,540) | — | 120.9 / 9,225 / — MiB |
| `WFA2 BiWFA` (1T) | **19.6** [18.4–20.6] (10) | 894.0 [884.1–925.9] (880) | 11,096.9 [10,643–11,851] (11,070) | 5.4 / 18.5 / 44.2 MiB |
| **Unit-cost edit distance, 20 kb / 50 kb (`0/-1/0/-1`, 1T)** | | | | |
| Nucleics Align `--scoreonly` (20 kb) | **3.1** [3.0–3.4] | 6.7 [6.7–7.2] | 26.5 [26.2–28.1] | 2.2 / 2.3 / 2.2 MiB |
| `edlib` (`v1.2.7`, 20 kb) | 3.5 [3.4–3.7] | **6.7** [6.4–7.0] | **18.7** [18.4–19.8] | 3.9 / 3.9 / 4.0 MiB |
| Nucleics Align `--scoreonly` (50 kb) | **6.2** [6.1–6.4] | 20.5 [19.8–22.2] | 138.4 [137.6–144.0] | 2.5 / 2.5 / 2.5 MiB |
| `edlib` (`v1.2.7`, 50 kb) | 6.5 [6.1–6.6] | **19.8** [19.2–20.2] | **74.8** [74.3–76.6] | 4.1 / 4.0 / 4.0 MiB |
| **Best-hit local, 20 kb (`--maxhits 1 --minscore 1`, `+2/-2/-2/-1`)** | | | | |
| Nucleics Align default (1T) | 44.5 [41.6–50.4] (40) | 346.1 [339.2–351.4] (330) | 615.7 [608.0–621.4] (600) | 4.2 / 21.7 / 21.4 MiB |
| Nucleics Align `--fastlocal` (1T) | 46.1 [43.7–49.6] (40) | 465.1 [456.8–480.4] (460) | 458.3 [445.8–465.4] (450) | 2.8 / 3.6 / 4.2 MiB |
| Nucleics Align default (8T) | 31.6 [24.9–36.8] (50) | 133.0 [130.6–138.4] (530) | 188.8 [180.2–193.9] (920) | 4.4 / 22.9 / 22.5 MiB |
| Nucleics Align `--fastlocal` (8T) | **21.3** [20.8–22.5] (50) | 157.7 [146.8–161.0] (580) | **153.8** [143.9–160.6] (620) | 2.8 / 4.7 / 5.4 MiB |
| `parasail` (sw32 AVX2, 1T) | 1,541.6 [1,527–1,550] (1,530) | 1,223.5 [1,181–1,254] (1,210) | 1,153.5 [1,120–1,187] (1,140) | 1,527 / 1,528 / 1,528 MiB |
| `SSW` (16-bit, 1T) | 2,294.8* [200.7–2,305.2] (2,280) | **132.3** [117.5–144.2] (120) | 542.7 [284.5–842.6] (530) | 884.1 / 7.8 / 95.6 MiB |

### 4.5 Real protein orthologues (BLOSUM62), thread scaling, and long indels

On five BLOSUM62 protein orthologue pairs (Table 6, Figure 3b), single-threaded Nucleics `full` requires less end-to-end CLI wall time than both `parasail striped` (2.4–3.4-fold) and `parasail scan` (1.03–1.30-fold) on all four larger proteins, while `--linear` reduces peak CLI RSS 3.4–7.8-fold on those four pairs (TP53: 2.2 vs 1.8 MiB) and reaches 6.9 ms (MTOR) and 8.8 ms (ATM) on 8T. In warm in-process library calls (15 repetitions; Appendix E), `parasail scan` leads the faster single-threaded Nucleics mode by 2.3–3.7-fold (2.7–3.7-fold over `--linear 1T`), whereas Nucleics `full 1T` is 1.5–3.3-fold faster and `--linear 1T` is 1.7–2.8-fold faster than `parasail striped`.

**Table 6. Real protein orthologues under BLOSUM62 (`-10/-1`, `pop-os`; median CLI wall ms / peak RSS MiB of 3 runs; `--scoreonly` and local used 8T).** Bold marks the lowest archived median CLI wall time among global modes returning a full alignment.

| Protein pair (NCBI Accessions) | Len. (aa) | Id. | `parasail` scan (1T) | `parasail` striped (1T) | `full` (1T) | `full` (8T) | `--linear` (1T) | `--linear` (8T) | `--scoreonly` | Best-hit local | Score |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Human/Mouse TP53 (`NP_000537.3`, `NP_035770.2`) | 393/390 | 76.77% | 2.0 / 1.8 | 2.1 / 1.8 | 2.4 / 2.4 | 2.4 / 2.6 | **2.0** / 2.2 | 2.1 / 2.2 | 2.0 / 2.3 | 2.3 / 2.8 | 1,540 |
| Human POLR2A/Yeast Rpo21 (`NP_000928.1`, `NP_010141.1`) | 1,970/1,733 | 49.09% | 6.1 / 8.3 | 13.9 / 8.1 | 5.9 / 6.4 | **5.9** / 6.5 | 6.4 / 2.4 | 6.5 / 2.3 | 4.3 / 2.4 | 7.3 / 7.1 | 4,630 |
| Human/Mouse BRCA1 (`NP_009225.1`, `NP_033894.3`) | 1,863/1,812 | 55.76% | 5.9 / 8.2 | 13.0 / 8.1 | **5.3** / 6.5 | 6.1 / 6.5 | 5.9 / 2.4 | 6.2 / 2.3 | 3.9 / 2.4 | 7.4 / 7.1 | 4,827 |
| Human/Mouse MTOR (`NP_004949.1`, `NP_064393.2`) | 2,549/2,549 | 98.94% | 9.9 / 14.1 | 25.1 / 14.0 | 8.5 / 10.6 | 8.9 / 10.6 | 8.6 / 2.3 | **6.9** / 2.5 | 4.2 / 2.4 | 11.7 / 11.5 | 13,042 |
| Human/Mouse ATM (`NP_000042.3`, `NP_031525.2`) | 3,056/3,066 | 83.84% | 13.2 / 19.6 | 34.0 / 19.5 | 10.1 / 12.6 | 10.6 / 12.7 | 11.6 / 2.5 | **8.8** / 2.5 | 4.9 / 2.4 | 16.0 / 14.5 | 13,333 |

Across six thread-scaling series (1, 2, 4, 8, 16 threads including SMT; full curves in Appendix E), 8-thread speedups span 1.79–3.09-fold (22.4–38.7% efficiency), e.g., 50 kb 10% `full` scales from 498.1 ms (1T) to 179.4 ms (8T, 2.78-fold) and 166.4 ms (16T, 2.99-fold), and `--linear` scales from 370.3 ms (1T) to 134.1 ms (8T, 2.76-fold). On three unequal-length long-indel pairs (20 kb vs 18.9–19.3 kb), every tool agreed on all three scores (`16,763`, `15,923`, `16,075`): `WFA2 BiWFA` led at 34.3 ms (6.8 MiB), Nucleics `--linear` took 37.7 ms (8T, 3.5 MiB) and 52.6 ms (1T, 3.1 MiB), `full 1T` completed within a certified band in 63.9 ms (32.3 MiB), `--wfa 1T` exhausted its budget and completed via matrices in 93.6 ms (32.2 MiB), unbanded `ksw2` took 433.7 ms (495.8 MiB), and 32-bit `parasail` `scan` took 952.5 ms (1,450.6 MiB).

---

## 5. Discussion

The principal contribution of Nucleics Align is showing that exact, byte-identical deterministic affine-gap traceback can be preserved across aggressive modern optimisations—certified global and local banding, affine gap-chaining seed pruning, peeled-edge 8/16-bit difference encoding, and checkpointed strip storage—while giving callers explicit linear-space and bidirectional wavefront alternatives when tie-breaking may relax.

The benchmark crossovers reflect algorithmic structure rather than incidental tuning. On closely related DNA ($\le 1\%$ divergence), wavefront algorithms evaluate $O(s^2)$ cells per split, so `WFA2 BiWFA` and Nucleics `--wfa` dominate in both time and memory; as divergence or sequence length increases (e.g., 10% substitution, unrelated DNA, or 1 Mb at 1%), wavefront penalty $s$ grows linearly with length, causing quadratic wavefront work whereas peeled-edge 8-bit difference-encoded DP (in $O(wh + w\lceil n/h\rceil)$ checkpointed band memory) and Hirschberg (in $O(m + n)$ linear memory) maintain high SIMD throughput without quadratic wavefront blow-up. On short proteins in-process, `parasail`'s dedicated 16-bit AVX2 `scan` kernel avoids Nucleics Align's difference-encoding overhead and dynamic dispatch, whereas Nucleics Align's compact traceback and linear-space passes avoid multi-megabyte page faults in CLI use and scale seamlessly to megabase sequences. Similarly, why 8-thread scaling reaches 1.79–3.09-fold on 8 physical cores is directly tied to single-thread efficiency: as peeled-edge 8-bit banding shrinks the per-strip DP work, fixed pipelined wavefront synchronisation accounts for a larger share of wall time, yet total CPU time remains low (on 50 kb unrelated pairs, 8-thread `full` CPU time of 2.08 s is 16.5% lower than 1-thread `ksw2` at 2.49 s, and 8-thread `--linear` uses 0.41–0.81 s CPU).

### Limitations and future work

1. **Divergent local alignment and worst-case scaling:** For closely related local pairs, Lemmas 2–3 restrict computation to a small fraction of the DP matrix (e.g., 180.5 ms on 197 kb Mpox and 31.6 ms on 20 kb 1%). However, at fixed divergence $\epsilon$, certified local band area still grows as $\Theta(\epsilon N^2)$, and on divergent or unrelated local pairs where WFA cannot certify a narrow band, full-width $O(mn)$ scans remain necessary; on 1 thread at 10% divergence, 16-bit `SSW` remains faster where scores do not saturate.
2. **Wavefront scope and budget:** `--wfa` applies only to uniform match/mismatch affine scoring and remains opt-in because divergent, unrelated, or long 1% pairs ($\ge 300$ kb under the default budget) exhaust its work cap and fall back to matrices.
3. **Memory versus deterministic tie-breaking:** Full compact alignment on 580 kb *M. genitalium* requires 3.16 GiB peak RSS, and automatic strip-kept activation depends on host physical RAM (25% threshold). `--linear`, `--wfa`, and `--fastlocal` avoid large matrix allocations while guaranteeing the optimal score, but may choose a different tied optimal path.
4. **Scoring model, comparator scope, and host coverage:** Nucleics Align implements Gotoh's single-piece affine gap model rather than dual-piece convex affine gaps (`minimap2`/`ksw2` [@li2018minimap2]), which remain planned future work. Main benchmarks were measured on one x86-64 Zen 3 host under the `powersave` governor; complementary approaches such as `Singletrack` [@lopezvillellas2026singletrack], GPU-accelerated `WFA-GPU` [@aguadopuig2023wfagpu], C++ `SeqAn` [@rahn2018seqan], and Rust `A*PA2` [@grootkoerkamp2024apa2] were outside the C comparator harness.

---

## Availability, acknowledgements, and declarations

- **Code and data availability:** Nucleics Align v2.1.0 is released under the BSD 3-Clause licence at https://github.com/DanielTillett/nucleics-align (citation metadata in `CITATION.cff`; a Zenodo archive DOI will be minted on submission). All biological sequences are publicly available from NCBI RefSeq/GenBank under the listed accessions; benchmark scripts and raw logs are archived in `benchmarks/` and `benchmarks/results/pop-os-935cb0d*.txt`.
- **Acknowledgements:** Nucleics Align extends Isaac Turner's `seq-align` (Unlicense). Substitution matrices in `scoring/` originate from the NCBI BLAST archive.
- **Funding:** This work was funded by Nucleics Pty Ltd.
- **Competing interests:** Daniel Tillett is the founder and director of Nucleics Pty Ltd. Nucleics Align is released under the open-source BSD 3-Clause licence with no commercial restrictions.
- **Declaration of AI-assisted technologies:** Large language models (Claude, Codex, and Gemini) assisted with software optimisation, code auditing, testing, and manuscript drafting. All algorithms, proofs, benchmark measurements, and scientific claims were verified by the author, who takes full responsibility for this work.

---

## Appendix: Supplementary Methods and Correctness Proofs

### Appendix A. Global Band Certificate and Strip-Pruning Invariant

**Proof of Lemma 1.** Any global alignment of $(A, B)$ visiting a cell $(x, y)$ on diagonal $d = x - y$ requires at least $|d|$ gap characters in the prefix to $(x, y)$ and at least $|D - d|$ in the suffix to $(m, n)$, totalling at least $I \ge |d| + |D - d|$ gap characters. If $(x, y) \notin B(b)$, then either $d < \min(0, D) - b$ or $d > \max(0, D) + b$, so $I \ge |D| + 2(b + 1)$ and the number of aligned residue pairs is $(m + n - I)/2 \le \min(m, n) - (b + 1)$. Because $g_o \le 0$, $g_e \le 0$, and $s_{\max} \ge 0$, dropping $g_o$ yields
$$S_{\text{out}}(b) \le s_{\max}\big(\min(m, n) - (b + 1)\big) + g_e\big(|D| + 2(b + 1)\big) = C - (b + 1)\Delta.$$
Since $b \ge \lfloor (C - L)/\Delta \rfloor$ implies $b + 1 > (C - L)/\Delta$ and $\Delta > 0$, it follows that $S_{\text{out}}(b) < L$. Setting excluded out-of-band cells to the DP floor never overestimates any in-band score, and because no optimal or tied-optimal path exits $B(b)$, every optimal cell and every tied predecessor along it retains its exact full-matrix score, preserving deterministic Gotoh traceback byte for byte. $\square$

**Strip-pruning induction.** Suppose by induction that at the top boundary of strip $t$, every cell lying on any global path of score $\ge L$ has its exact unrestricted score. For each cell $(x, y)$ on the bottom row of strip $t$ with best state score $v$ and remaining lengths $(r_i, r_j)$, any completion deviating by $k + 1$ diagonals beyond $[\min(d, D), \max(d, D)]$ loses at least $(k + 1)(s_{\max} - 2g_e)$ relative to $U(x, y)$. Thus a path of score $\ge L$ through $(x, y)$ can reach only diagonals within $[\min(d, D) - k, \max(d, D) + k]$ for $k = \lfloor (U(x, y) - L)/(s_{\max} - 2g_e) \rfloor$. Taking the enclosing interval over all surviving cells, clipped to $B(b)$, contains every cell visited in strip $t + 1$ by any global path scoring $\ge L$, maintaining the inductive invariant.

### Appendix B. Admissibility of the Affine Gap-Chaining Seed Heuristic

Partition $A$ into non-overlapping $k$-mers starting at multiples of $k$. Converting affine scores to non-negative penalties gives $O = -2g_o \ge 0$, $\gamma = s_{\max} - 2g_e > 0$, and $X = 2(s_{\max} - s_{\text{mis},\max}) \ge 0$. Any alignment crossing a $k$-mer without an exact match incurs at least one mismatch ($X$) or a gap run of length $r \ge 1$ costing $O + r\gamma$ that disrupts at most $1 + \lceil (r - 1)/k \rceil$ consecutive $k$-mers. Dividing $O + r\gamma$ by $1 + \lceil (r - 1)/k \rceil$ over all $r \ge 1$ is bounded below by the minimum at $r \in \{1, 2, \infty\}$, giving the per-disrupted-seed lower bound
$$c = \min\left(X,\; O + \gamma,\; \left\lfloor \frac{O + 2\gamma}{2} \right\rfloor,\; k\gamma\right).$$
Between two matched seeds on diagonals $d_1, d_2$ separated by $u$ intervening unmatched seeds, a valid completion must pay at least the diagonal gap cost $\gamma|d_2 - d_1|$ (plus $O$ when $d_2 \ne d_1$) and at least $u \cdot c$ for the disrupted seeds; taking the maximum avoids double-counting gap letters against disrupted seeds. Refunding one gap-open penalty $O$ accounts for any gap already open upon entering the strip. Excluding high-copy seeds (`cnt > SEEDS_MAX_COPIES`) only relaxes constraints (never increasing the penalty lower bound). When evaluating a boundary cell $(x, y)$ whose first seed at or after $x$ is $s_0$, the implementation searches matched copies with $j \ge y$ within a 64-seed lookahead window $s \in [s_0, \min(S, s_0 + 64))$ and accounts for all seeds beyond the window via the precomputed suffix minimum `Gs[s0 + 64] - c * s0` $= \min_{s \ge s_0 + 64,\, m \in \text{matches}(s)} (c(s - s_0) + G[m])$; because this suffix minimum drops both the non-negative diagonal gap cost and the $j \ge y$ filter, it is a strict lower bound on every chain whose first matched seed lies beyond the window. Along a strip row, `seeds_h_from()` is evaluated every `SEEDS_SAMPLE` columns; stepping one column in $A$ shifts the diagonal by $1$ (changing diagonal gap cost by at most $O + \gamma$) and crosses at most one non-overlapping seed (changing skipped-seed penalty by at most $c$), so the exact chain bound $h(x, y)$ is $L_{\text{lip}}$-Lipschitz in $x$ with $L_{\text{lip}} = \max(O + \gamma, c)$. Consequently, for every column $x \in [x_i, x_{i+1}]$ between adjacent samples, the distance-discounted bound $\max\big(h(x_i, y) - L_{\text{lip}}(x - x_i),\; h(x_{i+1}, y) - L_{\text{lip}}(x_{i+1} - x)\big)$ is a valid lower bound on $h(x, y)$. Finally, intersecting the converted score upper bound with the length-only bound $U(x, y)$ preserves admissibility for every optimal and tied-optimal path.

### Appendix C. Proofs of the Certified Local Alignment Bands (Lemmas 2 and 3)

**Proof of Lemma 2.** Any local alignment visiting cell $(x, y)$ on diagonal $d = x - y$ can pair at most $\min(x, y)$ residues in its prefix and $\min(m - x, n - y)$ in its suffix. Observing $\min(x, y) + \min(m - x, n - y) \le \min(m - d, n + d)$ for all $(x, y)$ on diagonal $d$, any local alignment with at least $q$ aligned residue pairs satisfies $q \le n + d$ and $q \le m - d$, i.e., $q - n \le d \le m - q$. Since $g_o, g_e \le 0$ and $s_{\max} > 0$, every local alignment scoring at least $L > 0$ contains at least $q = \lceil L / s_{\max} \rceil$ residue pairs and therefore lies inside $[q - n, m - q]$. A valid global WFA score $L > 0$ is always a lower bound on the optimal local score. $\square$

**Proof of Lemma 3.** By monotonicity of the Smith--Waterman recurrence (every state takes a maximum over $0$ and predecessor scores plus constants), restricting the recurrence to any closed diagonal band $B$ and clamping out-of-band predecessors to the local restart floor $0$ satisfies $Z_B(c) \le Z_{\text{full}}(c)$ for every cell $c \in B$ and every state $Z \in \{M, G_A, G_B\}$. Because $P \ge 0$ gives $R = L - s_{\max} - 2P \le L - s_{\max}$, we have $q_t = \lceil R / s_{\max} \rceil \le q - 1$, so the widened band $B_t = [q_t - n, m - q_t]$ strictly contains $[q - n, m - q]$ (adding at least one margin diagonal on each side for immediate spatial neighbours and gap-open margins of cost $P = -(g_o + g_e)$). By Lemma 2, every optimal and tied-optimal local path of score $S^* \ge L$ lies wholly inside $[q - n, m - q] \subseteq B_t$, so by induction along each such path, every state $(c, Z)$ on it achieves $Z_{B_t}(c) = Z_{\text{full}}(c)$. Combining $Z_{B_t} \le Z_{\text{full}}$ everywhere with equality on every optimal and tied-optimal path ensures that: (i) the maximum score in $B_t$ equals $S^*$ and the exact set of optimal end cells is preserved, fixing the canonical minimum-$(x, y)$ end cell; and (ii) at every visited traceback state $(c, Z)$, every tied-optimal predecessor state $(u, W)$ retains its exact full-matrix score while no non-optimal predecessor can exceed its full-matrix score to create a spurious tie. Thus the deterministic `GAP_A > GAP_B > MATCH` rule selects the identical predecessor at every step, producing byte-identical canonical local traceback (cells not lying on an optimal path need not retain unrestricted scores). When $R \le 0$ or $q_t \notin [1, \min(m, n)]$, the implementation falls back to unbanded local scans. $\square$

### Appendix D. Peeled-Edge Difference-Encoded SIMD Range Safety

Inside a banded strip, peeling row $y_0$ and column $c_0 + 1$ in exact 32-bit scalar eliminates out-of-band floor values from the interior boundary. Define $S = s_{\max} \ge 0$, $T = -s_{\min} \ge 0$, $P = -(g_o + g_e) \ge 0$, $E = -g_e$ ($0 \le E \le P$), $U = S + 2P$, $D' = U + \max(T, 2P)$, and lane floor $F \in \{-100, -16{,}000\}$. The runtime guard checks both the base condition ($K + S + P < |F|$) and the banded conditions $F - U \ge \text{INT}_{\min}$, $2U \le \text{INT}_{\max}$, and $F < -(D' + U)$, verifies that every adjacent peeled-boundary best-score difference $H(x, y) - H(x-1, y)$ and $H(x, y) - H(x, y-1)$ lies in $[-P, S + P]$, and confirms $\min H - (\text{width} + \text{height})\max(T, P) > \text{min}$ so no interior cell reaches the 32-bit sentinel floor.

1. **Difference invariant ($v, u \in [-P, S + P]$):** At any interior cell $(x, y)$, opening a gap from $(x, y-1)$ or $(x-1, y)$ gives $u(x, y) = H(x, y) - H(x, y-1) \ge -P$ and $v(x, y) = H(x, y) - H(x-1, y) \ge -P$. Conversely, $M(x, y) = H(x-1, y-1) + S(a_x, b_y) \le (H(x, y-1) + P) + S$, $G_A(x, y) \le H(x, y-1) - E \le H(x, y-1)$, and any horizontal gap run reaching $G_B(x, y)$ from an interior start $(x', y)$ or peeled column $(c_0 + 1, y)$ pays $P + (x - x' - 1)E$ while row $y - 1$ admits a matching horizontal gap run costing at most the same, yielding $G_B(x, y) - H(x, y-1) \le S + P$ (and symmetrically $v(x, y) \le S + P$).
2. **State updates (`alignment_diff.inc`):** Assuming $p_V \in [-P, S + P]$ and prior offsets $p_{OM}, p_{OA}, p_{OB} \in [F, 0]$:
   - `cm = max(prof - pV, F)`: $\text{prof} - p_V \in [-T - S - P,\; S + P] \subseteq [-D',\; U] \subset (F, \text{INT}_{\max}]$, with no overflow and no floor clipping of real matches.
   - `ca = max(max(pOA - E, max(pOM, pOB) - P), F)`: every operand lies in $[F - P, 0] \subseteq [F - U, 0] \subseteq [\text{INT}_{\min}, 0]$, and since $\max(p_{OM}, p_{OA}, p_{OB}) = 0$, $ca \in [-P, 0]$.
   - Intra-lane `cb`: with `vx, vb` $\in [F, S + P]$, `vx - P` and `vb - E` lie in $[F - P, S + P] \subseteq [F - U, U]$, and subtracting `pV` $\in [-P, S + P]$ from `t` $\in [F, S + P]$ lies in $[F - (S + P), S + 2P] \subseteq [F - U, U] \subseteq [\text{INT}_{\min}, \text{INT}_{\max}]$.
   - Inter-lane prefix-scan carries and lazy-F: carries are accumulated in exact 64-bit absolute scores, converted relative to $H(y-1)$ of lane $l+1$'s first column, and clamped to $[F, U]$ (never truncating any real carry since $G_B - H(x, y-1) \le S + P \le U$). Each lazy-F step computes `max(vf - E, F) - pV` $\in [F - (S + P), U + P] \subseteq [F - U, 2U] \subseteq [\text{INT}_{\min}, \text{INT}_{\max}]$.
   - Next-row differences and offsets: `cV = (pV + h) - hleft` has intermediate sum `pV + h` $\in [-2P, 2(S + P)] \subseteq [-U, 2U] \subseteq [\text{INT}_{\min}, \text{INT}_{\max}]$ and final value $v(x, y) \in [-P, S + P]$; offsets `cm/ca/cb - h` lie in $[F - (S + P), 0] \subseteq [F - U, 0] \subseteq [\text{INT}_{\min}, 0]$ before clamping to $[F, 0]$.
3. **Traceback comparisons and floor-clipping safety:** `MATCH` compares prior offsets `dA == 0`, `dB == 0` (exact because optimal states have offset $0$); `GAP_A` compares `ca` ($\ge -P$) against `pOA - E`, `pOB - P`, `pOM - P` $\in [F - U, 0]$; `GAP_B` computes `bc = cb + pV` $\in [F - P, 2(S + P)] \subseteq [F - U, 2U]$ (at least $-2P$ for any real cell) and compares against `eA - P`, `eB - E`, `eM - P` $\in [F - U, U]$. Because $F < -(D' + U)$ and every real deciding transition has value $\ge -D'$ while one step can raise a floor-clipped value by at most $+U$, no floor-clipped state can ever reach $-D'$, alter any cell score, or create a spurious traceback tie.

### Appendix E. Comparator Configuration and Complete Thread-Scaling Data

All comparators were built cleanly on `pop-os` (`GCC 13.3.0`, `benchmarks/compare_harness.sh`, `benchmarks/journal_bench.sh`, `benchmarks/journal_v130_extra.sh`):
- `ksw2` (`289609b`, 2023): `gcc -O3 -msse4.1`, `ksw_extz2_sse` (`zdrop=-1`, `flag=0`; unbanded `w=-1` and symmetric enclosing `w = b + |m - n|`).
- `parasail` (`v2.6.2` / `600fb26`): `gcc -O3 -mavx2`, 32-bit `nw_trace_scan_avx2_256_32` and `sw_trace_striped_avx2_256_32` for DNA; 16-bit `nw_trace_scan_avx2_256_16` and `nw_trace_striped_avx2_256_16` (`open=11, extend=1`) for BLOSUM62 proteins.
- `WFA2-lib` (`v2.3.5` / `cf3eb92`): `-O3 -march=native`, `wf_heuristic_none`, penalties `(0, 6, 8, 3)` mapped via $S = (m + n - s_{\text{wfa}})/2$.
- `edlib` (`v1.2.7` / `ec2310e`): `g++ -O3`, `EDLIB_MODE_NW`, `EDLIB_TASK_DISTANCE`.
- `SSW` (`a66636b`, 2026): `gcc -O3`, `ssw_align` (`+2 / -2 / -2 / -1`).

**In-process protein medians (15 warm reps, ms):** TP53: `parasail scan` 0.064, `parasail striped` 0.410, `full 1T` 0.277, `--linear 1T` 0.237; POLR2A: 1.155 / 8.860 / 2.803 / 3.774; BRCA1: 1.120 / 8.023 / 2.678 / 3.593; MTOR: 1.572 / 15.707 / 4.862 / 5.751; ATM: 2.981 / 22.790 / 6.887 / 8.014.

**Complete thread scaling (seed 1, median of 3, wall ms [speedup vs 1T], 16T includes SMT):**
- **20 kb 10%:** `full` 92.4 (1.00×) / 64.6 (1.43×) / 50.6 (1.83×) / 48.1 (1.92×) / 49.4 (1.87×); `--linear` 78.8 (1.00×) / 52.0 (1.52×) / 47.2 (1.67×) / 44.1 (1.79×) / 44.5 (1.77×).
- **50 kb 10%:** `full` 498.1 (1.00×) / 289.7 (1.72×) / 201.5 (2.47×) / 179.4 (2.78×) / 166.4 (2.99×); `--linear` 370.3 (1.00×) / 218.3 (1.70×) / 167.3 (2.21×) / 134.1 (2.76×) / 133.0 (2.78×).
- **50 kb unrelated:** `full` 642.1 (1.00×) / 446.1 (1.44×) / 366.8 (1.75×) / 354.0 (1.81×) / 368.7 (1.74×); `--linear` 579.7 (1.00×) / 350.5 (1.65×) / 237.5 (2.44×) / 187.4 (3.09×) / 185.4 (3.13×).

---

## References

*(Rendered from `paper/references.bib` via BibTeX / Pandoc `--citeproc`.)*
