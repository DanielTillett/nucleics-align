<p align="center">
  <img src="docs/figures/nucleics-align-hero.png" width="760"
       alt="Nucleics Align v2.2: fast, exact pairwise DNA and protein alignment in C11, Python and Perl — mirrored four-channel chromatogram traces locked together by vertical alignment tie-lines and an indel gap bridge.">
</p>

# Nucleics Align

**Fast, exact pairwise sequence alignment in C11**: optimal local (Smith-Waterman) and global (Needleman-Wunsch) alignment with affine gaps, from the command line, Python, Perl, or C/C++ — with zero external alignment-library dependencies.

[![CI](https://github.com/DanielTillett/nucleics-align/actions/workflows/ci.yml/badge.svg)](https://github.com/DanielTillett/nucleics-align/actions/workflows/ci.yml)
[![Licence: BSD 3-Clause](https://img.shields.io/badge/licence-BSD%203--Clause-blue.svg)](LICENSE)
![C11](https://img.shields.io/badge/C-C11-555.svg)
![Python 3.7+](https://img.shields.io/badge/python-3.7%2B-3776ab.svg)
![Platforms: Linux | macOS](https://img.shields.io/badge/platforms-Linux%20%7C%20macOS-lightgrey.svg)

## Why Nucleics Align?

Heuristic mappers such as `minimap2` and `BLAST+` are built for searching large databases rather than proving optimality, so they can miss the optimal alignment around complex indels, repeats, or divergent regions. When you require a **guaranteed exact** affine-gap alignment (for comparing viral or organelle genomes, validating Sanger or amplicon variants across indels, aligning full-length proteins with BLOSUM or PAM matrices, or generating ground truth for heuristic pipelines), existing exact libraries each impose a major trade-off:

| Tool | Primary strength | Limitation |
|---|---|---|
| **`WFA2` / `BiWFA`** | High speed on near-identical DNA ($\le 1\%$ divergence) | Slows substantially on divergent (10%+) or unrelated DNA; does not support protein substitution matrices |
| **`ksw2`** | General affine scoring (SSE4.1 difference-encoded) | Single-threaded per pair; unbanded 50 kb global traceback uses **2.76 GiB** RAM (and lacks AVX2) |
| **`parasail`** | Dedicated AVX2 kernels (fastest in-process on short BLOSUM62 proteins) | Single-threaded per pair; 32-bit 50 kb global DNA traceback uses **9.5 GiB** RAM |
| **`edlib`** | Very fast unit-cost edit distance | Unit-cost Levenshtein only; does not support affine gap penalties or substitution matrices |
| **`SSW`** | Fast 16-bit local alignment at moderate divergence | Local alignment only; saturates at `INT16_MAX` (`32,767`) on long closely related sequences |

**Nucleics Align** extends Isaac Turner's [seq-align](https://github.com/noporpoise/seq-align) to combine modern exact acceleration techniques in one portable C11 library and CLI suite: **certified interior waypoint cuts** with a compact inverted disjoint-*k*-mer index (`alignment_cuts.c`), **certified path-following corridors** with provably admissible 512 bp piece cost floors (`alignment_corridor.c`), certified global and local banding with affine gap-chaining seed pruning, a 256 MiB strip-checkpoint cap covering both narrowed bands and full-width corridors, certified column windows for strip traceback replay, a register-resident zero-lazy-F anti-diagonal 8-bit Suzuki-Kasahara score-only kernel (`alignment_adiag.inc`), single-pass fused 8/16-bit difference-encoded striped SIMD, parallel linear-space Hirschberg/Myers-Miller (`--linear`, with 32-byte lanes on both AVX2 and ARM64 NEON), budgeted bidirectional wavefront alignment (`--wfa`, with AVX2 and ARM64 NEON match extension), Ukkonen-banded Myers bit-vector edit distance, and length-bucketed inter-sequence batch SIMD with short-pair WFA similarity gating (`alignment_batch.c`, `--scoreonly`).

- **Strict determinism by default:** Every default matrix optimisation — including certified interior cuts, certified path-following corridors, full-width strip checkpointing, anti-diagonal score-only passes, and certified strip-replay windows — returns the **same optimal score and byte-identical Gotoh traceback** as plain scalar dynamic programming (verified across 15 C test suites totalling over 11 million assertions, 9 public API test groups, 148 CLI fixtures, and 20 Python tests).
- **Explicit speed and memory modes:** Opt-in `--linear`, `--wfa`, `--scoreonly`, and `--fastlocal` return the same optimal score when you need megabyte-scale RAM or higher speed on close or megabase sequences.
- **When to use another tool:** For mapping millions of reads to a gigabase reference, use `minimap2`. For ultra-low-divergence ($\le 0.1\%$) 100–300 kb DNA where unbudgeted wavefronts remain compact, `WFA2 BiWFA` can be slightly faster. For warm in-process short protein loops, `parasail scan` is 2.3–4.9× faster. For divergent or unrelated unit-cost edit distance, `edlib` remains faster.

<p align="center">
  <img src="docs/figures/alignment-modes.svg" width="760" alt="Global vs overlap vs local alignment of the same two DNA sequences">
</p>

## Quick start

```console
$ git clone https://github.com/DanielTillett/nucleics-align
$ cd nucleics-align
$ make
$ ./bin/needleman_wunsch --printscores --pretty GATTACAGATTACA GATCACAGTTACA
GATTACAGATTACA
|||*|||| |||||
GATCACAG-TTACA
score: 5
```

In `--pretty` output, `|` is a match, `*` is a mismatch, and a space is a gap.

## Choosing a mode

Use this table to select the right command for your input:

| Workload | Command | Reason |
|---|---|---|
| Everyday global alignment | `./bin/needleman_wunsch --printscores seqA seqB` | Exact, cut-decomposed, and strip-checkpointed (256 MiB cap even on unrelated pairs), multi-threaded, with fixed tie-breaking |
| Near-identical and HiFi pairs (~0.1%–5% divergence up to 1 Mb) | `./bin/needleman_wunsch --wfa --printscores --file pairs.fa` | Certified interior cuts and $O(s)$-space BiWFA with AVX2/NEON match extension (**46 ms** at 1 Mb 0.1%, **84 ms** at 1 Mb 1% in **10 MiB**); raise the diagonal-update cap with `--wfabudget <n>` if needed |
| Long or divergent pairs (50 kb – 1 Mb+) | `./bin/needleman_wunsch --linear --printscores --file pairs.fa` | Keeps RAM within $O(m+n)$ memory even at 1 Mb and 5% divergence (**0.77 s** on M5 Pro, **1.69 s** on `pop-os`); combines certified interior cuts, certified path-following corridors, parallel recursive Hirschberg, fused 8/16-bit peeled-edge banded passes, and banded Myers bit-vector split rows on unit-cost pairs |
| Mixed batch of short and long pairs | `./bin/needleman_wunsch --linearabove 100000 --printscores --file pairs.fa` | Uses matrix alignment for short pairs and linear memory for long pairs |
| Optimal score only | `./bin/needleman_wunsch --scoreonly --file pairs.fa` | Fastest mode for scores alone (linear memory); uses length-bucketed inter-sequence batch SIMD for short pairs ($\le 2,048$ bp/aa) in regular files, Ukkonen-banded Myers bit-vector under unit costs (`0/-1/0/-1`), similarity-gated budgeted WFA on similar affine pairs, certified path-following corridors on divergent long pairs, and banded or striped SIMD fallback |
| Best local hit | `./bin/smith_waterman --maxhits 1 --file pairs.fa.gz` | Uses certified exact banded Smith-Waterman on similar large pairs and certified-window strip replay otherwise; skips indexing sub-optimal hits (add `--fastlocal` for ~3–7 MiB verified BiWFA/linear reconstruction) |
| Protein alignment | `./bin/needleman_wunsch --scoring BLOSUM62 seqA seqB` | Uses built-in `PAM30`, `PAM70`, `BLOSUM80`, or `BLOSUM62` presets |
| Overlap alignment | `./bin/needleman_wunsch --freestartgap --freeendgap seqA seqB` | Removes penalties for leading and trailing gaps |
| Repeated substrings in one sequence | `./bin/lcs ACGTACGTTACGACGT` | Prints repeated substrings in descending order of length |

> [!NOTE]
> `--linear`, `--linearfallback`, `--linearabove`, `--wfa`, and `--fastlocal` always return the same optimal score as the default aligner, but when several alignments tie for the best score they may select a different alignment.

## Building

Nucleics Align builds on Linux, macOS, and Windows under WSL (native Windows compilers are not supported). You need a C11 compiler (`gcc` or `clang`), `make`, `zlib` (`zlib1g-dev` on Debian/Ubuntu; built into macOS), and a C++ compiler if you want the C++ examples.

| Command | What it does |
|---|---|
| `make` | Builds the tools in `bin/`, the static library `src/libalign.a`, and the examples |
| `make bin/needleman_wunsch bin/smith_waterman bin/lcs` | Builds just the CLI tools (no C++ compiler needed) |
| `make test` | Runs the C unit tests and the CLI fixtures |
| `make SANITIZE=1 test` | Same, under AddressSanitizer and UndefinedBehaviorSanitizer |
| `make NATIVE=1` | Tunes for your CPU (`-march=native`, enabling AVX-512 where present) |
| `make NO_SIMD=1` | Scalar-only build without SIMD kernels |
| `make DEBUG=1` | Unoptimised build with debug symbols |

There is no `make install`: run the binaries straight from `bin/` or copy them onto your `PATH`.

> [!TIP]
> On x86-64 Linux, a plain `make` already builds AVX2, SSE4.1 and SSE2 versions into one portable binary and picks the best one at startup. You only need `NATIVE=1` if you want AVX-512 on your own machine.

To update an existing checkout:

```console
$ git pull
$ make
```

<details>
<summary>Platform &amp; dependency details</summary>

On x86-64 Linux the SIMD kernels use GCC/clang function multi-versioning (`target_clones` for `avx2`, `sse4.1`, `default`). GCC builds use 8-lane vectors across all three versions; clang uses 4-lane vectors when multi-versioning. `NATIVE=1` enables 16-lane AVX-512 where available. On Arm64 (including Apple silicon), NEON is used automatically.

The library depends on nothing but pthreads; the command line tools also need zlib (for `.gz` input). Since v2.0 nothing is bundled: the `libs/` submodules of earlier versions are gone.

</details>

## Comparison with other exact aligners

Five-seed median wall time and peak RSS on an 8-core Linux desktop (AMD Ryzen 7 5700G, GCC 13.3.0 `-O3`, default portable `make`, DNA global `+1 / -2 / -4 / -1`, commit `31a7e3e`; every tool is programmatically asserted to return the identical optimal score):

| Global 50 kb DNA (`+1/-2/-4/-1`) | 1% sub. | 10% sub. | Unrelated | Peak RSS (1% / 10% / unrel.) |
|---|---:|---:|---:|---:|
| **Nucleics Align `--wfa` (1T)** | **5.89 ms** | *(falls back)* | *(falls back)* | **2.7 MiB** (1%) |
| **Nucleics Align default (1T)** | 6.48 ms | 195.8 ms | 699.3 ms | **2.9 / 25.4 / 64.0 MiB** |
| **Nucleics Align default (8T)** | 6.52 ms | 163.8 ms | 444.6 ms | **2.7 / 25.4 / 63.3 MiB** |
| **Nucleics Align `--linear` (1T)** | 6.74 ms | 283.0 ms | 336.0 ms | **2.9 / 4.9 / 6.4 MiB** |
| **Nucleics Align `--linear` (8T)** | 6.83 ms | **59.40 ms** | **93.57 ms** | **2.7 / 8.4 / 9.9 MiB** |
| `WFA2 BiWFA` (1T) | 18.38 ms | 874.2 ms | 9,938.6 ms *(7fcfa91)* | 5.5 / 18.4 / 44.4 MiB |
| `ksw2` (unbanded SSE4.1, 1T) | 2,347.7 ms | 2,332.1 ms | 2,338.4 ms | 2,762 / 2,759 / 2,762 MiB |
| `ksw2` (enclosing band $w=b+\|D\|$, 1T) | 83.35 ms *(7fcfa91)* | — | — | 89.6 MiB |
| `parasail` (scan32 AVX2, 1T) | 5,586.6 ms *(7fcfa91)* | 5,612.1 ms | 5,672.1 ms | 9,541 / 9,535 / 9,540 MiB |

Key results across all benchmarks (20 kb – 1 Mb DNA, real genomes, Waypoint-inspired long reads, and BLOSUM62 proteins):
- **Similar DNA (20–50 kb at 1%, 1T):** Certified interior cuts with the inverted disjoint-*k*-mer index allow every single-threaded mode to outperform `WFA2 BiWFA`. At 50 kb 1%, `--wfa` (**5.89 ms**), `default` (**6.48 ms**, canonical Gotoh), and `--linear` (**6.74 ms**) are **2.7–3.1× faster** than `WFA2 BiWFA` (**18.38 ms**) in **2.7–2.9 MiB** RAM.
- **Divergent and unrelated DNA (20–50 kb):** Under the full-width strip-checkpointing fallback, `default` peak RAM on 50 kb unrelated drops **37.8×** (from 2,403 MiB to **63.3–64.0 MiB**) while preserving byte-identical canonical Gotoh traceback, and `default` (1T) stays **3.3× faster** than unbanded `ksw2` (**699.3 ms** vs **2,338.4 ms**) with **43× less RAM**. Single-threaded `--linear` uses **3.4–6.4 MiB** and runs 50 kb unrelated in **336.0 ms** (**93.57 ms** at 8 threads).
- **Megabase and real genomes (`pop-os`, 8T):** Aligns 29.9 kb SARS-CoV-2 in **2.93–3.17 ms** (2.5–3.0 MiB), 16.6 kb Human vs Chimp mtDNA in **44.77 ms / 13.0 MiB** (`full`, **20.7× less RAM** than v2.3.0) or **18.02 ms / 5.0 MiB** (`--linear`), 197 kb Mpox in **10.22–10.91 ms** (**3.9–4.1 MiB**), 580 kb *M. genitalium* in **105.6 ms** (`--linear`, **10.2 MiB**) / **179.4 ms** (`--wfa`), **1 Mb at 0.1%** in **45.9–50.0 ms / 10–11 MiB** (**1.6–1.8× faster** than `WFA2 BiWFA` **80.4 ms**), and **1 Mb at 1%** in **83.9 ms** (`--wfa`, **10 MiB**), **105.2 ms** (`full`, **10 MiB**), or **126.8 ms** (`--linear`, **11 MiB**) — **33.2–50.2× faster** than single-threaded `WFA2 BiWFA` (**4,213.4 ms / 45 MiB**).
- **Waypoint-inspired long reads and tandem repeats (`0/-4/-6/-2`, 1T, exact `WFA2 BiWFA` with `wf_heuristic_none`, commit `5029a91`):** With the certified path-following corridor, `default 1T` achieves a **2.02×** pooled median speedup (**27/30 wins**) across the 30-pair long-read suite on `pop-os` (portable AVX2; `--wfa` **1.93×**, `--linear` **1.95×**, oracle **2.53×**) and **2.10×** (**26/30 wins**) on Apple M5 Pro (`NATIVE=1` NEON; `--wfa` **2.16×**, `--linear` **1.67×**, oracle **2.61×**). On `ont_100k_10%`, `default 1T` finishes in **123.6 ms** on M5 Pro (**5.92× faster** than exact BiWFA `732.1 ms`) and **184.5 ms** on `pop-os` (**5.72× faster** than exact BiWFA `1,054.4 ms`), while 8T `--linear` drops to **72.6 ms** on M5 Pro and **159.8 ms** on `pop-os`.
- **Divergent 1 Mb pairs & short-pair `--scoreonly` batches (commit `5029a91`):** At 1 Mb and 5% divergence (`+1/-2/-4/-1`), the certified path-following corridor cuts 8T `--linear` from **30.63 s** to **1.69 s** on `pop-os` (**18.1× faster**; **0.77 s** on M5 Pro) and runs byte-identical canonical `default 8T` in **1.74 s** (`pop-os`) / **0.80 s** (M5 Pro). On regular-file `--scoreonly --file` batches, inter-sequence batch SIMD accelerates 4,000 unrelated 150 bp DNA pairs **18.5×** at 1T (`297.6 → 16.1 ms`, **5.86×** at 8T) on `pop-os` (**11.1×** at 1T / **5.97×** at 8T on M5 Pro) and 2,000 300 aa BLOSUM62 protein pairs **2.26×** (`pop-os`) / **2.49×** (M5 Pro) at 1T with exact optimal scores (see [docs/performance.md](docs/performance.md)).
- **Local, edit distance, and proteins:** Certified banded local avoids `SSW`'s 16-bit saturation (`32,767`) at 20 kb 1% (**27.61 ms** 8T, 4.4 MiB), and certified-window strip replay runs 20 kb 10% local `sw_8t` in **61.05 ms** (14.0 MiB) and 20 kb unrelated `sw_8t` in **104.3 ms** (**5.0× faster** than `SSW`). `--scoreonly` beats `edlib` at both 20 kb 1% (**2.78 vs 3.40 ms**) and 50 kb 1% (**3.84 vs 5.91 ms**) unit-cost edit distance. On BLOSUM62 proteins up to 3,066 aa (ATM in **7.84 ms**, 2.6 MiB on 8T `--linear`), `parasail scan` is faster in-process (2.3–4.9×) while `--linear` uses **3.1–7.5×** less CLI RAM on the four larger proteins.

Read [docs/performance.md](docs/performance.md) and the full [manuscript PDF](paper/manuscript.pdf) for complete tables, proofs, and reproducible benchmark harnesses.

## Python

[`python/nucleics_align.py`](python/nucleics_align.py) wraps the compiled tools using only the Python 3.7+ standard library. Passing an iterable of pairs sends them through a single tool run in parallel and yields results in input order.

```python
import sys
sys.path.insert(0, "python")
from nucleics_align import NeedlemanWunsch, SmithWaterman

nw = NeedlemanWunsch(gap_open=-5, threads=4)
aln = nw.align("ACGTTGCA", "ACGTGCA")
print(aln.align_a, aln.markers, aln.align_b, aln.score, sep="\n")

pairs = [("ACGT", "AGT"), ("GATTACA", "GCATGCA")]
for aln in nw.align_pairs(pairs):
    print(aln.score)
print(list(nw.score_pairs(pairs)))          # scores only, linear memory

for hit in SmithWaterman(max_hits=3).align("ttacgtacgtaa", "acgtacgt"):
    print(hit.score, hit.pos_a, hit.align_a, hit.align_b)
```

| Keywords | Tool options |
|---|---|
| `match`, `mismatch`, `gap_open`, `gap_extend` | `--match`, `--mismatch`, `--gapopen`, `--gapextend` |
| `scoring`, `substitution_matrix`, `substitution_pairs` | `--scoring`, `--substitution_matrix`, `--substitution_pairs` |
| `wildcards={"N": 0}`, `case_sensitive` | `--wildcard N 0`, `--case_sensitive` |
| `no_gaps`, `no_gaps_in_a`, `no_gaps_in_b`, `no_gaps_in_longest`, `no_mismatches` | `--nogaps`, `--nogapsin1`, `--nogapsin2`, `--nogapsinlongest`, `--nomismatches` |
| `free_start_gap`, `free_end_gap`, `linear`, `linear_fallback`, `linear_above`, `wfa`, `wfa_budget` (global) | `--freestartgap`, `--freeendgap`, `--linear`, `--linearfallback`, `--linearabove`, `--wfa`, `--wfabudget` |
| `min_score`, `max_hits`, `fast_local` (local) | `--minscore`, `--maxhits`, `--fastlocal` |
| `threads`, `bin_dir` | `--threads`; where to find the binaries (or set `NUCLEICS_ALIGN_BIN`) |

Examples: [`python/nw_example.py`](python/nw_example.py), [`python/sw_example.py`](python/sw_example.py). Tests: `python3 -m unittest discover python`.

## Perl

[`perl/NeedlemanWunsch.pm`](perl/NeedlemanWunsch.pm) and [`perl/SmithWaterman.pm`](perl/SmithWaterman.pm) expose the same options using the CLI flag names:

```perl
use lib 'perl';
use NeedlemanWunsch;
use SmithWaterman;

my $nw = NeedlemanWunsch->new(gapopen => -5, linear => 1);
my $aln = $nw->do_alignment('ACGTTGCA', 'ACGTGCA');
$nw->print_alignment($aln);
print $nw->do_score('ACGTTGCA', 'ACGTGCA'), "\n";

my $sw = SmithWaterman->new(minscore => 5, maxhits => 3);
$sw->do_alignment('ttacgtacgtaa', 'acgtacgt');
$sw->print_hit($_) for $sw->get_all_hits();
```

Both run the tools over pipes through a shared base, [`perl/NucleicsAlign/Tool.pm`](perl/NucleicsAlign/Tool.pm), which they find beside themselves: copy the `perl/` directory whole. Tests: `perl perl/test.pl`.

## C library

One header, `include/nucleics_align.h`, for C11 and C++. Link against `src/libalign.a` and pthreads (no zlib):

```sh
cc -O3 myprog.c -I include -L src -lalign -lpthread
```

| Call | What it does |
|---|---|
| `na_scoring_new()`, `na_scoring_new_preset()`, `na_scoring_set_*()` | Scores: match/mismatch, gaps, pairs, wildcards, flags, or a preset such as `"BLOSUM62"` |
| `na_global_align()` | Best global alignment into a reusable `na_alignment_t` |
| `na_global_score()` | The score alone, in linear memory |
| `na_local_align()`, `na_local_next()` | Local alignments, fetched best first |
| `na_aligner_set_method()`, `na_aligner_set_threads()`, ... | Full matrices, linear memory or wavefront; threads; budgets |
| `na_score_alignment()` | Score a given pair of aligned strings |

Every call returns an `na_status_t`, with the detail in `na_aligner_last_error()`; nothing in the library calls `exit()`. See [docs/library.md](docs/library.md) and [`examples/`](examples).

## Documentation

The full [documentation index](docs/README.md) covers:
- [Command line tools](docs/command-line.md): every flag with worked examples
- [Choosing scores](docs/scoring.md): DNA/RNA and protein matrices and gap penalties
- [Using the C library](docs/library.md): API signatures, options, tie-breaking and errors
- [Performance](docs/performance.md): benchmarks up to 1 Mb and how every speed-up works
- [Algorithms and references](docs/algorithms.md): the papers behind the code
- [Manuscript (PDF)](paper/manuscript.pdf) ([Markdown](paper/manuscript.md), [LaTeX](paper/manuscript.tex)): full algorithmic proofs, five-seed comparator benchmarks, and appendices

## Citing, contributing & licence

- **Citing:** Use [`CITATION.cff`](CITATION.cff) (or GitHub's **Cite this repository** button), the [manuscript](paper/manuscript.pdf), and the original method papers in [docs/algorithms.md](docs/algorithms.md).
- **Contributing:** Open an issue or PR on [GitHub](https://github.com/DanielTillett/nucleics-align/issues); see [CONTRIBUTING.md](CONTRIBUTING.md) and [CHANGELOG.md](CHANGELOG.md).
- **Licence:** [BSD 3-Clause](LICENSE); see [NOTICE](NOTICE) for attribution to Isaac Turner's `seq-align` (Unlicense) and the NCBI BLAST matrices in `scoring/`.
