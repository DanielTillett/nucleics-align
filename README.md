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

**Nucleics Align** extends Isaac Turner's [seq-align](https://github.com/noporpoise/seq-align) to combine modern exact acceleration techniques in one portable C11 library and CLI suite: **certified interior waypoint cuts** (`alignment_cuts.c`), certified global and local banding with affine gap-chaining seed pruning, a 256 MiB band checkpoint cap, certified column windows for strip traceback replay, single-pass fused 8/16-bit difference-encoded striped SIMD, parallel linear-space Hirschberg/Myers-Miller (`--linear`, with 32-byte lanes on both AVX2 and ARM64 NEON), budgeted bidirectional wavefront alignment (`--wfa`, with AVX2 and ARM64 NEON match extension), and Ukkonen-banded Myers bit-vector edit distance (`--scoreonly`).

- **Strict determinism by default:** Every default matrix optimization — including certified interior cuts and certified strip-replay windows — returns the **same optimal score and byte-identical Gotoh traceback** as plain scalar dynamic programming (verified across 14 C test suites totaling over 11 million assertions, 9 public API test groups, and 148 CLI fixtures).
- **Explicit speed and memory modes:** Opt-in `--linear`, `--wfa`, `--scoreonly`, and `--fastlocal` return the same optimal score when you need megabyte-scale RAM or higher speed on close or megabase sequences.
- **When to use another tool:** For mapping millions of reads to a gigabase reference, use `minimap2`. For ultra-low-divergence ($\le 0.1\%$) 100–300 kb DNA or 35–100 kb 8–10% ONT reads where unbudgeted wavefronts remain compact, `WFA2 BiWFA` can be faster. For warm in-process short protein loops, `parasail scan` is 2.3–4.9× faster. For divergent or unrelated unit-cost edit distance, `edlib` remains faster.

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
| Everyday global alignment | `./bin/needleman_wunsch --printscores seqA seqB` | Exact, cut-decomposed, and banded (256 MiB checkpoint cap), multi-threaded, with fixed tie-breaking |
| Near-identical and HiFi pairs (~0.1%–5% divergence up to 1 Mb) | `./bin/needleman_wunsch --wfa --printscores --file pairs.fa` | Certified interior cuts and $O(s)$-space BiWFA with AVX2/NEON match extension (**89 ms** at 1 Mb 0.1%, **126 ms** at 1 Mb 1% in 38 MiB); raise the diagonal-update cap with `--wfabudget <n>` if needed |
| Long or divergent pairs (50 kb – 1 Mb+) | `./bin/needleman_wunsch --linear --printscores --file pairs.fa` | Keeps RAM within 38–133 MiB even at 1 Mb and 5% divergence; combines certified interior cuts, parallel recursive Hirschberg, fused 8/16-bit peeled-edge banded passes, and banded Myers bit-vector split rows on unit-cost pairs |
| Mixed batch of short and long pairs | `./bin/needleman_wunsch --linearabove 100000 --printscores --file pairs.fa` | Uses matrix alignment for short pairs and linear memory for long pairs |
| Optimal score only | `./bin/needleman_wunsch --scoreonly --file pairs.fa` | Fastest mode for scores alone (linear memory); uses Ukkonen-banded Myers bit-vector under unit costs (`0/-1/0/-1`), budgeted vectorised or bidirectional WFA on similar affine pairs, and banded or striped SIMD fallback |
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

Five-seed median wall time and peak RSS on an 8-core Linux desktop (AMD Ryzen 7 5700G, GCC 13.3.0 `-O3`, default DNA global `+1 / -2 / -4 / -1`, commit `7fcfa91`; every tool is programmatically asserted to return the identical optimal score):

| Global 50 kb DNA (`+1/-2/-4/-1`) | 1% sub. | 10% sub. | Unrelated | Peak RSS (1% / 10% / unrel.) |
|---|---:|---:|---:|---:|
| **Nucleics Align `--wfa` (1T)** | **7.24 ms** | *(falls back: 262.0 ms)* | *(falls back: 601.9 ms)* | **4.4** / 26.8 / 2,392 MiB |
| **Nucleics Align default (1T)** | 8.00 ms | 195.5 ms | 533.8 ms | **4.4 / 26.7** / 2,392 MiB |
| **Nucleics Align `--linear` (1T)** | 8.08 ms | 281.8 ms | 334.0 ms | **4.4 / 5.4 / 6.5 MiB** |
| **Nucleics Align `--linear` (8T)** | 8.25 ms | **57.65 ms** | **92.40 ms** | **4.4 / 9.3 / 10.1 MiB** |
| `WFA2 BiWFA` (1T) | 18.52 ms | 855.5 ms | 9,938.6 ms | 5.5 / 18.5 / 44.4 MiB |
| `ksw2` (unbanded SSE4.1, 1T) | 2,359.1 ms | 2,353.0 ms | 2,349.1 ms | 2,762 / 2,760 / 2,761 MiB |
| `ksw2` (enclosing band $w=b+\|D\|$, 1T) | 83.35 ms | — | — | 89.6 MiB |
| `parasail` (scan32 AVX2, 1T) | 5,586.6 ms | 5,612.1 ms | 5,672.1 ms | 9,541 / 9,535 / 9,540 MiB |

Key results across all benchmarks (20 kb – 1 Mb DNA, real genomes, Waypoint-protocol long reads, and BLOSUM62 proteins):
- **Similar DNA (20–50 kb at 1%, 1T):** Certified interior cuts allow every single-threaded mode to outperform `WFA2 BiWFA`. At 50 kb 1%, `--wfa` (**7.24 ms**), `default` (**8.00 ms**, canonical Gotoh), and `--linear` (**8.08 ms**) are **2.3–2.6× faster** than `WFA2 BiWFA` (**18.52 ms**) and **10.3–11.5× faster** than enclosing-band `ksw2` (**83.35 ms**) in **4.4 MiB** RAM.
- **Divergent and unrelated DNA (20–50 kb):** Single-threaded `--linear` uses **3.7–6.5 MiB** and outperforms every single-threaded comparator: **6.4–8.4×** faster than unbanded `ksw2` (141–511× less RAM), **11.7–19.9×** faster than 32-bit `parasail` (413–1,766× less RAM), **2.4–3.0×** faster than `WFA2 BiWFA` at 10%, and **20.4–29.8×** faster on unrelated pairs (**107.6× faster** at 8 threads: **92.4 ms** vs **9,938.6 ms**). Under the 256 MiB band checkpoint cap and certified strip-replay window, `default` (1T) at 50 kb 10% runs in **195.5 ms / 26.7 MiB** (**1.69× faster** than v2.2.0).
- **Megabase and real genomes (8T):** Aligns 29.9 kb SARS-CoV-2 in **3.72 ms** (3.3 MiB, `--linear`), 29.9 kb SARS-CoV-2 vs SARS-CoV-1 in **35.02 ms** (6.9 MiB, `--linear`, **2.17× faster** than v2.2.0), 197 kb Mpox in **17.6–18.1 ms** global / **178.4 ms** exact best-hit local, 580 kb *M. genitalium* in **134.9 ms** (`--linear`, 35.7 MiB) / **206.3 ms** (`--wfa`, 59.9 MiB), and **1 Mb at 1%** in **125.8 ms** (`--wfa`, 38 MiB), **146.0 ms** (`full`, 37 MiB), or **168.8 ms** (`--linear`, 38 MiB) — **23.5–31.5× faster** than single-threaded `WFA2 BiWFA` (**3,961.6 ms**). At 1 Mb 0.1%, `--linear` finishes in **86.7 ms** and `--wfa` in **88.9 ms** (38 MiB).
- **Waypoint-protocol long reads and tandem repeats (`0/-4/-6/-2`, 1T, v2.2.0):** On a 34-pair long-read suite (15–500 kb HiFi/Revio, 30–100 kb 3–5%, 20–100 kb 6–10% ONT with SVs, and 60–100 kb tandem repeats), v2.2.0 achieves a **1.11×** (`pop-os` AVX2) to **1.61×** (Ryzen AI Max+ 395 AVX-512) pooled 30-pair median speedup over `-O3 -march=native` `WFA2 BiWFA` (up to **3.1×** faster on 500 kb Composite HiFi, **4.2×** faster on 80 kb 3% synthetic reads, and **2.0–2.7×** faster on 100 kb tandem repeats; see [docs/performance.md](docs/performance.md)).
- **Local, edit distance, and proteins:** Certified banded local avoids `SSW`'s 16-bit saturation (`32,767`) at 20 kb 1% (**27.66 ms** 8T, 4.5 MiB; **18.47 ms** `--fastlocal`), and certified-window strip replay cuts 20 kb 10% local `sw_8t` from 117.1 ms to **63.27 ms** (**1.85× faster**, 14.1 MiB) and 20 kb unrelated `sw_8t` to **99.04 ms** (**5.3× faster** than `SSW`). `--scoreonly` beats `edlib` at 50 kb 1% unit-cost edit distance (**5.03 vs 5.76 ms**). On BLOSUM62 proteins up to 3,066 aa (ATM in **6.87 ms**, 2.7 MiB on 8T `--linear`), `parasail scan` is faster in-process (2.3–4.9×) while `--linear` uses **3.0–7.2×** less CLI RAM on the four larger proteins.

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
