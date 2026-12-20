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

Heuristic mappers like `minimap2` and `BLAST+` are built for searching huge databases, not proving optimality—they can miss the true optimal alignment around complex indels, repeats, or divergent regions. Yet whenever you need a **guaranteed exact** affine-gap alignment (comparing viral or organelle genomes, validating Sanger/amplicon variants across indels, aligning full-length proteins with BLOSUM/PAM matrices, or establishing ground truth for heuristic pipelines), existing exact libraries each force a sharp compromise:

| Tool | What it does best | Where it hits a wall |
|---|---|---|
| **`WFA2` / `BiWFA`** | Blazing fast on near-identical DNA ($\le 1\%$ divergence) | Slows sharply on divergent (10%+) or unrelated DNA; no protein substitution matrices |
| **`ksw2`** | General affine scoring (SSE4.1 difference-encoded) | Single-threaded per pair; unbanded 50 kb global traceback takes **2.76 GiB** RAM (and lacks AVX2) |
| **`parasail`** | Dedicated AVX2 kernels (fastest in-process on short BLOSUM62 proteins) | Single-threaded per pair; 32-bit 50 kb global DNA traceback takes **9.5 GiB** RAM |
| **`edlib`** | Ultra-fast unit-cost edit distance | Unit-cost Levenshtein only—no affine gap penalties or substitution matrices |
| **`SSW`** | Fast 16-bit local alignment at moderate divergence | Local only; saturates at `INT16_MAX` (`32,767`) on long closely related sequences |

**Nucleics Align (v2.2.1)** extends Isaac Turner's [seq-align](https://github.com/noporpoise/seq-align) to unify all modern exact acceleration families in one portable C11 library and CLI suite: **certified interior waypoint cuts** (`alignment_cuts.c`), certified global and local banding with affine gap-chaining seed pruning and a 256 MiB band checkpoint cap, peeled-edge 8/16-bit difference-encoded striped SIMD, linear-space Hirschberg/Myers-Miller (`--linear`, with 32-byte lanes on both AVX2 and ARM64 NEON), budgeted bidirectional wavefront alignment (`--wfa`, with AVX2 and ARM64 NEON match extension), and Ukkonen-banded Myers bit-vector edit distance (`--scoreonly`).

- **Strict determinism by default:** every default matrix optimisation — including certified interior cuts — produces the **exact same score and byte-identical Gotoh traceback** as plain scalar dynamic programming (verified by ~11.3 million randomised differential tests across 13 suites).
- **Explicit speed/memory modes:** opt-in `--linear`, `--wfa`, `--scoreonly`, and `--fastlocal` guarantee the exact same optimal score when you want megabyte-scale RAM or maximum speed on close or megabase sequences.
- **When to use something else:** for mapping millions of reads to a gigabase reference, use `minimap2`. For very ultra-low-divergence ($\le 0.1\%$) 100–300 kb DNA or 35–100 kb 8–10% ONT reads where unbudgeted wavefronts stay compact, `WFA2 BiWFA` can still lead; for warm in-process short protein loops, `parasail scan` is 2.3–4.4× faster; for divergent or unrelated unit-cost edit distance, `edlib` remains faster.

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

## Which mode should I pick?

Here is the checklist I use myself:

| What you have | Command | Why |
|---|---|---|
| Everyday global alignment | `./bin/needleman_wunsch --printscores seqA seqB` | Exact, cut-decomposed & banded (256 MiB checkpoint cap), multi-threaded, fixed tie-breaking |
| Near-identical & HiFi pairs (~0.1%–5% divergence up to 1 Mb) | `./bin/needleman_wunsch --wfa --printscores --file pairs.fa` | Certified interior cuts + $O(s)$-space BiWFA with AVX2/NEON match extension (**97 ms** at 1 Mb 0.1%, **128 ms** at 1 Mb 1% in 37–38 MiB); raise the diagonal-update cap with `--wfabudget <n>` if needed |
| Long or divergent pairs (50 kb – 1 Mb+) | `./bin/needleman_wunsch --linear --printscores --file pairs.fa` | Keeps RAM at most 38–97 MiB even at 1 Mb and 5% divergence; combines certified interior cuts with 8/16-bit peeled-edge banded passes and banded Myers bit-vector split rows on unit-cost pairs |
| Mixed batch of short and long pairs | `./bin/needleman_wunsch --linearabove 100000 --printscores --file pairs.fa` | Exact matrices for short pairs, linear memory for long ones |
| Just the score | `./bin/needleman_wunsch --scoreonly --file pairs.fa` | Fastest for scores alone (linear memory); uses Ukkonen-banded Myers bit-vector under unit costs (`0/-1/0/-1`), budgeted vectorised/bidirectional WFA on similar affine pairs, and banded/striped SIMD fallback |
| Best local hit | `./bin/smith_waterman --maxhits 1 --file pairs.fa.gz` | Certified exact banded Smith-Waterman on similar large pairs and $O(n)$-memory rectangle scans otherwise; skips indexing sub-optimal hits (add opt-in `--fastlocal` for ~4 MiB verified BiWFA/linear reconstruction) |
| Protein alignment | `./bin/needleman_wunsch --scoring BLOSUM62 seqA seqB` | Built-in PAM30, PAM70, BLOSUM80, BLOSUM62 |
| Overlap alignment | `./bin/needleman_wunsch --freestartgap --freeendgap seqA seqB` | Free overhangs at both ends |
| Repeated substrings in one sequence | `./bin/lcs ACGTACGTTACGACGT` | Lists common substrings longest first |

> [!NOTE]
> `--linear`, `--linearfallback`, `--linearabove`, `--wfa` and `--fastlocal` always return the same optimal score as the default aligner, but when several alignments tie for the best score they may pick a different one.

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

## How it compares to other exact aligners

Five-seed median wall time and peak RSS on a standard 8-core Linux desktop (AMD Ryzen 7 5700G, GCC 13.3.0 `-O3`, default DNA global `+1 / -2 / -4 / -1`, v2.2.0; every tool programmatically asserted to return the identical optimal score):

| Global 50 kb DNA (`+1/-2/-4/-1`) | 1% sub. | 10% sub. | Unrelated | Peak RSS (1% / 10% / unrel.) |
|---|---:|---:|---:|---:|
| **Nucleics Align `--wfa` (1T)** | **7.25 ms** | *(falls back: 397.9 ms)* | *(falls back: 672.6 ms)* | **4.0** / 26.4 / 2,392 MiB |
| **Nucleics Align default (1T)** | 8.00 ms | 329.7 ms | 601.6 ms | **4.1 / 26.3** / 2,392 MiB |
| **Nucleics Align `--linear` (1T)** | 8.33 ms | 362.8 ms | 566.7 ms | **4.1 / 5.1 / 6.4 MiB** |
| **Nucleics Align `--linear` (8T)** | 8.13 ms | **136.9 ms** | **191.0 ms** | **4.0 / 6.2 / 7.4 MiB** |
| `WFA2 BiWFA` (1T) | 17.78 ms | 853.9 ms | 10,008.4 ms | 5.5 / 18.5 / 44.4 MiB |
| `ksw2` (unbanded SSE4.1, 1T) | 2,338.4 ms | 2,321.4 ms | 2,337.4 ms | 2,762 / 2,760 / 2,762 MiB |
| `ksw2` (enclosing band $w=b+\|D\|$, 1T) | 81.55 ms | — | — | 89.6 MiB |
| `parasail` (scan32 AVX2, 1T) | 5,531.9 ms | 5,584.1 ms | 5,698.1 ms | 9,542 / 9,535 / 9,540 MiB |

Key crossovers across all benchmarks (20 kb–1 Mb DNA, real genomes, Waypoint-protocol long reads, and BLOSUM62 proteins):
- **Similar DNA (20–50 kb at 1%, 1T):** certified interior cuts make every single-threaded mode beat `WFA2 BiWFA` — at 50 kb 1%, `--wfa` (**7.25 ms**), `default` (**8.00 ms**, canonical Gotoh), and `--linear` (**8.33 ms**) are **2.1–2.5× faster** than `WFA2 BiWFA` (**17.78 ms**) and **9.8–11.2× faster** than enclosing-band `ksw2` (**81.55 ms**) in **4.0–4.1 MiB** RAM.
- **Divergent & unrelated DNA (20–50 kb):** single-threaded `--linear` uses **3.5–6.4 MiB** and leads every single-threaded comparator—**3.4–6.4×** faster than unbanded `ksw2` (128–541× less RAM), **7.7–15.4×** faster than 32-bit `parasail` (373–1,870× less RAM), **1.9–2.4×** faster than `WFA2 BiWFA` at 10%, and **13.5–17.7×** faster on unrelated pairs (**52.4× faster** on 8 threads). Under the 256 MiB band checkpoint cap, `default` at 50 kb 10% drops from 559 to **26.3 MiB** RSS. Across all six 20–50 kb workloads, single-threaded `--linear` is **3.4–281×** faster than unbanded `ksw2` and **7.7–664×** faster than `parasail`.
- **Megabase & real genomes (8T):** aligns 29.9 kb SARS-CoV-2 in **3.66 ms** (3.3 MiB, `full`), 197 kb Mpox in **17.4–18.9 ms** global / **182.5 ms** exact best-hit local, 580 kb *M. genitalium* in **213.0 ms** (`--wfa`) / **226.2 ms** (`full`, 59.8 MiB — **7.4× faster and 54× less RAM** than v2.1.0), and **1 Mb at 1%** in **127.8 ms** (`--wfa`, 37 MiB), **149.0 ms** (`full`, 38 MiB), or **165.9 ms** (`--linear`, 38 MiB) — **23.9–31.0× faster** than single-threaded `WFA2 BiWFA` (**3,959.9 ms**). At 1 Mb 0.1%, `--linear` takes **93.1 ms** and `--wfa` takes **97.0 ms** (38 MiB).
- **Waypoint-protocol long reads & tandem repeats (`0/-4/-6/-2`, 1T):** on a 34-pair long-read suite (15–500 kb HiFi/Revio, 30–100 kb 3–5%, 20–100 kb 6–10% ONT with SVs, and 60–100 kb tandem repeats), v2.2.0 achieves a **1.11×** (`pop-os` AVX2) to **1.61×** (Ryzen AI Max+ 395 AVX-512) pooled 30-pair median speedup over `-O3 -march=native` `WFA2 BiWFA` (up to **3.1×** faster on 500 kb Composite HiFi and **4.2×** faster on 80 kb 3% synthetic reads, and **2.0–2.7×** faster on 100 kb tandem repeats across x86-64 and Apple M5 Pro ARM64; see [docs/performance.md](docs/performance.md)).
- **Local, edit distance, & proteins:** certified banded local avoids `SSW`'s 16-bit saturation (`32,767`) at 20 kb 1% (**27.8 ms** 8T, 4.3 MiB; **19.6 ms** `--fastlocal`), while `SSW` stays faster 1T at 10%; `--scoreonly` beats `edlib` at 1% unit-cost edit distance (**3.35 vs 3.54 ms** at 20 kb; **4.97 vs 6.04 ms** at 50 kb); on BLOSUM62 proteins up to 3,066 aa (ATM in **8.5 ms**, 2.4 MiB on 8T), `parasail scan` is faster in-process (2.3–4.4×) while `--linear` cuts peak CLI RAM **3.2–8.2×** on the four larger proteins.

Global alignment scaling on `pop-os` (AMD Ryzen 7 5700G, 8 default threads, default `make` build, v2.2.0):

<p align="center">
  <img src="docs/figures/perf-pop-os.svg" width="760" alt="Global alignment wall time on pop-os (Ryzen 7 5700G) across 5 kb to 1 Mb">
</p>

See [docs/performance.md](docs/performance.md) and the full [manuscript PDF](paper/manuscript.pdf) for complete tables, proofs, and reproducible benchmark harnesses.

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
