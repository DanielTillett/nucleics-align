# Nucleics Align

Align two DNA, RNA or protein sequences and get the optimal score for your scoring rules. Use global alignment for whole sequences, overlap alignment for shared ends or local alignment to find the best matching region.

Nucleics Align extends Isaac Turner’s [seq-align](https://github.com/noporpoise/seq-align). It provides three command-line tools, a C11 library for C and C++, and wrappers for [Python](#python) and [Perl](#perl). It requires no external alignment library.

[![CI](https://github.com/DanielTillett/nucleics-align/actions/workflows/ci.yml/badge.svg)](https://github.com/DanielTillett/nucleics-align/actions/workflows/ci.yml)
[![Licence: BSD 3-Clause](https://img.shields.io/badge/licence-BSD%203--Clause-blue.svg)](LICENSE)
![C11](https://img.shields.io/badge/C-C11-555.svg)
![Python 3.7+](https://img.shields.io/badge/python-3.7%2B-3776ab.svg)
![Platforms: Linux | macOS](https://img.shields.io/badge/platforms-Linux%20%7C%20macOS-lightgrey.svg)

## Before you start

Use Linux, macOS or Windows with WSL. Install Git, Make, a C11 compiler and the zlib development files. The full build also needs a C++ compiler for the examples. See [build options](#building) for a tools-only build.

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

Use the default global alignment when you need reproducible alignment strings. If several alignments share the best score, the default uses [fixed tie-breaking rules](docs/library.md#equal-scoring-alignments). The optional traceback modes can choose a different alignment with the same optimal score.

<p align="center">
  <img src="docs/figures/alignment-modes.svg" width="760" alt="Global vs overlap vs local alignment of the same two DNA sequences">
</p>

Run the following commands from the repository root. Replace `pairs.fa` with a file that contains consecutive pairs of sequences.

| What you need | Command |
|---|---|
| End-to-end alignment with fixed tie-breaking | `./bin/needleman_wunsch --printscores --file pairs.fa` |
| Overlap with free gaps at both ends | `./bin/needleman_wunsch --freestartgap --freeendgap --file pairs.fa` |
| Best local hit | `./bin/smith_waterman --maxhits 1 --file pairs.fa` |
| Global scores without alignment strings | `./bin/needleman_wunsch --scoreonly --file pairs.fa` |
| Protein alignment with a substitution matrix | `./bin/needleman_wunsch --scoring BLOSUM62 --file pairs.fa` |
| Repeated substrings within one sequence | `./bin/lcs ACGTACGTTACGACGT` |

For long pairs, add `--linear` to limit memory use. For mixed lengths, `--linearabove 100000` selects linear space when either sequence reaches 100,000 letters. Try `--wfa` for closely related DNA. If the wavefront calculation exceeds its budget, the program switches to matrix alignment.

See the [command-line guide](docs/command-line.md) for input formats, restrictions and examples.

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

Run the tools from `bin/` or copy them to a directory on your `PATH`.

> [!TIP]
> On x86-64 Linux, a plain `make` already builds AVX2, SSE4.1 and SSE2 versions into one portable binary and picks the best one at startup. You only need `NATIVE=1` if you want AVX-512 on your own machine.

To update an existing checkout, run these commands.

```console
$ git pull
$ make
```

<details>
<summary>Platform &amp; dependency details</summary>

On x86-64 Linux the SIMD kernels use GCC/clang function multi-versioning (`target_clones` for `avx2`, `sse4.1`, `default`). GCC builds use 8-lane vectors across all three versions; clang uses 4-lane vectors when multi-versioning. `NATIVE=1` enables 16-lane AVX-512 where available. On Arm64 (including Apple silicon), NEON is used automatically.

Link the library with pthreads. The command-line tools also use zlib to read compressed input.

</details>

## Comparison with other exact aligners

The table shows median wall time across five seeds and peak resident memory on an AMD Ryzen 7 5700G running Linux. The tests used commit `31a7e3e`, GCC 13.3.0 with `-O3` and the portable build. Rows from `7fcfa91` are marked separately. The harness checked the optimal score for each pair. **1T** and **8T** mean one and eight threads.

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

### Long reads and batches

The later [benchmarks at `5029a91`](docs/performance.md#long-reads-and-batches) measured two different workloads on the same Linux host and an Apple M5 Pro.

| Workload | Ryzen 7 5700G | Apple M5 Pro |
|---|---:|---:|
| One 1 Mb DNA pair at 5% substitution, `--linear`, eight threads | 1.69 s | 0.77 s |
| 4,000 unrelated 150 bp pairs, `--scoreonly --file`, one thread | 16.1 ms | 17.9 ms |

These are the shortest times from three command-line runs. The second row measures the entire batch. See the [performance guide](docs/performance.md) for comparisons with BiWFA, ksw2, parasail, SSW and edlib. The choice of aligner depends on sequence similarity, scoring rules and whether you need traceback.

## Python

[`python/nucleics_align.py`](python/nucleics_align.py) wraps the compiled tools using only the Python 3.7+ standard library. Pass an iterable of pairs to process them in parallel and receive results in input order. A batch normally uses one tool process. If the input queue fills while the wrapper waits for a result, it can finish the current process and resume with the next pair.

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

Copy the whole `perl/` directory. Both wrappers use [Tool.pm](perl/NucleicsAlign/Tool.pm) to communicate with the binaries over pipes. Run `perl perl/test.pl` to test them.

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

Check constructors for `NULL` and alignment calls for `NA_OK`. If an alignment fails, read `na_aligner_last_error()` before you reuse the aligner. See the [C library guide](docs/library.md) and [complete examples](examples/README.md).

## Documentation

The [documentation index](docs/README.md) links to the [command-line reference](docs/command-line.md), [scoring guide](docs/scoring.md), [C API](docs/library.md), [algorithms](docs/algorithms.md) and [benchmarks](benchmarks/README.md).

Read the [manuscript](paper/manuscript.pdf) ([Markdown](paper/manuscript.md), [LaTeX](paper/manuscript.tex)) and the [supplementary proofs and results](paper/supplement.pdf).

## Citing, contributing & licence

- **Citing:** Use [`CITATION.cff`](CITATION.cff) (or GitHub's **Cite this repository** button), the [manuscript](paper/manuscript.pdf), and the original method papers in [docs/algorithms.md](docs/algorithms.md).
- **Contributing:** Open an issue or PR on [GitHub](https://github.com/DanielTillett/nucleics-align/issues); see [CONTRIBUTING.md](CONTRIBUTING.md) and [CHANGELOG.md](CHANGELOG.md).
- **Licence:** [BSD 3-Clause](LICENSE); see [NOTICE](NOTICE) for attribution to Isaac Turner's `seq-align` (Unlicense) and the NCBI BLAST matrices in `scoring/`.
