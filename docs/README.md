# Nucleics Align documentation

Start with the [README](../README.md) for build instructions and quick examples. Then read the guide that matches your task:

| Guide | Contents |
|---|---|
| [Command line tools](command-line.md) | `needleman_wunsch`, `smith_waterman`, and `lcs`: worked examples, batching, and every flag |
| [Choosing scores](scoring.md) | Affine gap penalties and default settings for DNA, RNA, and protein sequences |
| [Using the C library](library.md) | Public `na_*` C11/C++ API, methods, settings, tie-breaking rules, and error handling |
| [Performance](performance.md) | Benchmarks from 5 kb to 1 Mb (including `--wfa`), comparisons with other aligners, and optimization details |
| [Algorithms and references](algorithms.md) | Published methods implemented in Nucleics Align, with DOIs |
| [Examples](../examples/README.md) | Complete C and C++ programs that link `libalign.a` |
| [Benchmarks](../benchmarks/README.md) | Scripts that reproduce the timings on your machine |
| [Manuscript (PDF)](../paper/manuscript.pdf) | Full journal-style paper ([Markdown](../paper/manuscript.md), [LaTeX](../paper/manuscript.tex)) with correctness proofs and comparator benchmarks |

Read [CHANGELOG.md](../CHANGELOG.md) for the full list of changes since Isaac Turner's `seq-align`.
