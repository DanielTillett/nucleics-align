# Nucleics Align documentation

[Build the tools and run your first alignment](../README.md#quick-start). Then choose a guide for your task.

| Task | Guide |
|---|---|
| Align whole sequences, compare overlaps or find local hits | [Command-line tools](command-line.md) |
| Read paired files or stream sequences through a pipe | [Files and batches](command-line.md#reading-files-and-batching) |
| Choose gap penalties or a protein matrix | [Scoring](scoring.md) |
| Use a wrapper | [Python](../README.md#python) or [Perl](../README.md#perl) |
| Link the library and handle errors | [C API](library.md) and [C and C++ examples](../examples/README.md) |
| Compare time and memory use | [Performance](performance.md) and [benchmark scripts](../benchmarks/README.md) |
| Check how the program selects an optimal alignment | [Algorithms and references](algorithms.md) and [tie-breaking rules](library.md#equal-scoring-alignments) |

## Research and release history

The [manuscript](../paper/manuscript.pdf) reports the v2.3.0 study and a separate follow-up at `5029a91`. The [supplement](../paper/supplement.pdf) contains the proofs and extended tables. Source files include the [Markdown manuscript](../paper/manuscript.md), [LaTeX manuscript](../paper/manuscript.tex) and [LaTeX supplement](../paper/supplement.tex).

See the [changelog](../CHANGELOG.md) for release notes and changes to output since Isaac Turner’s `seq-align`.
