# Examples

Run `make` from the repository root to build the C and C++ examples. Each program takes two sequences as arguments.

| File | Shows |
|---|---|
| [`nw_example.c`](nw_example.c) | Global alignment (Needleman-Wunsch) with free start and end gaps and custom substitution scores |
| [`sw_example.c`](sw_example.c) | Local alignments (Smith-Waterman) with custom substitution scores, fetching hits best first |
| [`nw_example.cpp`](nw_example.cpp) | Global alignment from C++, case sensitive, reporting errors with `na_strerror()` |
| [`sw_example.cpp`](sw_example.cpp) | Local alignments from C++, case sensitive, fetching hits best first |

```console
$ ./examples/nw_example ACGTTGCA ACGTGCA
$ ./examples/sw_example ttacgtacgtaa acgtacgt
$ ./examples/nw_cpp ACGTTGCA ACGTGCA
$ ./examples/sw_cpp ttacgtacgtaa acgtacgt
```

The [library guide](../docs/library.md) describes the API, settings and
error handling. Python and Perl examples are in [`python/`](../python) and
[`perl/`](../perl).

Originally written by Isaac Turner <turner.isaac@gmail.com>.
