# Contributing to Nucleics Align

Open an [issue](https://github.com/DanielTillett/nucleics-align/issues) for questions, bug reports or proposed changes. Discuss large changes before you start. Report [security issues privately](SECURITY.md).

## Preserve the output

Compare each optimisation with the previous build in the same mode. Scores and alignment strings must match byte for byte, including [how the program resolves ties](docs/library.md#equal-scoring-alignments). If a bug fix intentionally changes output, describe it under [Changes to output](CHANGELOG.md#changes-to-output).

## Building and testing

```console
$ git clone https://github.com/DanielTillett/nucleics-align
$ cd nucleics-align
$ make test                      # unit tests, then the command line fixtures
$ make SANITIZE=1 test           # with AddressSanitizer and UBSan
$ make LANES=16 test             # other SIMD widths (4, 8 or 16)
$ make NO_SIMD=1 test            # the scalar-only build
$ python3 -m unittest discover python
$ perl perl/test.pl
```

The C tests cover the library and public API. The [CLI tests](tests/cli/run.sh) compare output, errors and exit status with the expected fixtures. Batch cases run with one thread and four threads.

To reproduce a failure, set `NUCLEICS_ALIGN_TEST_SEED` to the seed printed by the test. Each test uses its name and the seed to generate its own data.

## Pull requests

- Add a test that fails without the change. Register C tests with `RUN()` in the relevant suite. Use [the API tests](tests/test_v2_api.c) for public calls or [CLI fixtures](tests/cli/cases) for command output.
- For performance changes, report the machine, build flags, thread count and best times from several runs of each build. Use the [benchmark scripts](benchmarks/README.md).
- Match the surrounding style and comment density. Check the licence of any third-party code and cite published methods in the [algorithm guide](docs/algorithms.md).

## Documentation

User documentation is in [README.md](README.md) and [`docs/`](docs). It is
written in Australian English, with dates as DD MMM YYYY (e.g. 21 Nov 2026).
