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

## Checks before a pull request

Run `make -j 3 WERROR=1 all test` to build the C library, commands, C and C++ examples and tests with warnings treated as errors. Use `DEBUG=1` for a debug build. To check just the library without zlib, run `make WERROR=1 src/libalign.a`.

The C++ examples use `STL_HARDENING=auto` by default. This selects extensive libc++ checks for debug builds and fast checks for release builds on macOS. Both modes enable assertions with libstdc++ on Linux. Override the setting with `fast`, `extensive` or `off`. It does not change the public C header.

- Run `pre-commit run --all-files` to check formatting, shell scripts and workflows. The hooks leave input and output fixtures untouched.
- Run `scripts/lint.sh` with Clang, clang-tidy 23.1.8, Cppcheck, Python 3 and jq installed. Repeat with `NO_SIMD=1`, `NATIVE=1` or a supported `LANES` value to check those paths. For an editor, `make CC=clang compile-db` writes `build/compile_commands.json`.
- Run `make CC=clang SANITIZE=thread test` for ThreadSanitizer. Run the address and undefined behaviour sanitisers separately with `SANITIZE=1`.
- On Linux, `scripts/check_c_abi.sh` compares the public `na_` interface in the last two commits using GCC and libabigail. Set `BASE_REF=master` to compare with `origin/master`. CI compares against the pull request base or the previous push.
- Run `scripts/generate_sbom.sh` with Syft, pkg-config and jq. CI keeps the CycloneDX inventory for 30 days. It records the build host’s zlib version. The benchmark scripts fetch comparison tools separately.

### Coverage

Use matching versions of Clang, llvm-profdata and llvm-cov. Start with a fresh profile directory so older runs do not contribute counts.

```sh
profiles=$(mktemp -d)
LLVM_PROFILE_FILE="$profiles/%m.profraw" make CC=clang COVERAGE=1 test
llvm-profdata merge -sparse "$profiles"/*.profraw -o "$profiles/run.profdata"
llvm-cov report bin/nucleics_align_tests -object bin/test_v2_api \
  -object bin/needleman_wunsch -object bin/smith_waterman -object bin/lcs \
  -instr-profile="$profiles/run.profdata" src/cli src/lib
```

Replace `report` with `show -show-branches=count` to see which branches the tests missed.

## Pull requests

- Add a test that fails without the change. Register C tests with `RUN()` in the relevant suite. Use [the API tests](tests/test_v2_api.c) for public calls or [CLI fixtures](tests/cli/cases) for command output.
- For performance changes, report the machine, build flags, thread count and best times from several runs of each build. Use the [benchmark scripts](benchmarks/README.md).
- Match the surrounding style and comment density. Check the licence of any third-party code and cite published methods in the [algorithm guide](docs/algorithms.md).

## Documentation

User documentation is in [README.md](README.md) and [`docs/`](docs). It is
written in Australian English, with dates as DD MMM YYYY (e.g. 21 Nov 2026).
