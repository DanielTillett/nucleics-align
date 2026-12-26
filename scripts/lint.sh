#!/usr/bin/env bash
# Pass Make variables to select a build, e.g. scripts/lint.sh NO_SIMD=1.
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
make CC=clang CXX=clang++ compile-db "$@"
jq -r '.[].file' build/compile_commands.json |
    xargs -n 1 -P "${JOBS:-4}" clang-tidy --quiet -p build --warnings-as-errors='*'
cppcheck -j "${JOBS:-4}" --project=build/compile_commands.json \
    --enable=warning,performance,portability --error-exitcode=1 --inline-suppr \
    --suppress=missingIncludeSystem --suppress=unmatchedSuppression -itests
