#!/usr/bin/env bash
# Compare the public C API in two isolated Linux builds.
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
base=HEAD~1
if [[ -n ${BASE_REF:-} ]]; then
    base="origin/$BASE_REF"
elif [[ ${BEFORE_SHA:-} =~ ^[a-f0-9]{40}$ && ! $BEFORE_SHA =~ ^0+$ ]]; then
    base=$BEFORE_SHA
fi
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
map=$PWD/abi/libalign.ver

build_abi() (
    revision=$(git rev-parse --verify --end-of-options "$1^{commit}")
    echo "Checking $revision"
    mkdir "$tmp/$2"
    git archive "$revision" | tar -x -C "$tmp/$2"
    cd "$tmp/$2"
    make -j2 CC=gcc DEBUG=1 src/libalign.a
    gcc -shared -Wl,--version-script="$map" -Wl,--whole-archive src/libalign.a \
        -Wl,--no-whole-archive -pthread -o libalign.so
    nm -D --defined-only libalign.so | awk '
        $3 !~ /^na_/ {print "Unexpected export", $3; bad=1}
        END {exit (bad || !NR)}'
    abidw --no-corpus-path --out-file "$tmp/$2.xml" libalign.so
)

build_abi "$base" base
build_abi HEAD head
rc=0
abidiff --no-added-syms "$tmp/base.xml" "$tmp/head.xml" || rc=$?
# Bits 1 and 2 indicate tool errors, bit 8 an incompatible change.
exit "$((rc & 11))"
