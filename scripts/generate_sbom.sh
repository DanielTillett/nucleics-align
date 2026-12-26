#!/usr/bin/env bash
# Syft inventories the checkout. Add the CLI's system zlib from the build host.
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
if [[ $# == 0 ]]; then
    syft scan dir:. --exclude './.git/**' --exclude './build/**' --exclude './sbom.cdx.json' \
        -o "cyclonedx-json=$tmp/source.json"
    source_file=$tmp/source.json
elif [[ $# == 2 && $1 == --merge-from ]]; then
    source_file=$2
else
    echo "Usage: $0 [--merge-from syft.cdx.json]" >&2
    exit 2
fi
version=$(pkg-config --modversion zlib)
jq -e --arg version "$version" '
    if .bomFormat != "CycloneDX" then error("expected CycloneDX JSON") else . end |
    .components //= [] |
    if any(.components[]; .name == "zlib" and .version == $version) then .
    else .components += [{
        type: "library", name: "zlib", version: $version,
        purl: ("pkg:generic/zlib@" + ($version | @uri)),
        description: "System library used by the command line tools"
    }] end' "$source_file" > "$tmp/merged.json"
mv "$tmp/merged.json" sbom.cdx.json
