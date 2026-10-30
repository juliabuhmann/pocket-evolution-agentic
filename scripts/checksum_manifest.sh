#!/usr/bin/env bash
# Usage: scripts/checksum_manifest.sh <dir-or-file> <name>
# Writes data/checksums/<name>.sha256 (sha256sum format, sorted, paths relative to project root).
# Not yet independently verified beyond running it once per entry listed in DATA.md.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"; cd "$ROOT"
target="$1"; name="$2"; out="data/checksums/${name}.sha256"
mkdir -p data/checksums
find "$target" -type f -print0 | sort -z | xargs -0 -r sha256sum > "$out"
echo "$out: $(wc -l < "$out") files"
