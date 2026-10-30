#!/usr/bin/env bash
# Clone the tool repositories at the pinned commits recorded in DATA.md.
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p repos
declare -A PIN=(
  [zoidpuff/burrow]=b2da7abfbbc56d4be4850dfd44e02e55c7b5a648
  [zoidpuff/pocketcompare]=efcdf3ebb47bd8e9b8fe431aad51d41d466f4b76
  [zoidpuff/pocketcompare-agents]=dcf184e5a6bf551c13c518a02f87014508cbaad5
  [evocellnet/ancestra-mvp-ai]=ffb0bbef28bc31d05755264bbe0094e4c0d4a5fa
)
for r in "${!PIN[@]}"; do
  d=repos/$(basename "$r")
  [ -d "$d" ] || git clone -q "https://github.com/$r" "$d"
  git -C "$d" checkout -q "${PIN[$r]}"
done
