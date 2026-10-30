#!/usr/bin/env bash
# Download a pinned monthly NCBI taxonomy dump (nodes.dmp, names.dmp, merged.dmp) for the Ancestra guide tree.
# The atlas copy ($ATLAS_DIR/ncbi) only has rankedlineage.dmp + merged.dmp,
# which lack the parent links / unranked clades that ancestra.speciestree needs.
# The live taxdump.tar.gz changes daily, so we use the monthly archive (pinned by TAXDUMP_VERSION).
# Records URL + md5 in OUTDIR/SOURCE.tsv (copy into DATA.md).
#   bash scripts/fetch_taxdump.sh [OUTDIR=data/raw/ncbi_taxdump]
set -euo pipefail
cd "$(dirname "$0")/.."
TAXDUMP_VERSION="${TAXDUMP_VERSION:-2026-10-01}"
URL=https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump_archive/taxdmp_${TAXDUMP_VERSION}.zip
OUT="${1:-data/raw/ncbi_taxdump}"
mkdir -p "$OUT"
curl -sSf -o "$OUT/taxdmp.zip" "$URL"
( cd "$OUT" && python3 -c "import zipfile; zipfile.ZipFile('taxdmp.zip').extractall('.', ['nodes.dmp','names.dmp','merged.dmp'])" )
printf 'url\t%s\nmd5\t%s\n' "$URL" "$(md5sum "$OUT/taxdmp.zip" | cut -d' ' -f1)" > "$OUT/SOURCE.tsv"
cat "$OUT/SOURCE.tsv"
