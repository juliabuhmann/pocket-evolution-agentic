#!/usr/bin/env bash
# Build the Foldseek DB of atlas models + GPU-padded copy.
# Route: copy the proteome tars (data/derived/proteomes.tsv) to node-local disk, createdb directly from the tars
# (PDB members only; each tar has PDB + mmCIF of the same model), then createsubdb to atlas accessions
# (data/derived/atlas_acc.list; all fragments F1..Fn kept, entry names AF-<acc>-F<n>-model_v6).
# (createdb on the 456k extracted files on Lustre stalled in metadata calls, so the tar route is used.)
set -euo pipefail
cd "$(dirname "$0")/../.."
PROJ=$PWD
FS=${FOLDSEEK:-$PROJ/conda_envs/ancestra/bin/foldseek}
THREADS=${THREADS:-24}
TARDIR=${TARDIR:-${AFDB_V6_DIR:?set AFDB_V6_DIR to the AFDB v6 proteome tar directory (see config/paths.example.env)}}
LOCAL=${LOCAL:-/tmp/$(id -un)_fs}
OUT=data/foldseek/db
mkdir -p "$LOCAL/tars" "$OUT" logs/homology
cp "$FS" "$LOCAL/foldseek"; FSL=$LOCAL/foldseek
$FSL version > "$OUT/foldseek_version.txt"

tail -n +2 data/derived/proteomes.tsv | awk -F'\t' -v d="$TARDIR" '{print d"/"$1"_"$2"_"$3"_v6.tar"}' > "$LOCAL/tars.txt"
xargs -P 8 -I{} cp --update=none {} "$LOCAL/tars/" < "$LOCAL/tars.txt"

$FSL createdb $(sed "s#.*/#$LOCAL/tars/#" "$LOCAL/tars.txt") "$LOCAL/all" --file-include '\.pdb\.gz$' \
  --threads "$THREADS" > logs/homology/createdb.log 2>&1

# keys of atlas entries: lookup name AF-<acc>-F<n>-model_v6 with acc in atlas list
awk -F'\t' 'NR==FNR{a[$1]=1;next} {split($2,p,"-"); if (p[2] in a) print $1}' data/derived/atlas_acc.list "$LOCAL/all.lookup" > "$LOCAL/atlas.keys"
for s in "" _ss _ca _h; do
  $FSL createsubdb "$LOCAL/atlas.keys" "$LOCAL/all$s" "$OUT/atlas$s" --subdb-mode 0 >> logs/homology/createdb.log 2>&1
done
# createsubdb leaves atlas.lookup/.source as symlinks into $LOCAL: replace by real files.
# Lookup rebuilt from the header DB (key -> entry name), so it does not depend on all.lookup.
rm -f "$OUT/atlas.lookup" "$OUT/atlas.source"
cp "$LOCAL/all.source" "$OUT/atlas.source"
python3 - "$OUT/atlas_h" > "$OUT/atlas.lookup" <<'PYEOF'
import sys
p = sys.argv[1]
data = open(p, "rb").read()
for line in open(p + ".index"):
    key, off, ln = line.split("\t")
    off, ln = int(off), int(ln)
    name = data[off:off + ln].rstrip(b"\x00\n").decode().split()[0]
    print(f"{key}\t{name}\t0")
PYEOF
$FSL makepaddedseqdb "$OUT/atlas" "$OUT/atlas_pad" --threads "$THREADS" > logs/homology/makepadded.log 2>&1

cut -f2 "$OUT/atlas.lookup" | cut -d- -f2 | sort -u > data/foldseek/atlas_db_accessions.txt
wc -l "$LOCAL/all.lookup" "$OUT/atlas.lookup" data/foldseek/atlas_db_accessions.txt
