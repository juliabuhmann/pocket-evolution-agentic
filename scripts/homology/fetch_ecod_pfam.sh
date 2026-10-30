#!/usr/bin/env bash
# Fetch homology reference tables used by build_homology_labels.py:
#  - Pfam-A.clans.tsv.gz (Pfam family -> clan) from the InterPro/Pfam FTP (current_release; version from relnotes)
#  - ECOD classification of the AFDB 48 model-organism proteomes (DPAM v5; Schaeffer et al.),
#    Zenodo record ZENODO_ECOD below (linked from prodata.swmed.edu/ecod/af2/)
# Writes into data/raw/pfam and data/raw/ecod_af2; appends sha256 to data/raw/sha256_static.txt.
set -euo pipefail
cd "$(dirname "$0")/../.."

PFAM_BASE=https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release
ZENODO_ECOD=23577761
ECOD_FILES=(README.md readme.txt MANIFEST.tsv ecod_af2.proteomes.tsv ecod_af2.domains.tsv af2_all.dpam_v5.domains.txt ecod.af2.names.txt)

mkdir -p data/raw/pfam data/raw/ecod_af2
curl -sSfL -o data/raw/pfam/Pfam-A.clans.tsv.gz "$PFAM_BASE/Pfam-A.clans.tsv.gz"
curl -sSfL -o data/raw/pfam/relnotes.txt "$PFAM_BASE/relnotes.txt"
curl -sSfL "https://zenodo.org/api/records/$ZENODO_ECOD" -o data/raw/ecod_af2/zenodo_record.json
for f in "${ECOD_FILES[@]}"; do
  curl -sSfL -o "data/raw/ecod_af2/$f" "https://zenodo.org/records/$ZENODO_ECOD/files/$f?download=1"
done
# verify ECOD md5 against Zenodo metadata
python3 - <<'EOF'
import json, hashlib
r = json.load(open("data/raw/ecod_af2/zenodo_record.json"))
for f in r["files"]:
    p = f"data/raw/ecod_af2/{f['key']}"
    try:
        h = hashlib.md5(open(p, "rb").read()).hexdigest()
    except FileNotFoundError:
        continue
    exp = f["checksum"].split(":")[1]
    print(f["key"], "md5 OK" if h == exp else f"md5 MISMATCH {h} != {exp}")
EOF
sha256sum data/raw/pfam/Pfam-A.clans.tsv.gz data/raw/ecod_af2/ecod_af2.domains.tsv data/raw/ecod_af2/af2_all.dpam_v5.domains.txt >> data/raw/sha256_static.txt
grep -m3 -i -E 'release|version' data/raw/pfam/relnotes.txt || true
