#!/usr/bin/env bash
# Fetch static annotation resources (resumable). URLs are listed here; checksums go to data/raw/sha256_static.txt.
set -euo pipefail
cd "$(dirname "$0")/.."
R=data/raw
dl() { # dest url
  mkdir -p "$(dirname "$1")"; [ -s "$1" ] || curl -sS -L --fail -C - --retry 5 -o "$1" "$2"; }
# AFDB/Foldseek clusters v6 (Barrio-Hernandez 2023; CC BY 4.0)
S3=https://steineggerlab.s3.amazonaws.com/afdb-cluster/v6
dl $R/afdb_clusters_v6/1-AFDBClusters-repId_entryId_cluFlag_taxId.tsv.gz $S3/1-AFDBClusters-repId_entryId_cluFlag_taxId.tsv.gz
dl $R/afdb_clusters_v6/2-repId_isDark_nMem_repLen_avgLen_repPlddt_avgPlddt_LCAtaxId.tsv.gz $S3/2-repId_isDark_nMem_repLen_avgLen_repPlddt_avgPlddt_LCAtaxId.tsv.gz
# SIFTS PDB<->UniProt (EBI, CC0)
SF=https://ftp.ebi.ac.uk/pub/databases/msd/sifts/flatfiles/tsv
dl $R/sifts/uniprot_pdb.tsv.gz $SF/uniprot_pdb.tsv.gz
dl $R/sifts/pdb_chain_uniprot.tsv.gz $SF/pdb_chain_uniprot.tsv.gz
# BioLiP2 (Zhang lab; free for academic use, no explicit license text found)
dl $R/biolip/BioLiP.txt.gz https://zhanggroup.org/BioLiP/download/BioLiP.txt.gz
dl $R/biolip/readme.txt https://zhanggroup.org/BioLiP/download/readme.txt
# M-CSA (EBI, CC BY 4.0): API dump of all entries (paginated, 100/page)
mkdir -p $R/mcsa
[ -s $R/mcsa/entries.json ] || python scripts/02b_fetch_mcsa.py
[ -s $R/mcsa/curated_data.csv ] || curl -sS -L --fail https://www.ebi.ac.uk/thornton-srv/m-csa/media/flat_files/curated_data.csv -o $R/mcsa/curated_data.csv
# OMA browser flat files (CC BY 4.0)
O=https://omabrowser.org/All
dl $R/oma/oma-species.txt $O/oma-species.txt
dl $R/oma/oma-uniprot.txt.gz $O/oma-uniprot.txt.gz
dl $R/oma/oma-groups.txt.gz $O/oma-groups.txt.gz
# TED: see scripts/04_fetch_ted.sh (streamed + filtered, not stored in full)
(find $R -type f \( -name '*.gz' -o -name '*.json' -o -name '*.csv' -o -name '*.txt' \) ! -path '*/uniprot/*' | sort | xargs sha256sum) > $R/sha256_static.txt
echo done
