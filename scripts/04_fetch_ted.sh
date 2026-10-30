#!/usr/bin/env bash
# Stream TED's full per-domain table (Zenodo 13908086, 19.9 GB, CATH labels; AFDB v4 accessions) and keep only
# rows whose UniProt accession is in the atlas (data/derived/atlas_accessions.tsv). Only the filtered subset is stored.
# Columns (per TED API): ted_id md5 consensus_level chopping nres_domain num_segments plddt n_hst n_helix n_strand n_hs n_turn
#   proteome_id cath_label cath_level cath_method packing_density norm_rg tax_common tax_sci tax_lineage
set -euo pipefail
cd "$(dirname "$0")/.."
Z=https://zenodo.org/api/records/13908086/files/ted_365m.domain_summary.cath.globularity.taxid.tsv.gz/content
mkdir -p data/raw/ted
tail -n +2 data/derived/atlas_accessions.tsv | cut -f1 > data/derived/atlas_acc.list
curl -sSL --fail --retry 5 "$Z" | gzip -dc | awk -F'\t' 'NR==FNR{a[$1]=1;next}{split($1,p,"-"); if(p[2] in a) print}' data/derived/atlas_acc.list - | gzip > data/raw/ted/ted_atlas_subset.tsv.gz.part
mv data/raw/ted/ted_atlas_subset.tsv.gz.part data/raw/ted/ted_atlas_subset.tsv.gz
sha256sum data/raw/ted/ted_atlas_subset.tsv.gz > data/raw/ted/sha256.txt
echo done
