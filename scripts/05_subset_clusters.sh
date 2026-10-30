#!/usr/bin/env bash
# Subset AFDB clusters v6 (repId entryId cluFlag taxId) to atlas accessions.
cd "$(dirname "$0")/.."
zcat data/raw/afdb_clusters_v6/1-AFDBClusters-repId_entryId_cluFlag_taxId.tsv.gz | awk -F'\t' 'NR==FNR{a[$1]=1;next} ($2 in a)' data/derived/atlas_acc.list - > data/derived/afdb_clusters_v6_atlas.tsv
