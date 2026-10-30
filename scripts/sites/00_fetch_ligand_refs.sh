#!/usr/bin/env bash
# Fetch reference files for ligand labelling (resumable). Checksums -> data/raw/sha256_ligand_refs.txt
#  - BioLiP artifact ligand list (crystallisation additives / buffers that BioLiP itself treats as
#    biologically irrelevant; Yang et al. NAR 2013; Zhang et al. NAR 2024 BioLiP2), zhanggroup.org/BioLiP/ligand_list
#  - ChEBI flat files (names, compounds, database_accession incl. PDBeChem/CCD xrefs, relation = ontology edges)
set -euo pipefail
cd "$(dirname "$0")/../.."
R=data/raw
dl() { mkdir -p "$(dirname "$1")"; [ -s "$1" ] || curl -sS -L --fail --retry 5 -o "$1" "$2"; }
dl $R/biolip/ligand_list_artifacts.tsv https://zhanggroup.org/BioLiP/ligand_list
C=https://ftp.ebi.ac.uk/pub/databases/chebi/flat_files
for f in compounds names database_accession relation relation_type source secondary_ids chemical_data; do dl $R/chebi/$f.tsv.gz $C/$f.tsv.gz; done
dl $R/chebi/README $C/README
date -u +"fetched %Y-%m-%dT%H:%MZ" > $R/chebi/FETCHED.txt
sha256sum $R/biolip/ligand_list_artifacts.tsv $R/chebi/*.tsv.gz > $R/sha256_ligand_refs.txt
echo done
