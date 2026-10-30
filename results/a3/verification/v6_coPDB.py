"""Verifier: fraction of nucleic_acid catalogue pairs whose two proteins co-occur in one PDB entry bound to nucleic acid
(BioLiP column 18 accessions + SIFTS chain mapping)."""
import gzip, os
from collections import defaultdict
import pandas as pd
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))  # project root; os.chdir(ROOT)
c = pd.read_csv("results/a3/catalogue_pairs_experimental.tsv", sep="\t")
accs = set(c.acc_a) | set(c.acc_b)
sifts = pd.read_csv("data/raw/sifts/pdb_chain_uniprot.tsv.gz", sep="\t", comment="#", dtype=str, usecols=[0, 1, 2])
sifts.columns = ["pdb", "chain", "acc"]; sifts = sifts[sifts.acc.isin(accs)]
chain2acc = defaultdict(set)
for r in sifts.itertuples():
    chain2acc[(r.pdb, r.chain)].add(r.acc)
pdbs = {"nucleic_acid": defaultdict(set)}
with gzip.open("data/raw/biolip/BioLiP.txt.gz", "rt") as f:
    for line in f:
        x = line.split("\t")
        if x[4] in ("rna", "dna"):
            for a in chain2acc.get((x[0], x[1]), set()) | ({x[17]} if x[17] in accs else set()):
                pdbs["nucleic_acid"][a].add(x[0])
n = c[c.ligand_class == "nucleic_acid"]
co = [len(pdbs["nucleic_acid"][a] & pdbs["nucleic_acid"][b]) > 0 for a, b in zip(n.acc_a, n.acc_b)]
print("nucleic_acid catalogue pairs", len(n), "co-occurring in >=1 PDB entry with nucleic acid:", sum(co))
