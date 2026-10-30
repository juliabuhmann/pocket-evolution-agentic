"""Exploratory (pre-design) look at the pocket kNN graph: how do top neighbours split by protein relationship?

Relationship of the query protein to the neighbour protein, coarse and annotation-based only (pre-Ancestra):
same_protein / same AFDB-Foldseek cluster / shared Pfam / no shared Pfam & different cluster ("unrelated-by-annotation").
Exploratory only: informs DESIGN.md, not a result.
"""
import os

import numpy as np
import pandas as pd

ROOT = os.path.join(os.path.dirname(__file__), "..")
SEED = 0
N_QUERY = 20000
RANKS = [1, 10, 50, 200]

meta = pd.read_parquet(f"{ROOT}/data/large/pocket_meta.parquet", columns=["accession", "taxid"])
idx = np.load(f"{ROOT}/data/large/knn_idx.npy", mmap_mode="r")
sim = np.load(f"{ROOT}/data/large/knn_sim.npy", mmap_mode="r")
ann = pd.read_parquet(f"{ROOT}/data/derived/uniprot_annot_atlas.parquet", columns=["Entry", "Pfam"]).set_index("Entry")
pfam = {a: frozenset(str(p).strip(";").split(";")) if isinstance(p, str) else frozenset() for a, p in ann.Pfam.items()}
cl = pd.read_csv(f"{ROOT}/data/derived/afdb_clusters_v6_atlas.tsv", sep="\t", header=None,
                 names=["rep", "member", "flag", "taxid"])
clus = dict(zip(cl.member, cl.rep))

acc = meta.accession.to_numpy()
tax = meta.taxid.to_numpy()
rng = np.random.default_rng(SEED)
q = rng.choice(len(acc), N_QUERY, replace=False)
rows = []
for r in q:
    a = acc[r]
    for rank, j in enumerate(idx[r], 1):
        b = acc[j]
        if a == b:
            rel = "same_protein"
        elif clus.get(a) is not None and clus.get(a) == clus.get(b):
            rel = "same_foldseek_cluster"
        elif pfam.get(a, frozenset()) & pfam.get(b, frozenset()):
            rel = "shared_pfam"
        elif not pfam.get(a) or not pfam.get(b):
            rel = "unannotated"
        else:
            rel = "no_shared_pfam"
        rows.append((rank, rel, tax[r] == tax[j], float(sim[r, rank - 1])))
df = pd.DataFrame(rows, columns=["rank", "rel", "same_taxon", "sim"])
for k in RANKS:
    sub = df[df["rank"] <= k]
    print(f"top-{k}:", (sub.rel.value_counts(normalize=True).round(3)).to_dict(),
          "same_taxon", round(sub.same_taxon.mean(), 3), "median sim", round(sub.sim.median(), 3))
print(df.groupby("rel").sim.describe().round(3))
