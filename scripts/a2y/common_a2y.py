"""Shared helpers for A2Y (EXPLORATORY, post hoc, reviewer-requested: R3 external PI, analysis "E6").

Reuses the A1 alignment / site-mapping functions (scripts/a1/a1_core.py, imported unchanged) and the A2 NN table
(data/large/a2/fallback/nn_pairs.npz written by scripts/a2/04_nn_view.py: q1/b1 = query / top-1 cross-protein
neighbour site indices in data/derived/sites.parquet row order, c1 = class code, cos1 = fp32 cosine).
Status: first attempt; not independently verified.
"""
import os
import sys

import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
P = lambda *a: os.path.join(ROOT, *a)  # noqa: E731
sys.path.insert(0, P("scripts", "a1"))
from a1_core import (PREREG, SITE_EQUIV_JACCARD, align, aln_to_map, best_match, identity,  # noqa: E402,F401
                     jaccard, map_site)
from run_a1 import FASTA_DIR, SHIFT_K, read_fasta_dir  # noqa: E402,F401  (A1 FASTA reader, k = 20)

RES = P("results", "a2y")
os.makedirs(RES, exist_ok=True)
NN_PAIRS = P("data", "large", "a2", "fallback", "nn_pairs.npz")
NN_COMPOSITION = P("results", "a2", "nn_composition.tsv")  # A2 NN shares (view top1_raw)
SEED = 0  # PREREG: seed 0 for every primary sample
N_BOOT = int(str(PREREG["BOOTSTRAP"]).split()[0].replace(",", ""))  # 1000
N_PROC = 30  # <= 32 CPU processes (task constraint)
# class codes as in scripts/orthology/classify.CLASS_NAMES (copied order checked against nn_composition.tsv below)
CLASS_NAMES = ["same_protein", "ortholog", "paralog_same_species", "paralog_between_species", "remote_homolog",
               "same_fold_unclear", "unrelated", "undetermined"]
HOMOLOG_CLASSES = ["ortholog", "paralog_same_species", "paralog_between_species", "remote_homolog"]


def load_sites():
    s = pd.read_parquet(P("data", "derived", "sites.parquet"), columns=["site_id", "accession", "residues"])
    ht = pd.read_parquet(P("data", "derived", "hog_table.parquet"), columns=["accession", "root_family"])
    fam = s.accession.map(dict(zip(ht.accession, ht.root_family)))
    # proteins without an Ancestra root family -> singleton cluster per protein
    s["cluster"] = np.where(fam.notna(), "F" + fam.astype("Int64").astype(str), "P" + s.accession)
    return s


def boot_rates(df, ok_col, group_col, n_boot=N_BOOT, seed=SEED):
    """Rate per group with cluster bootstrap (clusters = df.cluster, resampled jointly across groups).
    Returns (table, boot matrix [n_boot x groups], groups)."""
    cl = pd.Index(np.unique(df.cluster))
    groups = list(pd.unique(df[group_col]))
    ci = cl.get_indexer(df.cluster); gi = pd.Index(groups).get_indexer(df[group_col])
    K = np.zeros((len(cl), len(groups))); N = np.zeros_like(K)
    np.add.at(K, (ci, gi), df[ok_col].to_numpy(float)); np.add.at(N, (ci, gi), 1.0)
    rng = np.random.default_rng(seed)
    W = np.stack([np.bincount(rng.integers(0, len(cl), len(cl)), minlength=len(cl)) for _ in range(n_boot)])
    B = (W @ K) / np.maximum(W @ N, 1)
    pt = K.sum(0) / N.sum(0)
    tab = pd.DataFrame({group_col: groups, "n": N.sum(0).astype(int), "rate": pt,
                        "lo": np.percentile(B, 2.5, 0), "hi": np.percentile(B, 97.5, 0),
                        "n_clusters": (N > 0).sum(0)})
    return tab, B, groups
