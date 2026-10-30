"""A3X step 1 (EXPLORATORY, post hoc; not pre-registered): small-molecule experimental catalogue site pairs with the
A3 lineage-merged ("conservative") event id, recomputed with the same union-find rule as scripts/a3/08_summary.py
(pocket cluster merged with its Ancestra root family). CPU only (A2 classifier load, no fingerprints).
Input : data/large/a3/catalogue_exp_io.parquet (written by scripts/a3/05_independent_origin.py)
Output: data/large/a3x/pairs.parquet
Status: first attempt, not verified.
"""
import importlib.util
import os
import sys

os.environ["CUDA_VISIBLE_DEVICES"] = ""  # no GPU needed
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "a3"))
from common_a3 import A2, LARGE, P  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

spec = importlib.util.spec_from_file_location("a3_summary", os.path.join(HERE, "..", "a3", "08_summary.py"))
S8 = importlib.util.module_from_spec(spec); spec.loader.exec_module(S8)  # reuse UF (union-find) class

OUT = P("data", "large", "a3x")
os.makedirs(OUT, exist_ok=True)


def main():
    S = A2.Sites(A2.load_classifier())
    fam, clu = S.root_family, np.asarray(S.cluster_names)[S.cluster]
    cat = pd.read_parquet(f"{LARGE}/catalogue_exp_io.parquet")
    uf = S8.UF()  # union over the FULL experimental catalogue, as in 08_summary.conservative()
    for r in np.unique(np.r_[cat.row_a, cat.row_b]):
        uf.union(clu[r], f"F{fam[r]}")
    ca = cat.row_a.map(lambda r: uf.find(clu[r])); cb = cat.row_b.map(lambda r: uf.find(clu[r]))
    cat["event_conservative"] = np.minimum(ca, cb) + "|" + np.maximum(ca, cb) + "|" + cat.ligand_class
    sm = cat[~cat.macromolecular].reset_index(drop=True)
    print("small-molecule site pairs", len(sm), "events", sm.event.nunique(),
          "conservative", sm.event_conservative.nunique(),
          "IO conservative", int(sm.groupby("event_conservative").io_both.any().sum()))
    sm.to_parquet(f"{OUT}/pairs.parquet", index=False)


if __name__ == "__main__":
    main()
