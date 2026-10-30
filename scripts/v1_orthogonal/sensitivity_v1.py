"""V1 EXPLORATORY size sensitivity (added after seeing the V1 results; NOT part of the frozen Addendum B tests).

Status: first attempt, not independently verified.
Concern: the random comparator is matched on site-volume quintile only; top-1 NN pockets have residue counts closer to
the query's than random sites do, and S_sup is normalised by the LARGER pocket, so part of S_NN > S_RAND could be a
size-match effect; plus residue-type effects. Checks on results/v1_orthogonal/pairs.tsv.gz:
  (a) S_sup re-normalised by the SMALLER pocket (S_min = S_sup * max(n) / min(n)): removes the size-mismatch penalty;
  (b) V1a/V1b restricted to queries whose NN and RAND (resp. ORTH and NN) residue-count ratios to the query both
      exceed SIZE_RATIO_MIN.
  (c) V1b by query-ortholog sequence-identity bin (A2Y ident): the typed side-chain term rewards conserved residue
      identity, which favours close orthologs;
  (d) untyped geometry-only S_sup (all side-chain pseudo-atoms given one type) re-scored for all pairs (pockets from
      data/large/v1/pockets.pkl written by run_v1.py), V1a/V1b recomputed.
Outputs: results/v1_orthogonal/sensitivity_size.tsv, sensitivity_identity.tsv, sensitivity_untyped.tsv
Run: .venv/bin/python scripts/v1_orthogonal/sensitivity_v1.py
"""
import os
import pickle
import sys
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy.stats import binomtest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
OUT = os.path.join(ROOT, "results", "v1_orthogonal")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pocketsim as ps  # noqa: E402

LARGE = os.path.join(ROOT, "data", "large", "v1")
SEED = 0
N_PROC = 30
SIZE_RATIO_MIN = 0.8  # chosen a priori for this check as "near-equal size"; exploratory


def ratio(q, x):
    return np.minimum(q, x) / np.maximum(np.maximum(q, x), 1)


_POCK = {}


def _untyped(pair):
    A, B = _POCK.get(pair[0]), _POCK.get(pair[1])
    if A is None or B is None:
        return np.nan
    z = lambda X: {**X, "t": np.zeros_like(X["t"])}  # noqa: E731
    return ps.s_sup(z(A), z(B), SEED)


def _init(p):
    global _POCK
    _POCK = p


def v1ab(g, sc):
    nn, rd, orr = g[f"{sc}_NN"], g[f"{sc}_RAND"], g[f"{sc}_ORTH"]
    va = nn.notna() & rd.notna(); vb = nn.notna() & orr.notna()
    pos, neg = int((nn[va] > rd[va]).sum()), int((nn[va] < rd[va]).sum())
    ci = binomtest(pos, max(pos + neg, 1), 0.5).proportion_ci(0.95, "exact")
    return dict(V1a_n=int(va.sum()), V1a_P=pos / max(pos + neg, 1), V1a_CI_lo=ci.low, V1a_CI_hi=ci.high,
                V1b_n=int(vb.sum()), V1b_frac=float((orr[vb] > nn[vb]).mean()),
                median_NN=nn.median(), median_ORTH=orr.median(), median_RAND=rd.median())


def main():
    d = pd.read_csv(os.path.join(OUT, "pairs.tsv.gz"), sep="\t")
    for c in ["NN", "ORTH", "RAND"]:
        d[f"ratio_{c}"] = ratio(d.nres_Q, d[f"nres_{c}"])
        d[f"S_min_{c}"] = d[f"S_sup_{c}"] / d[f"ratio_{c}"].replace(0, np.nan)
    rows = []
    for st, g in d.groupby("set", sort=False):
        for variant, sc, ma, mb in [("S_sup all", "S_sup", None, None), ("S_min all", "S_min", None, None),
                                    (f"S_sup size ratio>={SIZE_RATIO_MIN}", "S_sup", SIZE_RATIO_MIN, SIZE_RATIO_MIN)]:
            nn, rd, orr = g[f"{sc}_NN"], g[f"{sc}_RAND"], g[f"{sc}_ORTH"]
            va = nn.notna() & rd.notna(); vb = nn.notna() & orr.notna()
            if ma is not None:
                va &= (g.ratio_NN >= ma) & (g.ratio_RAND >= ma)
                vb &= (g.ratio_NN >= mb) & (g.ratio_ORTH >= mb)
            pos, neg = int((nn[va] > rd[va]).sum()), int((nn[va] < rd[va]).sum())
            ci = binomtest(pos, max(pos + neg, 1), 0.5).proportion_ci(0.95, "exact")
            rows.append(dict(set=st, variant=variant, V1a_n=int(va.sum()), V1a_P=pos / max(pos + neg, 1),
                             V1a_CI_lo=ci.low, V1a_CI_hi=ci.high, V1b_n=int(vb.sum()),
                             V1b_frac=float((orr[vb] > nn[vb]).mean()),
                             median_ratio_NN=g.ratio_NN.median(), median_ratio_ORTH=g.ratio_ORTH.median(),
                             median_ratio_RAND=g.ratio_RAND.median()))
    t = pd.DataFrame(rows)
    t.to_csv(os.path.join(OUT, "sensitivity_size.tsv"), sep="\t", index=False, float_format="%.4g")
    print(t.to_string())
    # (c) identity bins
    rows = []
    for (st, b), g in d.groupby(["set", pd.cut(d.ident, [0, .3, .5, .7, .9, 1.0001], right=False)], observed=True):
        rows.append(dict(set=st, ident_bin=str(b), n=len(g), **v1ab(g, "S_sup")))
    t = pd.DataFrame(rows)
    t.to_csv(os.path.join(OUT, "sensitivity_identity.tsv"), sep="\t", index=False, float_format="%.4g")
    print(t.to_string())
    # (d) untyped geometry-only score
    pockets = pickle.load(open(os.path.join(LARGE, "pockets.pkl"), "rb"))
    cols = {"NN": "top1_site", "ORTH": "t_site", "RAND": "rand_site"}
    pairs = sorted({(int(a), int(b)) for c in cols.values() for a, b in zip(d.q_site, d[c]) if b >= 0})
    with Pool(N_PROC, initializer=_init, initargs=(pockets,)) as pool:
        res = dict(zip(pairs, pool.map(_untyped, pairs, chunksize=8)))
    for c, col in cols.items():
        d[f"S_geo_{c}"] = [res.get((int(a), int(b)), np.nan) for a, b in zip(d.q_site, d[col])]
    rows = [dict(set=st, score="S_geo (untyped S_sup)", **v1ab(g, "S_geo")) for st, g in d.groupby("set", sort=False)]
    t = pd.DataFrame(rows)
    t.to_csv(os.path.join(OUT, "sensitivity_untyped.tsv"), sep="\t", index=False, float_format="%.4g")
    print(t.to_string())


if __name__ == "__main__":
    main()
