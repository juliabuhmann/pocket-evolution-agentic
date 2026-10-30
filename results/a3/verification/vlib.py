import numpy as np, pandas as pd


def strata(S):
    v = S.site_volume_A3.to_numpy(); b = S.rep_burrow_score.to_numpy()
    vq = pd.qcut(pd.Series(v).rank(method="first"), 5, labels=False).to_numpy()
    bt = pd.qcut(pd.Series(b).rank(method="first"), 3, labels=False).to_numpy()
    return vq, bt


def pair_cell(vq, bt, a, b):
    lo, hi = np.minimum(vq[a], vq[b]), np.maximum(vq[a], vq[b])
    vcell = lo * 5 + hi
    lo2, hi2 = np.minimum(bt[a], bt[b]), np.maximum(bt[a], bt[b])
    return vcell * 9 + lo2 * 3 + hi2


def share(Bm, a, b, chunk=4_000_000):
    out = np.empty(len(a), bool)
    for k in range(0, len(a), chunk):
        out[k:k+chunk] = (Bm[a[k:k+chunk]] & Bm[b[k:k+chunk]]).any(1)
    return out


def mh(expo, outc, cell, w=None):
    ncell = cell.max() + 1
    w = np.ones(len(expo)) if w is None else w
    A = np.bincount(cell, w * (expo & outc), ncell); Bc = np.bincount(cell, w * (expo & ~outc), ncell)
    Cc = np.bincount(cell, w * (~expo & outc), ncell); D = np.bincount(cell, w * (~expo & ~outc), ncell)
    N = A + Bc + Cc + D; ok = N > 0
    num = (A * D / np.where(ok, N, 1)).sum(); den = (Bc * Cc / np.where(ok, N, 1)).sum()
    crude = (A.sum() * D.sum()) / (Bc.sum() * Cc.sum())
    exp_strat = ((A + Bc) * (A + Cc) / np.where(ok, N, 1)).sum()
    exp_crude = (A.sum() + Bc.sum()) * (A.sum() + Cc.sum()) / N.sum()
    return dict(MH=num / den, crude=crude, pairs=int(N.sum()), exposed=int((A + Bc).sum()),
                exp_same=int(A.sum()), expected_strat=exp_strat, expected_crude=exp_crude)
