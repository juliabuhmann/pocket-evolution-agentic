"""V3 (PREREG Addendum C, exploratory): re-ranking logic, kept separate so it can be toy-tested.

Status: first attempt, not independently verified.
"""
import numpy as np
import pandas as pd


def rerank_top1(scores, fp_rank):
    """Index of the S-top-1 candidate.
    scores: S per candidate (NaN = pocket unavailable, never chosen); fp_rank: 1-based fingerprint rank.
    Ties in S are broken by the better (smaller) fingerprint rank. Returns -1 if no candidate has a score."""
    s = np.asarray(scores, float); r = np.asarray(fp_rank)
    ok = ~np.isnan(s)
    if not ok.any():
        return -1
    idx = np.nonzero(ok)[0]
    o = np.lexsort((r[idx], -s[idx]))  # primary: S descending; secondary: fingerprint rank ascending
    return int(idx[o[0]])


def cluster_boot_shares(cls, cluster, classes, n_boot, seed):
    """Share of each class among queries (one label per query) with cluster bootstrap 95 % CI.
    Returns DataFrame(cls, share, lo, hi, n) and the bootstrap matrix [n_boot, classes]."""
    cl = pd.factorize(np.asarray(cluster))[0]
    ci = pd.Index(classes).get_indexer(np.asarray(cls))
    assert (ci >= 0).all()
    K = np.zeros((cl.max() + 1, len(classes)))
    np.add.at(K, (cl, ci), 1.0)
    N = K.sum(1)
    rng = np.random.default_rng(seed)
    W = np.stack([np.bincount(rng.integers(0, len(N), len(N)), minlength=len(N)) for _ in range(n_boot)])
    B = (W @ K) / np.maximum(W @ N, 1)[:, None]
    pt = K.sum(0) / N.sum()
    tab = pd.DataFrame({"cls": classes, "share": pt, "lo": np.percentile(B, 2.5, 0), "hi": np.percentile(B, 97.5, 0),
                        "n": K.sum(0).astype(int)})
    return tab, B, cl


def cluster_boot_mean(x, cluster, n_boot, seed):
    """Mean of x over queries with cluster bootstrap 95 % CI (same resampling scheme)."""
    x = np.asarray(x, float); cl = pd.factorize(np.asarray(cluster))[0]
    S = np.bincount(cl, x); N = np.bincount(cl).astype(float)
    rng = np.random.default_rng(seed)
    W = np.stack([np.bincount(rng.integers(0, len(N), len(N)), minlength=len(N)) for _ in range(n_boot)])
    B = (W @ S) / np.maximum(W @ N, 1)
    return float(x.mean()), float(np.percentile(B, 2.5)), float(np.percentile(B, 97.5))
