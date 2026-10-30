"""V2 rarefaction helpers (PREREG Addendum B, V2): proteome-subset sampling and in-subset top-1 neighbour selection.

Pure numpy functions, tested on toy data in tests/test_v2lib.py. First attempt, not independently verified.
"""
from __future__ import annotations

import numpy as np


def sample_subsets(n_proteomes, k, n_subsets, rng, prot_domain=None, min_per_domain=None, max_tries=100_000):
    """Draw n_subsets random k-subsets of proteome indices 0..n_proteomes-1 (each sorted, without replacement).

    k == n_proteomes -> a single full set (PREREG: k=46 is a single full set).
    Constrained variant (prot_domain and min_per_domain given): rejection sampling until each domain d has
    >= min_per_domain members if d has >= min_per_domain proteomes in total ("where possible": a domain with
    fewer proteomes carries no requirement and is sampled freely). If the requirement cannot be met with k proteomes
    at all, raises ValueError.
    """
    if k >= n_proteomes:
        return [np.arange(n_proteomes)]
    out = []
    if prot_domain is not None:
        doms, cnt = np.unique(prot_domain, return_counts=True)
        need = np.where(cnt >= min_per_domain, min_per_domain, 0)
        if need.sum() > k:
            raise ValueError(f"k={k} cannot satisfy per-domain minimum {need.tolist()}")
    for _ in range(n_subsets):
        for _t in range(max_tries):
            s = np.sort(rng.choice(n_proteomes, k, replace=False))
            if prot_domain is None:
                break
            have = np.array([(prot_domain[s] == d).sum() for d in doms])
            if (have >= need).all():
                break
        else:
            raise RuntimeError("rejection sampling failed")
        out.append(s)
    return out


def first_in_subset(nbr, site_prot, in_subset):
    """In-subset top-1 neighbour per query.

    nbr: [n_sites, K] neighbour site indices in kNN order (cross-protein, distinct; -1 = padding).
    site_prot: [n_sites] proteome index of each site. in_subset: bool [n_proteomes].
    Returns (queries, pos, has): queries = site indices whose own proteome is in the subset; pos[i] = column of
    the first neighbour of queries[i] whose proteome is in the subset (-1 if none in the K-list); has = pos >= 0.
    """
    queries = np.nonzero(in_subset[site_prot])[0]
    nb = nbr[queries]
    ok = (nb >= 0) & in_subset[site_prot[np.maximum(nb, 0)]]
    has = ok.any(1)
    pos = np.where(has, ok.argmax(1), -1)
    return queries, pos, has


def loglinear_fit(k, y):
    """OLS y = a + b ln k. Returns dict(a, b, b_se, b_ci95) (normal approx.; points are not independent across k
    only through shared proteomes, so the CI is indicative only)."""
    x = np.log(np.asarray(k, float)); y = np.asarray(y, float)
    X = np.c_[np.ones_like(x), x]
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ beta
    dof = max(len(y) - 2, 1)
    cov = (r @ r / dof) * np.linalg.inv(X.T @ X)
    se = float(np.sqrt(cov[1, 1]))
    return dict(a=float(beta[0]), b=float(beta[1]), b_se=se, b_ci95=[float(beta[1] - 1.96 * se),
                                                                   float(beta[1] + 1.96 * se)])
