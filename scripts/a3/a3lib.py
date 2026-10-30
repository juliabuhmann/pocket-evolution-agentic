"""A3 estimators (DESIGN v2 A3; PREREG E3, Addendum A items 3, 6, 8). Pure numpy/torch, no file I/O, so the toy tests
(scripts/a3/tests/test_a3lib.py) exercise exactly the code used on the real data.

E3 (PREREG E3 + A.3)
  universe : unrelated cross-protein site pairs, both sites with >= 1 experimental non-generic ligand class
  exposure : cos >= tau (TAU_PRIMARY)          [size-only control: |dlog volume| <= size threshold]
  outcome  : the two sites share >= 1 non-generic ligand class (bitmask AND != 0)
  strata   : site-volume quintile pair (15 unordered cells) x burrow_score tertile pair (6 unordered cells) = 90
  estimate : Mantel-Haenszel OR = sum_s(a_s d_s / n_s) / sum_s(b_s c_s / n_s)
             (a = exposed & outcome, b = exposed & ~outcome, c = ~exposed & outcome, d = ~exposed & ~outcome)
  p-value  : ligand-label sets permuted among sites within site-level cells (volume quintile x burrow tertile),
             1,000 permutations, seed 0; two-sided p = (1 + #{|log OR_perm| >= |log OR_obs|}) / (1 + R)
  CI       : two-sided (both-ends) cluster bootstrap: clusters resampled with replacement, a pair's weight is
             m[cluster_a] * m[cluster_b]; percentile CI of log OR.

Status: first attempt; behaviour covered by the toy tests only.
"""
from __future__ import annotations

import numpy as np

N_VQ, N_BT = 5, 3  # PREREG A.3: volume quintiles, burrow_score tertiles
N_VCELL = N_VQ * (N_VQ + 1) // 2  # 15
N_BCELL = N_BT * (N_BT + 1) // 2  # 6
N_STRATA = N_VCELL * N_BCELL      # 90


def pair_cell(qa, qb, nq):
    """Unordered quantile-pair cell id in 0..nq(nq+1)/2-1 (same convention as scripts/a2/a2lib.cell_index)."""
    lo, hi = np.minimum(qa, qb), np.maximum(qa, qb)
    return (lo * nq - lo * (lo - 1) // 2 + (hi - lo)).astype(np.int64)


def quantile_bins(x, nq):
    """Per-item quantile bin 0..nq-1 (cut points = empirical quantiles of x)."""
    qs = np.quantile(x, np.linspace(0, 1, nq + 1)[1:-1])
    return np.searchsorted(qs, x, side="right").astype(np.int64)


def strata(vq, bt, a, b):
    """E3 stratum per pair from per-site volume quintile vq and burrow tertile bt."""
    return pair_cell(vq[a], vq[b], N_VQ) * N_BCELL + pair_cell(bt[a], bt[b], N_BT)


def tables(stratum, exposed, outcome, w=None, n_strata=N_STRATA):
    """[S, 4] weighted counts ordered (a, b, c, d) = (E&O, E&~O, ~E&O, ~E&~O)."""
    idx = np.asarray(stratum, np.int64) * 4 + (1 - np.asarray(exposed, np.int64)) * 2 + (1 - np.asarray(outcome, np.int64))
    return np.bincount(idx, weights=w, minlength=n_strata * 4).reshape(n_strata, 4).astype(np.float64)


def mh_or(T):
    """Mantel-Haenszel OR from [..., S, 4] tables (a, b, c, d). Returns nan when undefined."""
    T = np.asarray(T, np.float64)
    a, b, c, d = T[..., 0], T[..., 1], T[..., 2], T[..., 3]
    n = a + b + c + d
    with np.errstate(invalid="ignore", divide="ignore"):
        num = np.where(n > 0, a * d / np.where(n > 0, n, 1), 0).sum(-1)
        den = np.where(n > 0, b * c / np.where(n > 0, n, 1), 0).sum(-1)
        return np.where(den > 0, num / np.where(den > 0, den, 1), np.nan)


def crude_or(T):
    t = np.asarray(T, np.float64).sum(-2)
    with np.errstate(invalid="ignore", divide="ignore"):
        return t[..., 0] * t[..., 3] / (t[..., 1] * t[..., 2])


def mh_or_torch(T):
    """Same as mh_or for a torch tensor [..., S, 4]."""
    import torch
    a, b, c, d = T[..., 0], T[..., 1], T[..., 2], T[..., 3]
    n = (a + b + c + d).clamp_min(1e-300)
    num = (a * d / n).sum(-1)
    den = (b * c / n).sum(-1)
    return torch.where(den > 0, num / den.clamp_min(1e-300), torch.full_like(num, float("nan")))


# ------------------------------------------------------------------------------------------------ bootstrap
class Agg2x2:
    """Pairs aggregated by (cluster_a, cluster_b, stratum, exposed, outcome) for fast cluster bootstrap."""

    def __init__(self, ca, cb, stratum, exposed, outcome, w=None, n_strata=N_STRATA):
        ca, cb = np.asarray(ca, np.int64), np.asarray(cb, np.int64)
        K = int(max(ca.max(initial=0), cb.max(initial=0))) + 1
        cell = np.asarray(stratum, np.int64) * 4 + (1 - np.asarray(exposed, np.int64)) * 2 + (1 - np.asarray(outcome, np.int64))
        lo, hi = np.minimum(ca, cb), np.maximum(ca, cb)
        key = (lo * K + hi) * (n_strata * 4) + cell
        uk, inv = np.unique(key, return_inverse=True)
        self.cell = uk % (n_strata * 4)
        r = uk // (n_strata * 4)
        self.ca, self.cb = r // K, r % K
        self.w = np.bincount(inv, weights=None if w is None else np.asarray(w, np.float64), minlength=len(uk))
        self.n_strata = n_strata
        self.K = K

    def point(self):
        return np.bincount(self.cell, weights=self.w, minlength=self.n_strata * 4).reshape(self.n_strata, 4)

    def boot_or(self, R, seed, device="cpu", batch=50, K=None):
        """R bootstrap MH ORs (numpy array). K = number of clusters in the resampling universe (default: max id+1)."""
        import torch
        K = K or self.K
        g = torch.Generator(device=device).manual_seed(int(seed))
        ca = torch.as_tensor(self.ca, device=device)
        cb = torch.as_tensor(self.cb, device=device)
        cell = torch.as_tensor(self.cell, device=device)
        w = torch.as_tensor(self.w, device=device, dtype=torch.float64)
        out, done = [], 0
        while done < R:
            bsz = min(batch, R - done)
            idx = torch.randint(0, K, (bsz, K), generator=g, device=device)
            M = torch.zeros(bsz, K, device=device, dtype=torch.float64)
            M.scatter_add_(1, idx, torch.ones(bsz, K, device=device, dtype=torch.float64))
            wt = M[:, ca] * M[:, cb] * w[None, :]
            T = torch.zeros(bsz, self.n_strata * 4, device=device, dtype=torch.float64)
            T.index_add_(1, cell, wt)
            out.append(mh_or_torch(T.view(bsz, self.n_strata, 4)).cpu().numpy())
            done += bsz
        return np.concatenate(out)


def percentile_ci(x, alpha=0.05):
    x = np.asarray(x, np.float64)
    x = x[np.isfinite(x)]
    if len(x) == 0:
        return np.nan, np.nan
    return float(np.percentile(x, 100 * alpha / 2)), float(np.percentile(x, 100 * (1 - alpha / 2)))


# ------------------------------------------------------------------------------------------------ permutation
def permute_within(cells, rng):
    """Permutation index: items permuted among items with the same cell id."""
    cells = np.asarray(cells)
    perm = np.arange(len(cells))
    order = np.argsort(cells, kind="stable")
    sc = cells[order]
    starts = np.r_[0, np.flatnonzero(np.diff(sc)) + 1, len(sc)]
    for s, e in zip(starts[:-1], starts[1:]):
        blk = order[s:e]
        perm[blk] = blk[rng.permutation(e - s)]
    return perm


def perm_test(a, b, mask, site_cells, stratum, exposed, R, seed, device="cpu", class_bits=None):
    """Within-cell label permutation test of the MH OR (shared-class outcome = mask[a] & mask[b] != 0).

    a, b      : site indices (local 0..n_sites-1) of the pairs in the universe
    mask      : int64 bitmask of ligand classes per local site
    site_cells: per-site permutation cell
    Returns dict(or_obs, or_perm [R], p_two_sided, and per-class arrays if class_bits is given)."""
    import torch
    rng = np.random.default_rng(seed)
    ta = torch.as_tensor(np.asarray(a, np.int64), device=device)
    tb = torch.as_tensor(np.asarray(b, np.int64), device=device)
    base = torch.as_tensor(np.asarray(stratum, np.int64) * 4 + (1 - np.asarray(exposed, np.int64)) * 2, device=device)
    nS = N_STRATA

    def stat(m):
        mt = torch.as_tensor(m, device=device)
        ma, mb = mt[ta], mt[tb]
        out = ((ma & mb) != 0).long()
        T = torch.zeros(nS * 4, device=device, dtype=torch.float64)
        T.index_add_(0, base + (1 - out), torch.ones_like(base, dtype=torch.float64))
        res = [float(mh_or_torch(T.view(nS, 4)))]
        if class_bits is not None:
            for bit in class_bits:
                ha, hb = ((ma >> bit) & 1), ((mb >> bit) & 1)
                uni = (ha | hb).bool()
                o = (ha & hb)[uni]
                Tl = torch.zeros(nS * 4, device=device, dtype=torch.float64)
                Tl.index_add_(0, base[uni] + (1 - o), torch.ones(int(uni.sum()), device=device, dtype=torch.float64))
                res.append(float(mh_or_torch(Tl.view(nS, 4))))
        return np.array(res)

    obs = stat(np.asarray(mask, np.int64))
    perms = np.empty((R, len(obs)))
    for r in range(R):
        perms[r] = stat(np.asarray(mask, np.int64)[permute_within(site_cells, rng)])
    lo, lp = np.log(obs), np.log(perms)
    with np.errstate(invalid="ignore"):
        ge = (np.abs(lp) >= np.abs(lo)[None, :] - 1e-12)
    ge = np.where(np.isfinite(lp), ge, False)
    p = (1 + ge.sum(0)) / (1 + np.isfinite(lp).sum(0))
    p = np.where(np.isfinite(lo), p, np.nan)
    return {"or_obs": obs, "or_perm": perms, "p": p}


def bh(p):
    """Benjamini-Hochberg q-values (nan-aware)."""
    p = np.asarray(p, np.float64)
    q = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    pv = p[ok]
    n = len(pv)
    if n == 0:
        return q
    o = np.argsort(pv)
    r = pv[o] * n / np.arange(1, n + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(r, 1)
    q[ok] = out
    return q


# ------------------------------------------------------------------------------------------------ expected counts
def expected_same(stratum, exposed, outcome, w=None, n_strata=N_STRATA):
    """Observed and expected shared-ligand counts among exposed pairs.
    expected_strat = sum_s N_exposed,s * P(outcome | stratum s, all pairs); expected_crude uses the pooled rate."""
    T = tables(stratum, exposed, outcome, w, n_strata)
    n_s = T.sum(1)
    p_s = np.divide(T[:, 0] + T[:, 2], n_s, out=np.zeros(n_strata), where=n_s > 0)
    ne_s = T[:, 0] + T[:, 1]
    p_all = (T[:, 0] + T[:, 2]).sum() / max(n_s.sum(), 1)
    return {"observed": float(T[:, 0].sum()), "expected_strat": float((ne_s * p_s).sum()),
            "expected_crude": float(ne_s.sum() * p_all), "n_exposed": float(ne_s.sum())}


def binned_precision(cos, outcome, edges, w=None):
    """P(outcome | cos in bin) and counts per bin."""
    k = np.clip(np.searchsorted(edges, cos, side="right") - 1, 0, len(edges) - 2)
    n = np.bincount(k, weights=w, minlength=len(edges) - 1)
    h = np.bincount(k, weights=(outcome * (1 if w is None else w)).astype(np.float64), minlength=len(edges) - 1)
    return np.divide(h, n, out=np.full(len(n), np.nan), where=n > 0), n, h
