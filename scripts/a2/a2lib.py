"""A2 estimators (DESIGN v2 A2; PREREG E1, E2, Addendum A items 1, 2, 7, 9). Pure numpy/torch, no file I/O,
so that the toy tests (scripts/a2/tests/test_a2lib.py) exercise exactly the code used on the real data.

Notation (PREREG Addendum A item 2):
  p_c(tau) = P(cos >= tau | class c), estimated as a weighted ratio sum(w * 1[cos >= tau]) / sum(w) over the sampled
             site pairs of class c (w = inverse inclusion probability of the protein pair; 1 for uniform samples).
  p_u      = p_unrelated from the seed-1 unrelated sample (seed 0 only defines tau).
  N_c      = number of cross-protein site pairs in class c.
  N_high   = sum_c N_c p_c (unrelated term uses p_u).
  A_desc   = sum_{c in DESCENT} N_c (p_c - p_u) / N_high
  A_unclear= sum_{c in UNCLEAR} N_c (p_c - p_u) / N_high
  B        = N_total p_u / N_high,      A_desc + A_unclear + B = 1.
Size-adjusted variant: p_u replaced, per class, by sum_cell f_c(cell) p_u(cell) over site-volume-quintile pair
cells (f_c = class-c site-pair composition over cells).

Status: first attempt; behaviour covered by the toy tests only.
"""
from __future__ import annotations

import numpy as np

DESCENT = ("ortholog", "paralog_same_species", "paralog_between_species", "remote_homolog")
UNCLEAR = ("same_fold_unclear", "undetermined")
UNRELATED = "unrelated"


# ------------------------------------------------------------------------------------------------ rates
def exceed_counts(cos, w, taus):
    """sum(w * 1[cos >= tau]) for each tau (vectorised via sorting)."""
    cos = np.asarray(cos, np.float64); w = np.ones_like(cos) if w is None else np.asarray(w, np.float64)
    o = np.argsort(cos)
    cs, ws = cos[o], w[o]
    tail = np.r_[np.cumsum(ws[::-1])[::-1], 0.0]  # tail[i] = sum of w for sorted index >= i
    pos = np.searchsorted(cs, np.asarray(taus, np.float64), side="left")
    return tail[pos]


def rate(cos, w, taus):
    w_tot = float(len(cos)) if w is None else float(np.sum(w))
    return exceed_counts(cos, w, taus) / max(w_tot, 1e-300)


def e2_decompose(N: dict, p: dict, p_u: float | np.ndarray, p_u_adj: dict | None = None):
    """E2 (PREREG A.2). N, p: class -> N_c, p_c (p may be arrays over tau). p_u: unrelated rate (seed 1).
    p_u_adj: optional class -> size-adjusted unrelated expectation (size-adjusted variant).
    Returns dict with A_desc, A_unclear, B, N_high, and per-class attributable terms."""
    pu = lambda c: (p_u_adj[c] if p_u_adj is not None and c in p_u_adj else p_u)  # noqa: E731
    N_total = sum(N.values())
    N_high = 0.0
    terms = {}
    for c, n in N.items():
        pc = p_u if c == UNRELATED else p[c]
        N_high = N_high + n * pc
    for c, n in N.items():
        if c == UNRELATED:
            continue
        terms[c] = n * (p[c] - pu(c)) / N_high
    A_desc = sum(terms[c] for c in DESCENT if c in terms)
    A_unclear = sum(terms[c] for c in UNCLEAR if c in terms)
    if p_u_adj is None:
        B = N_total * p_u / N_high
    else:
        B = sum(n * (p_u if c == UNRELATED else pu(c)) for c, n in N.items()) / N_high
    return dict(A_desc=A_desc, A_unclear=A_unclear, B=B, N_high=N_high, N_total=N_total, terms=terms)


def cell_index(qa, qb, nq=5):
    """Unordered quintile-pair cell id (0..nq*(nq+1)/2-1) from per-site quintiles qa, qb in 0..nq-1."""
    lo, hi = np.minimum(qa, qb), np.maximum(qa, qb)
    return (lo * (2 * nq - lo + 1)) // 2 + (hi - lo)


def size_adjusted_pu(cells_u, hit_u, cells_c, w_c, n_cells):
    """p_u per cell from the unrelated sample, applied to class-c cell composition.
    hit_u: bool/float [n_u] or [n_u, n_tau]; returns scalar or [n_tau]."""
    hit_u = np.asarray(hit_u, np.float64)
    if hit_u.ndim == 1:
        hit_u = hit_u[:, None]
    n_u = np.bincount(cells_u, minlength=n_cells).astype(np.float64)
    h_u = np.stack([np.bincount(cells_u, weights=hit_u[:, k], minlength=n_cells) for k in range(hit_u.shape[1])], 1)
    pu_cell = h_u / np.maximum(n_u, 1)[:, None]
    w_c = np.ones(len(cells_c)) if w_c is None else np.asarray(w_c, np.float64)
    f_c = np.bincount(cells_c, weights=w_c, minlength=n_cells)
    f_c = f_c / f_c.sum()
    out = f_c @ pu_cell
    return out if len(out) > 1 else float(out[0])


# ------------------------------------------------------------------------------------------------ NN view
def composition(classes, class_names, weights=None):
    """Weighted class composition (fractions summing to 1 over class_names)."""
    classes = np.asarray(classes)
    w = np.ones(len(classes)) if weights is None else np.asarray(weights, np.float64)
    tot = np.bincount(classes, weights=w, minlength=len(class_names))
    return dict(zip(class_names, tot / max(tot.sum(), 1e-300)))


def family_weights(group_ids):
    """Weight 1/(number of items in the same group): each group (root family) contributes total weight 1."""
    _, inv, cnt = np.unique(group_ids, return_inverse=True, return_counts=True)
    return 1.0 / cnt[inv]


def hidden_homology_corrected(unrel_share, h):
    """PREREG A.7: corrected unrelated share = raw x (1 - h)."""
    return unrel_share * (1.0 - h)


# ------------------------------------------------------------------------------------------------ bootstrap
class PairAggregate:
    """Aggregate a pair sample by (cluster_a, cluster_b, group) for the two-way (product-multiplicity) cluster
    bootstrap: a resample draws clusters with replacement (multiplicity m_k) and a pair gets weight m[ca]*m[cb]
    if ca != cb and m[ca] if ca == cb (for one-sided data, e.g. NN view, pass cb=None -> weight m[ca]).
    Stores per row: sum w and sum w*hit[:, tau]. group = class code (or any stratum)."""

    def __init__(self, ca, cb, group, w, hits, n_groups):
        ca = np.asarray(ca, np.int64)
        cb = None if cb is None else np.asarray(cb, np.int64)
        group = np.asarray(group, np.int64)
        w = np.ones(len(ca)) if w is None else np.asarray(w, np.float64)
        hits = np.asarray(hits, np.float64)
        if hits.ndim == 1:
            hits = hits[:, None]
        K = int(max(ca.max(initial=0), -1 if cb is None else cb.max(initial=0))) + 1
        if cb is None:
            key = ca * n_groups + group
        else:
            lo, hi = np.minimum(ca, cb), np.maximum(ca, cb)
            key = (lo * K + hi) * n_groups + group
        uk, inv = np.unique(key, return_inverse=True)
        self.n_groups = n_groups
        self.group = (uk % n_groups).astype(np.int64)
        rest = uk // n_groups
        if cb is None:
            self.ca, self.cb = rest, None
        else:
            self.ca, self.cb = rest // K, rest % K
        self.sw = np.bincount(inv, weights=w, minlength=len(uk))
        self.sh = np.stack([np.bincount(inv, weights=w * hits[:, k], minlength=len(uk))
                            for k in range(hits.shape[1])], 1)

    def point(self):
        sw = np.bincount(self.group, weights=self.sw, minlength=self.n_groups)
        sh = np.stack([np.bincount(self.group, weights=self.sh[:, k], minlength=self.n_groups)
                       for k in range(self.sh.shape[1])], 1)
        return sw, sh

    def boot(self, M, device=None):
        """M: [R, K] cluster multiplicities (torch tensor). Returns (sw [R, G], sh [R, G, T]) as numpy."""
        import torch
        dev = M.device
        ca = torch.as_tensor(self.ca, device=dev)
        wt = M[:, ca]
        if self.cb is not None:
            cb = torch.as_tensor(self.cb, device=dev)
            # pairs inside one cluster follow that cluster (weight m_c, E = 1); using m_c^2 (E ~ 2) would
            # up-weight within-cluster pairs (e.g. orthologs) in every resample and bias the bootstrap.
            wt = torch.where((ca == cb)[None, :], wt, wt * M[:, cb])
        g = torch.as_tensor(self.group, device=dev)
        sw_t = torch.as_tensor(self.sw, device=dev, dtype=torch.float64)
        sh_t = torch.as_tensor(self.sh, device=dev, dtype=torch.float64)
        R = M.shape[0]
        out_w = torch.zeros(R, self.n_groups, device=dev, dtype=torch.float64)
        out_w.index_add_(1, g, wt * sw_t[None, :])
        out_h = torch.zeros(R, self.n_groups, sh_t.shape[1], device=dev, dtype=torch.float64)
        for k in range(sh_t.shape[1]):
            tmp = torch.zeros(R, self.n_groups, device=dev, dtype=torch.float64)
            tmp.index_add_(1, g, wt * sh_t[None, :, k])
            out_h[:, :, k] = tmp
        return out_w.cpu().numpy(), out_h.cpu().numpy()


def multiplicities(K, R, seed, device="cpu", batch=50):
    """Yield [b, K] float64 tensors of multinomial cluster multiplicities (K draws with replacement), R total."""
    import torch
    g = torch.Generator(device=device).manual_seed(int(seed))
    done = 0
    while done < R:
        b = min(batch, R - done)
        idx = torch.randint(0, K, (b, K), generator=g, device=device)
        M = torch.zeros(b, K, device=device, dtype=torch.float64)
        M.scatter_add_(1, idx, torch.ones(b, K, device=device, dtype=torch.float64))
        yield M
        done += b


def percentile_ci(x, alpha=0.05, axis=0):
    x = np.asarray(x, np.float64)
    return np.nanpercentile(x, 100 * alpha / 2, axis=axis), np.nanpercentile(x, 100 * (1 - alpha / 2), axis=axis)
