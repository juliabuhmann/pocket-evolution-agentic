"""V1 (PREREG Addendum B): fingerprint-independent, non-learned pocket similarity.

Status: first attempt, not independently verified (behaviour checked only by the toy tests in test_pocketsim.py).

Representation: each lining residue -> two pseudo-atoms
  CA  (backbone position)
  SC  (centroid of side-chain heavy atoms; Gly -> CA) carrying a coarse chemical type (RES_TYPE below).
Nothing about the fingerprint, sequence order, sequence identity or fold enters S; residue identity is used only
through the coarse type of the side-chain pseudo-atom.

S_sup (PRIMARY, superposition score). Sequence-order-independent superposition:
  score of a residue pair (i, j) under a superposition =
      W_CA * tm(d_CA) + W_SC * tm(d_SC) * [type_i == type_j],   tm(d) = 1 / (1 + (d / D0)^2)
  S_sup = max over superpositions of (sum over a 1:1 residue matching of pair scores) / max(nA, nB).
  The maximisation is heuristic: iterative Kabsch (on CA+SC of matched pairs) + Hungarian assignment
  (scipy linear_sum_assignment on the pair-score matrix), started from multiple seeds:
    - principal-axes alignments (the 4 proper-rotation sign combinations of the two PCA frames),
    - N_TRIPLET_SEEDS correspondences of residue triplets with the same types and similar CA triangles.
  Range [0, 1]; identical pockets -> 1.

S_pm (SECONDARY, PocketMatch-like typed distance-distribution score, alignment-free). For every unordered pair of
  pseudo-atoms in a pocket, a key (type_a, type_b) with type CA or a chemical type, and the distance. Per key the sorted
  distance lists of the two pockets are matched greedily (two-pointer, |d1-d2| <= PM_TOL); S_pm = matched pairs /
  max(total pairs A, total pairs B). Range [0, 1]; identical pockets -> 1. Inspired by Yeturu & Chandra 2008
  (PocketMatch); not a reimplementation of it.
"""
from __future__ import annotations

import gzip
import itertools

import numpy as np
from scipy.optimize import linear_sum_assignment

# ---- parameters (named; chosen a priori, not tuned on real data) ------------------------------------------------
D0 = 2.0          # Angstrom; distance scale of the tm() term (atomic-level pocket similarity, cf. APoc/TM-score d0)
W_CA, W_SC = 0.5, 0.5   # weights of backbone vs typed side-chain term (sum = 1 so identical pockets score 1)
N_TRIPLET_SEEDS = 40    # random triplet seeds per comparison (plus 4 principal-axes seeds)
TRIANGLE_TOL = 1.5      # Angstrom; max per-edge difference of CA triangles for a triplet seed
MAX_ITER = 20           # Kabsch/Hungarian iterations per seed
MIN_KABSCH_SCORE = 0.1  # pairs with a pair score below this are not used to refit the superposition
PM_TOL = 0.5            # Angstrom; PocketMatch-like distance tolerance

# coarse chemical types of side-chain pseudo-atoms
RES_TYPE = {**{a: 0 for a in ["ALA", "VAL", "LEU", "ILE", "MET", "CYS", "PRO"]},   # aliphatic/hydrophobic
            **{a: 1 for a in ["PHE", "TRP", "TYR"]},                                 # aromatic
            **{a: 2 for a in ["SER", "THR", "ASN", "GLN"]},                          # polar
            **{a: 3 for a in ["LYS", "ARG", "HIS"]},                                 # positive
            **{a: 4 for a in ["ASP", "GLU"]},                                        # negative
            "GLY": 5}                                                                # glycine
N_TYPES = 6
BACKBONE = {"N", "CA", "C", "O", "OXT"}


# ---- structure parsing -------------------------------------------------------------------------------------------
def parse_cif_atoms(txt: str) -> dict:
    """Minimal mmCIF _atom_site parser (AFDB models, single chain, no alt locs).
    Returns {auth_seq_id: (resname, {atom_name: xyz})}."""
    lines = txt.splitlines()
    i = next(k for k, l in enumerate(lines) if l.startswith("_atom_site."))
    cols = []
    while lines[i].startswith("_atom_site."):
        cols.append(lines[i].split(".", 1)[1].strip()); i += 1
    c = {n: k for k, n in enumerate(cols)}
    out: dict = {}
    while i < len(lines) and lines[i].startswith(("ATOM", "HETATM")):
        f = lines[i].split()
        i += 1
        if f[c["group_PDB"]] != "ATOM" or f[c["type_symbol"]] == "H":
            continue
        rid = int(f[c["auth_seq_id"]])
        rec = out.setdefault(rid, (f[c["label_comp_id"]], {}))
        rec[1][f[c["label_atom_id"]].strip('"')] = np.array(
            [float(f[c["Cartn_x"]]), float(f[c["Cartn_y"]]), float(f[c["Cartn_z"]])])
    return out


def parse_cif_gz_bytes(b: bytes) -> dict:
    return parse_cif_atoms(gzip.decompress(b).decode())


def pocket_from_residues(atoms: dict, resids) -> dict | None:
    """Pseudo-atoms for the given model residue numbers. Returns dict(ca [n,3], sc [n,3], t [n]) or None."""
    ca, sc, t = [], [], []
    for r in resids:
        if r not in atoms:
            continue
        name, at = atoms[r]
        if "CA" not in at or name not in RES_TYPE:
            continue
        side = [v for k, v in at.items() if k not in BACKBONE]
        ca.append(at["CA"]); sc.append(np.mean(side, 0) if side else at["CA"]); t.append(RES_TYPE[name])
    if len(ca) < 3:
        return None
    return {"ca": np.array(ca), "sc": np.array(sc), "t": np.array(t, np.int64)}


# ---- superposition score -----------------------------------------------------------------------------------------
def _tm(d2):
    return 1.0 / (1.0 + d2 / (D0 * D0))


def _pair_scores(A, B, R, tr):
    """Pair-score matrix [nA, nB] after applying x -> x @ R.T + tr to B."""
    bca = B["ca"] @ R.T + tr; bsc = B["sc"] @ R.T + tr
    dca = ((A["ca"][:, None, :] - bca[None]) ** 2).sum(-1)
    dsc = ((A["sc"][:, None, :] - bsc[None]) ** 2).sum(-1)
    same = A["t"][:, None] == B["t"][None, :]
    return W_CA * _tm(dca) + W_SC * _tm(dsc) * same


def kabsch(P, Q, w=None):
    """R, t minimising sum w |P - (Q R^T + t)|^2 (proper rotation)."""
    w = np.ones(len(P)) if w is None else w
    w = w / w.sum()
    pc = (w[:, None] * P).sum(0); qc = (w[:, None] * Q).sum(0)
    H = ((Q - qc) * w[:, None]).T @ (P - pc)
    U, _, Vt = np.linalg.svd(H)
    dd = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, dd])
    R = Vt.T @ D @ U.T
    return R, pc - qc @ R.T


def _refine(A, B, R, tr):
    best = -1.0; best_m = None
    for _ in range(MAX_ITER):
        M = _pair_scores(A, B, R, tr)
        ia, ib = linear_sum_assignment(M, maximize=True)
        sc = M[ia, ib]
        tot = float(sc.sum())
        if tot <= best + 1e-9:
            break
        best, best_m = tot, (ia, ib)
        keep = sc >= MIN_KABSCH_SCORE
        if keep.sum() < 3:
            break
        ia2, ib2 = ia[keep], ib[keep]
        P = np.vstack([A["ca"][ia2], A["sc"][ia2]]); Q = np.vstack([B["ca"][ib2], B["sc"][ib2]])
        R, tr = kabsch(P, Q, np.tile(sc[keep], 2))
    return best, best_m


def _pca_frames(X):
    c = X.mean(0)
    _, _, Vt = np.linalg.svd(X - c)
    return c, Vt


def _seeds(A, B, rng):
    """Initial superpositions (R, t) mapping B onto A."""
    out = []
    ca_, VA = _pca_frames(np.vstack([A["ca"], A["sc"]]))
    cb_, VB = _pca_frames(np.vstack([B["ca"], B["sc"]]))
    # all 8 axis-sign combinations; the 4 giving a proper rotation are kept (which 4 depends on the handedness
    # of the two SVD frames; an earlier version tried only the even-sign 4 and could end up with no PCA seed)
    for s in itertools.product([1, -1], repeat=3):
        R = VA.T @ np.diag(s) @ VB
        if np.linalg.det(R) < 0:
            continue
        out.append((R, ca_ - cb_ @ R.T))
    # typed CA-triangle seeds
    nA, nB = len(A["t"]), len(B["t"])
    dA = np.linalg.norm(A["ca"][:, None] - A["ca"][None], axis=-1)
    dB = np.linalg.norm(B["ca"][:, None] - B["ca"][None], axis=-1)
    tries = 0
    while len(out) < 4 + N_TRIPLET_SEEDS and tries < 20 * N_TRIPLET_SEEDS:
        tries += 1
        a = rng.choice(nA, 3, replace=False)
        # candidates in B with the same type as each a_k
        cand = [np.nonzero(B["t"] == A["t"][k])[0] for k in a]
        if any(len(x) == 0 for x in cand):
            cand = [np.arange(nB)] * 3  # fall back to untyped triplets
        b = np.array([rng.choice(x) for x in cand])
        if len(set(b.tolist())) < 3:
            continue
        ok = all(abs(dA[a[i], a[j]] - dB[b[i], b[j]]) <= TRIANGLE_TOL for i, j in [(0, 1), (0, 2), (1, 2)])
        if not ok:
            continue
        P = np.vstack([A["ca"][a], A["sc"][a]]); Q = np.vstack([B["ca"][b], B["sc"][b]])
        out.append(kabsch(P, Q))
    return out


def s_sup(A: dict, B: dict, seed: int = 0) -> float:
    """Primary superposition score in [0, 1] (heuristic optimum over seeds; deterministic given seed)."""
    rng = np.random.default_rng(seed)
    best = 0.0
    for R, tr in _seeds(A, B, rng):
        tot, _ = _refine(A, B, R, tr)
        best = max(best, tot)
    return best / max(len(A["t"]), len(B["t"]))


# ---- PocketMatch-like secondary score ----------------------------------------------------------------------------
def _pm_lists(A):
    X = np.vstack([A["ca"], A["sc"]])
    T = np.r_[np.full(len(A["t"]), N_TYPES), A["t"]]  # CA pseudo-atoms get their own type N_TYPES
    iu, ju = np.triu_indices(len(X), 1)
    d = np.linalg.norm(X[iu] - X[ju], axis=1)
    lo = np.minimum(T[iu], T[ju]); hi = np.maximum(T[iu], T[ju])
    key = lo * (N_TYPES + 1) + hi
    o = np.lexsort((d, key))
    return key[o], d[o], len(d)


def _count_matches(x, y, tol):
    i = j = m = 0
    while i < len(x) and j < len(y):
        if abs(x[i] - y[j]) <= tol:
            m += 1; i += 1; j += 1
        elif x[i] < y[j]:
            i += 1
        else:
            j += 1
    return m


def s_pm(A: dict, B: dict) -> float:
    ka, da, na = _pm_lists(A); kb, db, nb = _pm_lists(B)
    m = 0
    for k in np.intersect1d(ka, kb):
        m += _count_matches(da[ka == k], db[kb == k], PM_TOL)
    return m / max(na, nb)


def all_scores(A, B, seed=0):
    return {"S_sup": s_sup(A, B, seed), "S_pm": s_pm(A, B)}


def random_rotation(rng):
    q = rng.normal(size=4); q /= np.linalg.norm(q)
    a, b, c, d = q
    return np.array([[a*a+b*b-c*c-d*d, 2*(b*c-a*d), 2*(b*d+a*c)],
                     [2*(b*c+a*d), a*a-b*b+c*c-d*d, 2*(c*d-a*b)],
                     [2*(b*d-a*c), 2*(c*d+a*b), a*a-b*b-c*c+d*d]])

