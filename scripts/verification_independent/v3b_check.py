"""Independent verification of V3b (PREREG.md Addendum D) - first attempt, not itself independently verified.

Inputs used from V3b: only the per-pair score table data/large/v3b/scores.pkl ({q_site: (n_cands, 2) array,
columns [heavy-atom 'geo', backbone+CB 'bb']}) and the list of valid V3 queries (results/v3_rerank/records.tsv.gz:
q_site, valid). Everything else is recomputed here; results/v3b_geometry_rerank/top1.tsv.gz is read only at the end
for an agreement comparison.

1. Candidate lists rebuilt here from data/large/knn_idx.npy + sites.parquet member_rows (own row->site map), with
   same-accession neighbours removed and duplicates collapsed in fingerprint order. Checks: list length == score rows,
   first candidate per query, no candidate sharing the query's UniProt accession, identical NaN pattern across scorers.
2. Top-1 per scorer = argmax (first max -> better fingerprint rank; NaN never chosen). Classes: looked up in
   data/large/a2/fallback/nn_pairs.npz (top-1 c1 / top-10 c10 pairs) where the pair is present, else the frozen
   classifier (scripts/a2/common_a2.classify on scripts/orthology/classify.py, as in scripts/a2/04_nn_view.py).
   A random sample of nn_pairs-covered pairs is also re-classified to check the two sources agree.
3. Own geometry scorer on N_RESCORE random (query, backbone+CB top-1) pairs (seed SEED), plus the same queries'
   fingerprint top-1 and one random candidate each: residues reduced to CA + ideal virtual CB (built from N, CA, C for
   every residue, so not even Gly identity is used); ICP with Hungarian (order-independent) residue assignment and
   Kabsch on matched CA+CB from PCA and random starts; score = mean soft-distance term over matched pairs / max(nA, nB).
   Spearman vs stored backbone+CB score.
4. Own cluster bootstrap (resample query Ancestra root families with replacement, N_BOOT, seed SEED_BOOT, percentile
   CI) of the paired change in homologous top-1 share; sensitivity: query-level bootstrap and the A2 CATH/family
   cluster (Sites.cluster).
Run: .venv/bin/python scripts/verification_independent/v3b_check.py > data/large/v3b/verif.log
"""
import os
import pickle
import sys
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.spatial.transform import Rotation
from scipy.stats import spearmanr

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import v1_check as V  # noqa: E402  used ONLY for AFDB model I/O (V.model_atoms, V._tables); sets scripts/a2 path
from common_a2 import CLASS_NAMES, Sites, classify, load_classifier  # noqa: E402


def P(*a):
    return os.path.join(ROOT, *a)


SEED = 11            # verifier's own seed (different from V3b's 0/2)
SEED_BOOT = 12345    # verifier's own bootstrap seed
N_BOOT = 5000
N_RESCORE = 30       # task instruction: 30 random (query, top-1) pairs
N_CLS_CHECK = 3000   # nn_pairs-covered pairs re-classified for consistency
D0 = 1.5             # Angstrom, soft-distance scale of own scorer (a priori)
MATCH_CUT = 4.0      # Angstrom, CA distance for pairs used in Kabsch refits (a priori)
N_START_RANDOM = 24
N_ICP = 30
HOMOLOG = ["ortholog", "paralog_same_species", "paralog_between_species", "remote_homolog"]


# ------------------------------------------------------------------ own scorer
def residue_points(site):
    s, _ = V._tables()
    r = s.iloc[int(site)]
    df = V.model_atoms(r.accession, int(r.fragments[0]), r.taxid)
    df = df[df.upos.isin(set(int(x) for x in r.residues))]
    piv = {}
    for nm in ("N", "CA", "C"):
        d = df[df.atom == nm].drop_duplicates("upos").set_index("upos")[["x", "y", "z"]]
        piv[nm] = d
    common = piv["N"].index.intersection(piv["CA"].index).intersection(piv["C"].index)
    n, ca, c = (piv[k].loc[common].to_numpy(float) for k in ("N", "CA", "C"))
    b, cc = ca - n, c - ca
    a = np.cross(b, cc)
    cb = -0.58273431 * a + 0.56802827 * b - 0.54067466 * cc + ca  # ideal virtual CB, identical for all residues
    return ca, cb


def kabsch(X, Y):
    """R, t minimising |R Y + t - X|."""
    mx, my = X.mean(0), Y.mean(0)
    H = (Y - my).T @ (X - mx)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    return R, mx - my @ R.T


def frame(x):
    c = x - x.mean(0)
    _, v = np.linalg.eigh(c.T @ c)
    v = v[:, ::-1]
    if np.linalg.det(v) < 0:
        v[:, 2] *= -1
    return v


def own_score(A, B):
    (ca_a, cb_a), (ca_b, cb_b) = A, B
    na, nb = len(ca_a), len(ca_b)
    if na < 3 or nb < 3:
        return np.nan
    starts = []
    fa, fb = frame(ca_a), frame(ca_b)
    for sx, sy in [(1, 1), (1, -1), (-1, 1), (-1, -1)]:
        starts.append(fa @ (fb @ np.diag([sx, sy, sx * sy])).T)
    starts += list(Rotation.random(N_START_RANDOM, random_state=SEED).as_matrix())
    best = 0.0
    for R in starts:
        t = ca_a.mean(0) - ca_b.mean(0) @ R.T
        prev = None
        for _ in range(N_ICP):
            xa, xb = ca_b @ R.T + t, cb_b @ R.T + t
            dca = ((ca_a[:, None] - xa[None]) ** 2).sum(-1)
            dcb = ((cb_a[:, None] - xb[None]) ** 2).sum(-1)
            i, j = linear_sum_assignment(dca + dcb)
            keep = np.sqrt(dca[i, j]) < MATCH_CUT
            if keep.sum() < 3:
                keep[:] = True
            key = (tuple(i[keep]), tuple(j[keep]))
            if key == prev:
                break
            prev = key
            X = np.vstack([ca_a[i[keep]], cb_a[i[keep]]])
            Y = np.vstack([ca_b[j[keep]], cb_b[j[keep]]])
            R, t = kabsch(X, Y)
        xa, xb = ca_b @ R.T + t, cb_b @ R.T + t
        dca = ((ca_a[:, None] - xa[None]) ** 2).sum(-1)
        dcb = ((cb_a[:, None] - xb[None]) ** 2).sum(-1)
        i, j = linear_sum_assignment(dca + dcb)
        s = 0.5 * (1 / (1 + dca[i, j] / D0 ** 2) + 1 / (1 + dcb[i, j] / D0 ** 2))
        best = max(best, s.sum() / max(na, nb))
    return best


def rescore(pair):
    a, b = pair
    try:
        return own_score(residue_points(a), residue_points(b))
    except Exception:
        return np.nan


# ------------------------------------------------------------------ helpers
def own_cands(rep_row, row2site, acc, knn, q):
    nb = row2site[np.asarray(knn[rep_row[q]], np.int64)]
    nb = nb[nb >= 0]
    nb = nb[acc[nb] != acc[q]]
    seen, out = set(), []
    for x in nb:
        if x not in seen:
            seen.add(x); out.append(int(x))
    return np.array(out, np.int64)


def boot(dx, cl, n_boot, seed):
    """Cluster bootstrap: draw clusters with replacement, mean of dx over all queries in drawn clusters."""
    rng = np.random.default_rng(seed)
    codes, uc = pd.factorize(np.asarray(cl))
    members = [np.nonzero(codes == k)[0] for k in range(len(uc))]
    sums = np.array([dx[m].sum() for m in members]); cnt = np.array([len(m) for m in members], float)
    out = np.empty(n_boot)
    for b in range(n_boot):
        pick = rng.integers(0, len(uc), len(uc))
        out[b] = sums[pick].sum() / cnt[pick].sum()
    return dx.mean(), np.percentile(out, 2.5), np.percentile(out, 97.5), len(uc)


def main():
    rec = pd.read_csv(P("results", "v3_rerank", "records.tsv.gz"), sep="\t", usecols=["q_site", "valid"])
    Q = rec[rec.valid.astype(bool)].q_site.to_numpy(np.int64)
    sc = pickle.load(open(P("data", "large", "v3b", "scores.pkl"), "rb"))
    print(f"valid V3 queries {len(Q)}; queries in scores.pkl {len(sc)}; set equal: {set(sc) == set(Q.tolist())}")

    # ---- 1. candidate lists
    s = pd.read_parquet(P("data", "derived", "sites.parquet"), columns=["accession", "rep_row", "member_rows"])
    acc = s.accession.to_numpy(); rep_row = s.rep_row.to_numpy(np.int64)
    mr = s.member_rows.to_numpy()
    allr = np.concatenate(mr)
    row2site = np.full(int(allr.max()) + 1, -1, np.int64)
    row2site[allr] = np.repeat(np.arange(len(s)), [len(x) for x in mr])
    knn = np.load(P("data", "large", "knn_idx.npy"), mmap_mode="r")
    cands = {int(q): own_cands(rep_row, row2site, acc, knn, int(q)) for q in Q}
    len_ok = sum(len(cands[q]) == len(sc[q]) for q in cands)
    same_acc = sum(int((acc[c] == acc[q]).sum()) for q, c in cands.items())
    dup = sum(len(c) - len(np.unique(c)) for c in cands.values())
    nan_same = sum(np.array_equal(np.isnan(sc[q][:, 0]), np.isnan(sc[q][:, 1])) for q in cands)
    n_nan = [int(np.isnan(sc[q]).any(1).sum()) for q in cands]
    print(f"[1] cand length == score rows: {len_ok}/{len(Q)}; same-accession candidates: "
          f"{same_acc}; duplicate candidates: {dup}; identical NaN pattern geo vs bb: {nan_same}/{len(Q)}; "
          f"pairs with NaN: {sum(n_nan)}; candidates per query min/median/max "
          f"{min(map(len, cands.values()))}/{np.median(list(map(len, cands.values())))}/"
          f"{max(map(len, cands.values()))}")

    # ---- 2. argmax + classes
    rows = []
    for q in Q:
        c, x = cands[int(q)], sc[int(q)]
        d = dict(q=int(q), fp=int(c[0]))
        for j, nm in enumerate(["geo", "bb"]):
            v = np.where(np.isnan(x[:, j]), -np.inf, x[:, j])
            i = int(np.argmax(v))
            d[nm], d[nm + "_rank"], d[nm + "_score"] = int(c[i]), i + 1, float(x[i, j])
        rows.append(d)
    t = pd.DataFrame(rows)
    z = np.load(P("data", "large", "a2", "fallback", "nn_pairs.npz"))
    q1, b1, c1, q10, b10, c10 = (z[k] for k in ["q1", "b1", "c1", "q10", "b10", "c10"])
    lut = {}
    for k in np.nonzero(np.isin(q10, Q))[0]:
        lut[(int(q10[k]), int(b10[k]))] = int(c10[k])
    pos1 = np.searchsorted(q1, Q)
    assert (q1[pos1] == Q).all()
    for qq, bb, cc in zip(Q, b1[pos1], c1[pos1]):
        lut.setdefault((int(qq), int(bb)), int(cc))
    fp_b1 = (b1[pos1] == t.fp.to_numpy()).mean()
    print(f"[2] nn_pairs b1 == rebuilt first candidate: {fp_b1:.4f}")
    clf = load_classifier()
    S = Sites(clf)
    names = np.array(CLASS_NAMES)
    for col in ["fp", "geo", "bb"]:
        b = t[col].to_numpy(np.int64)
        lab = np.array([lut.get((int(a), int(x)), -1) for a, x in zip(Q, b)])
        miss = lab < 0
        if miss.any():
            lab[miss] = classify(clf, Q[miss], b[miss])
        t[col + "_cls"] = names[lab]
        print(f"    {col}: classes from nn_pairs {int((~miss).sum())}, from frozen classifier {int(miss.sum())}")
    # consistency of the two class sources
    rng = np.random.default_rng(SEED)
    ks = rng.choice(len(q10), N_CLS_CHECK, replace=False)
    agree = (classify(clf, q10[ks], b10[ks]) == c10[ks]).mean()
    print(f"    classifier vs nn_pairs c10 agreement on {N_CLS_CHECK} random pairs: {agree:.4f}")
    t["root_family"] = S.root_family[Q]
    t["a2_cluster"] = S.cluster[Q]
    print("    top-1 class composition (share):")
    print("    " + "class".ljust(26) + "fingerprint  heavy-atom  backbone+CB")
    for c in [c for c in CLASS_NAMES if c != "same_protein"]:
        print(f"    {c:26s}" + "".join(f"{(t[k + '_cls'] == c).mean():11.3f} " for k in ["fp", "geo", "bb"]))
    for k in ["fp", "geo", "bb"]:
        t[k + "_hom"] = t[k + "_cls"].isin(HOMOLOG).astype(float)
    print(f"    ALL_HOMOLOG               " + "".join(f"{t[k + '_hom'].mean():11.3f} " for k in ["fp", "geo", "bb"]))
    print(f"    same_protein top-1 count: " + ", ".join(f"{k} {(t[k + '_cls'] == 'same_protein').sum()}"
                                                    for k in ["fp", "geo", "bb"]))
    print(f"    median fp rank of top-1: geo {t.geo_rank.median()}, bb {t.bb_rank.median()}; "
          f"P(top-1 == fp top-1): geo {(t.geo == t.fp).mean():.3f}, bb {(t.bb == t.fp).mean():.3f}")
    ref = pd.read_csv(P("results", "v3b_geometry_rerank", "top1.tsv.gz"), sep="\t").set_index("q_site").loc[Q]
    print(f"    agreement with V3b top1.tsv: bb_top1 {(ref.bb_top1.to_numpy() == t.bb.to_numpy()).mean():.4f}, "
          f"geo_top1 {(ref.geo_top1.to_numpy() == t.geo.to_numpy()).mean():.4f}, "
          f"bb class {(ref.backboneCB_cls.to_numpy() == t.bb_cls.to_numpy()).mean():.4f}, "
          f"fp class {(ref.fp_cls.to_numpy() == t.fp_cls.to_numpy()).mean():.4f}, "
          f"cluster {(ref.cluster.to_numpy() == t.root_family.to_numpy()).mean():.4f}")

    # ---- 4. bootstrap
    print(f"[4] paired change in ALL_HOMOLOG top-1 share vs fingerprint (95% CI, {N_BOOT} resamples, seed {SEED_BOOT})")
    for k in ["bb", "geo"]:
        dx = (t[k + "_hom"] - t.fp_hom).to_numpy()
        for lab, cl in [("root-family cluster", t.root_family), ("A2 CATH/family cluster", t.a2_cluster),
                        ("query-level", np.arange(len(t)))]:
            m, lo, hi, K = boot(dx, cl, N_BOOT, SEED_BOOT)
            print(f"    {k:4s} {lab:24s} {m:+.3f} [{lo:+.3f}, {hi:+.3f}]  (clusters {K})")
        un = t.fp_cls == "unrelated"
        print(f"    {k:4s} P(top-1 homologous | fp top-1 unrelated) {t.loc[un, k + '_hom'].mean():.3f} (n {un.sum()})")

    # ---- 3. own scorer
    rng = np.random.default_rng(SEED)
    pick = rng.choice(len(t), N_RESCORE, replace=False)
    pairs, meta = [], []
    for i in pick:
        r = t.iloc[i]
        c = cands[int(r.q)]
        k_rand = int(rng.integers(0, len(c)))
        for kind, b, k in [("bb_top1", int(r.bb), int(r.bb_rank) - 1), ("fp_top1", int(r.fp), 0),
                           ("random", int(c[k_rand]), k_rand)]:
            pairs.append((int(r.q), b)); meta.append((kind, float(sc[int(r.q)][k, 1])))
    V._tables()
    with Pool(min(45, len(pairs))) as pool:
        own = np.array(pool.map(rescore, pairs, chunksize=1))
    m = pd.DataFrame(meta, columns=["kind", "stored_bb"]); m["own"] = own
    m["q"] = [p[0] for p in pairs]; m["b"] = [p[1] for p in pairs]
    m.to_csv(P("data", "large", "v3b", "verif_rescore.tsv"), sep="\t", index=False)
    print(f"[3] own CA+virtual-CB Hungarian/Kabsch scorer; NaN {int(np.isnan(own).sum())} of {len(own)}")
    for lab, sub in [("30 (query, bb top-1) pairs", m[m.kind == "bb_top1"]), ("all 90 pairs", m)]:
        ok = sub.own.notna()
        rho, p = spearmanr(sub.stored_bb[ok], sub.own[ok])
        print(f"    Spearman stored bb vs own, {lab}: rho {rho:.3f} (p {p:.2g}, n {ok.sum()})")
    w = m.pivot_table(index="q", columns="kind", values="own")
    print(f"    own score prefers bb top-1 over fp top-1: {(w.bb_top1 > w.fp_top1).mean():.3f}; "
          f"over random candidate: {(w.bb_top1 > w.random).mean():.3f} (n {len(w)}); "
          f"median own score bb_top1 {w.bb_top1.median():.3f}, fp_top1 {w.fp_top1.median():.3f}, "
          f"random {w.random.median():.3f}")


if __name__ == "__main__":
    main()
