"""Independent verification of V3 (PREREG.md Addendum C) - first attempt, not itself independently verified.

V3 stored only per-query top-1 site IDs and their scores (results/v3_rerank/records.tsv.gz); no per-pair score table
for all 200 candidates exists. This check therefore uses from V3 only: q_site, fp_top1, S_top1, G_top1, the stored
top-1 scores and fingerprint ranks. All class labels, candidate lists, bootstrap CIs and the geometry re-ranking are
recomputed here.

1. Composition: class labels derived here - fingerprint top-1 from data/large/a2/fallback/nn_pairs.npz (c1, after
   checking fp_top1 == b1), S_sup/S_geo top-1 from the frozen classifier (scripts/a2/common_a2.classify, as in
   scripts/a2/04_nn_view.py). Candidate lists recomputed from data/large/knn_idx.npy (as in v1_check.eligibility) to
   check fp_top1 = first candidate and the stored fingerprint ranks. Cluster bootstrap (query root family), seed SEED.
2. Spot check: N_SPOT random (query, candidate) pairs (seed SEED) from the recomputed candidate lists; S_sup and S_geo
   recomputed with the frozen V1 code (scripts/v1_orthogonal/pocketsim.py, V3 pocket cache) and compared (Spearman)
   with the independent heavy-atom Gaussian-overlap scorer of scripts/verification_independent/v1_check.py
   (variants 'geo' = untyped heavy atoms, 'bb' = backbone+CB untyped). Also re-scores the stored S_top1/G_top1 values.
3. Independent re-ranking: N_RERANK random valid queries (seed SEED); all candidates of the recomputed top-200 scored
   with v1_check.similarity ('geo' and 'bb'); top-1 = max score (NaN never chosen, ties -> better fingerprint rank);
   class shares with cluster-bootstrap CIs and paired differences vs the fingerprint top-1 on the same queries.
Outputs: data/large/v3_verif/{spot.tsv, rerank_scores.pkl, rerank_top1.tsv}; stdout used for
results/v3_rerank/VERIFICATION.txt.
Run: .venv/bin/python scripts/verification_independent/v3_check.py
"""
import os
import pickle
import sys
import time
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts", "v1_orthogonal"))
import v1_check as V  # noqa: E402  independent heavy-atom scorer (also sets up scripts/a2, scripts/sites paths)
from common_a2 import CLASS_NAMES, Sites, classify, load_classifier  # noqa: E402


def P(*a):
    return os.path.join(ROOT, *a)


SEED = 2            # task instruction: seed 2
N_SPOT = 40         # task instruction: 40 random (query, candidate) pairs
N_RERANK = 120      # task instruction: >= 100 queries
CHUNK = 20          # candidates per worker task
N_PROC = 56
N_BOOT = 2000
HOMOLOG = ["ortholog", "paralog_same_species", "paralog_between_species", "remote_homolog"]
OUT = P("data", "large", "v3_verif")


def cand_list(sites, knn, q):
    nb = sites.row2site[np.asarray(knn[sites.rep_row[q]], np.int64)]
    nb = nb[(nb >= 0) & (sites.prot[np.maximum(nb, 0)] != sites.prot[q])]
    _, first = np.unique(nb, return_index=True)
    return nb[np.sort(first)]


def boot_share(labels, cl, cats, rng, ref=None):
    """Share of labels in cats, cluster bootstrap 95% CI; if ref given, also paired difference (labels - ref)."""
    x = np.isin(labels, cats).astype(float)
    r = None if ref is None else np.isin(ref, cats).astype(float)
    uc = np.unique(cl)
    idx = {c: np.where(cl == c)[0] for c in uc}
    bs, bd = [], []
    for _ in range(N_BOOT):
        pick = np.concatenate([idx[c] for c in rng.choice(uc, len(uc))])
        bs.append(x[pick].mean())
        if r is not None:
            bd.append(x[pick].mean() - r[pick].mean())
    out = [x.mean(), np.percentile(bs, 2.5), np.percentile(bs, 97.5)]
    if r is not None:
        out += [x.mean() - r.mean(), np.percentile(bd, 2.5), np.percentile(bd, 97.5)]
    return out


def fmt(v):
    s = f"{v[0]:.3f} [{v[1]:.3f}, {v[2]:.3f}]"
    if len(v) > 3:
        s += f"  diff vs fp {v[3]:+.3f} [{v[4]:+.3f}, {v[5]:+.3f}]"
    return s


_PQ = {}


def score_chunk(args):
    q, cands = args
    out = np.full((len(cands), 2), np.nan)
    try:
        if q not in _PQ:
            _PQ.clear()
            _PQ[q] = V.pocket(q)
        A = _PQ[q]
    except Exception:
        return q, cands, out
    for k, b in enumerate(cands):
        try:
            B = V.pocket(int(b))
            out[k, 0] = V.similarity(A["geo"], B["geo"])
            out[k, 1] = V.similarity(A["bb"], B["bb"])
        except Exception:
            pass
    return q, cands, out


def main():
    t0 = time.time()
    os.makedirs(OUT, exist_ok=True)
    rec = pd.read_csv(P("results", "v3_rerank", "records.tsv.gz"), sep="\t",
                      usecols=["q_site", "n_cands", "fp_top1", "S_top1", "S_top1_fprank", "S_top1_score",
                               "G_top1", "G_top1_fprank", "G_top1_score"])  # IDs/scores only, no class labels
    clf = load_classifier()
    sites = Sites(clf)  # attaches root_family (bootstrap cluster)
    knn = np.load(P("data", "large", "knn_idx.npy"), mmap_mode="r")
    z = np.load(P("data", "large", "a2", "fallback", "nn_pairs.npz"))
    b1, c1 = z["b1"], z["c1"]
    q = rec.q_site.to_numpy(np.int64)
    cands = {int(x): cand_list(sites, knn, int(x)) for x in q}

    # ---------------- 1. composition from own labels
    print("1. COMPOSITION FROM OWN LABELS")
    rng0 = np.random.default_rng(0)
    print(f"  query sample reproduces seed-0 choice: "
          f"{np.array_equal(np.sort(rng0.choice(sites.n, size=1000, replace=False)), np.sort(q))}")
    v = rec[(rec.fp_top1 >= 0) & (rec.S_top1 >= 0) & (rec.G_top1 >= 0)].copy()
    qv = v.q_site.to_numpy(np.int64)
    chk_first = np.mean([len(cands[a]) and cands[a][0] == f for a, f in zip(qv, v.fp_top1)])
    chk_b1 = np.mean(b1[qv] == v.fp_top1.to_numpy())
    chk_ncand = np.mean([len(cands[a]) == n for a, n in zip(qv, v.n_cands)])

    def rank_ok(col, rcol):
        return np.mean([(np.where(cands[a] == s)[0][:1] + 1).tolist() == [r]
                        for a, s, r in zip(qv, v[col], v[rcol])])
    print(f"  valid queries {len(v)}; fp_top1 == recomputed first candidate {chk_first:.4f}; fp_top1 == nn_pairs b1 "
          f"{chk_b1:.4f}; n_cands matches {chk_ncand:.4f}; S_top1 rank matches {rank_ok('S_top1', 'S_top1_fprank'):.4f}; "
          f"G_top1 rank matches {rank_ok('G_top1', 'G_top1_fprank'):.4f}")
    lab = {"fingerprint": np.array(CLASS_NAMES)[c1[qv]],
           "S_sup": np.array(CLASS_NAMES)[classify(clf, qv, v.S_top1.to_numpy(np.int64))],
           "S_geo": np.array(CLASS_NAMES)[classify(clf, qv, v.G_top1.to_numpy(np.int64))]}
    fp_re = np.array(CLASS_NAMES)[classify(clf, qv, v.fp_top1.to_numpy(np.int64))]
    print(f"  fingerprint class: nn_pairs c1 == classifier(q, fp_top1) {np.mean(fp_re == lab['fingerprint']):.4f}")
    cl = sites.root_family[qv]
    for name, cats in [("unrelated", ["unrelated"]), ("homologous", HOMOLOG), ("undetermined", ["undetermined"])]:
        for view in ("fingerprint", "S_sup", "S_geo"):
            ref = None if view == "fingerprint" else lab["fingerprint"]
            print(f"  {name:12s} {view:11s} {fmt(boot_share(lab[view], cl, cats, np.random.default_rng(SEED), ref))}")
    allf = pd.DataFrame({k: pd.Series(x).value_counts(normalize=True) for k, x in lab.items()}).fillna(0)
    print("  all classes:\n" + allf.round(3).to_string())

    # ---------------- 2. spot check
    print("\n2. SPOT CHECK (frozen V1 S_sup/S_geo vs independent heavy-atom scorer)")
    import pocketsim as ps
    pk = pickle.load(open(P("data", "large", "v3", "pockets.pkl"), "rb"))
    rng = np.random.default_rng(SEED)
    spot = []
    for a in rng.choice(qv, N_SPOT, replace=False):
        c = cands[int(a)]
        k = int(rng.integers(len(c)))
        spot.append((int(a), int(c[k]), k + 1))

    def untyped(X):
        return {**X, "t": np.zeros_like(X["t"])}
    rows = []
    for a, b, r in spot:
        A, B = pk.get(a), pk.get(b)
        ss = ps.s_sup(A, B, 0) if A is not None and B is not None else np.nan
        sg = ps.s_sup(untyped(A), untyped(B), 0) if A is not None and B is not None else np.nan
        rows.append(dict(q_site=a, cand=b, fp_rank=r, S_sup=ss, S_geo=sg))
    with Pool(min(N_PROC, N_SPOT)) as pool:
        res = pool.map(score_chunk, [(a, [b]) for a, b, _ in spot])
    sp = pd.DataFrame(rows)
    sp["indep_geo"] = [x[2][0, 0] for x in res]
    sp["indep_bb"] = [x[2][0, 1] for x in res]
    sp.to_csv(os.path.join(OUT, "spot.tsv"), sep="\t", index=False)
    ok = sp.notna().all(1)
    print(f"  pairs {len(sp)}; complete {int(ok.sum())}")
    for a_ in ("indep_geo", "indep_bb"):
        for b_ in ("S_geo", "S_sup"):
            rho, p = spearmanr(sp.loc[ok, a_], sp.loc[ok, b_])
            print(f"  Spearman {a_} vs {b_}: rho {rho:.3f} (p {p:.2g})")
    rho, p = spearmanr(sp.loc[ok, "S_geo"], sp.loc[ok, "S_sup"])
    print(f"  Spearman S_geo vs S_sup: rho {rho:.3f} (p {p:.2g})")
    # re-score stored top-1 values with the frozen code (reproducibility of V3's own numbers)
    sub = v.sample(N_SPOT, random_state=SEED)
    dS = [abs(ps.s_sup(pk[a], pk[b], 0) - s) for a, b, s in zip(sub.q_site, sub.S_top1, sub.S_top1_score)]
    dG = [abs(ps.s_sup(untyped(pk[a]), untyped(pk[b]), 0) - s) for a, b, s in zip(sub.q_site, sub.G_top1, sub.G_top1_score)]
    print(f"  stored top-1 scores re-scored with frozen code ({N_SPOT} queries): max |diff| S_sup {max(dS):.2g}, "
          f"S_geo {max(dG):.2g}")
    del pk

    # ---------------- 3. independent geometry-only re-ranking
    print(f"\n3. INDEPENDENT GEOMETRY RE-RANKING ({N_RERANK} queries, seed {SEED})")
    rq = np.sort(np.random.default_rng(SEED).choice(qv, N_RERANK, replace=False))
    V._tables()
    tasks = [(int(a), [int(x) for x in cands[int(a)][s:s + CHUNK]]) for a in rq
             for s in range(0, len(cands[int(a)]), CHUNK)]
    sc = {int(a): np.full((len(cands[int(a)]), 2), np.nan) for a in rq}
    with Pool(N_PROC) as pool:
        for a, cc, o in pool.imap_unordered(score_chunk, tasks, chunksize=1):
            pos = {int(x): i for i, x in enumerate(cands[a])}
            for b, row in zip(cc, o):
                sc[a][pos[b]] = row
    pickle.dump(sc, open(os.path.join(OUT, "rerank_scores.pkl"), "wb"))
    top = []
    for a in rq:
        c, s = cands[int(a)], sc[int(a)]
        d = dict(q_site=int(a), n_cands=len(c), n_scored_geo=int((~np.isnan(s[:, 0])).sum()))
        for j, nm in enumerate(("geo", "bb")):
            ok_ = ~np.isnan(s[:, j])
            if ok_.any():
                i = int(np.nonzero(ok_)[0][np.argmax(s[ok_, j])])  # argmax returns first max -> better fp rank on ties
                d[f"{nm}_top1"], d[f"{nm}_fprank"] = int(c[i]), i + 1
            else:
                d[f"{nm}_top1"], d[f"{nm}_fprank"] = -1, -1
        top.append(d)
    top = pd.DataFrame(top).merge(v[["q_site", "fp_top1", "S_top1", "G_top1"]], on="q_site")
    top = top[(top.geo_top1 >= 0) & (top.bb_top1 >= 0)]
    tq = top.q_site.to_numpy(np.int64)
    L = {"fingerprint": np.array(CLASS_NAMES)[c1[tq]]}
    for nm, col in [("indep_geo", "geo_top1"), ("indep_bb", "bb_top1"), ("V3 S_sup", "S_top1"), ("V3 S_geo", "G_top1")]:
        L[nm] = np.array(CLASS_NAMES)[classify(clf, tq, top[col].to_numpy(np.int64))]
        top[nm.replace(" ", "_") + "_cls"] = L[nm]
    top["fp_cls"] = L["fingerprint"]
    top.to_csv(os.path.join(OUT, "rerank_top1.tsv"), sep="\t", index=False)
    print(f"  queries with >=1 scored candidate {len(top)}; median scored candidates {top.n_scored_geo.median():.0f}; "
          f"median fp rank of indep_geo top-1 {top.geo_fprank.median():.0f}; P(indep_geo top-1 == fp top-1) "
          f"{np.mean(top.geo_top1 == top.fp_top1):.3f}; P(indep_geo top-1 == V3 S_geo top-1) "
          f"{np.mean(top.geo_top1 == top.G_top1):.3f}")
    cl = sites.root_family[tq]
    for name, cats in [("unrelated", ["unrelated"]), ("homologous", HOMOLOG)]:
        for view in L:
            ref = None if view == "fingerprint" else L["fingerprint"]
            print(f"  {name:10s} {view:11s} {fmt(boot_share(L[view], cl, cats, np.random.default_rng(SEED), ref))}")
    print(f"\nruntime {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
