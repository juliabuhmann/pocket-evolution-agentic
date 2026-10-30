"""V3 (PREREG.md Addendum C, EXPLORATORY): re-rank each query's fingerprint top-200 cross-protein candidate sites by
the frozen V1 superposition score and compare the relationship-class composition of S-top-1 vs fingerprint top-1.

Status: exploratory, first attempt, not independently verified.
Queries: seed-0 uniform sample of N_QUERIES sites from ALL sites of data/derived/sites.parquet.
Candidates: the query's representative pocket row's top-200 kNN rows (data/large/knn_idx.npy) mapped to sites,
same-protein and repeated sites dropped, kNN order kept (same rule as scripts/a2/04_nn_view.neighbour_sites and
scripts/a2y/03_ortholog_site_rank.py). Fingerprint top-1 = first candidate (checked against A2 nn_pairs b1).
Scores: S_sup (scripts/v1_orthogonal/pocketsim.py, unchanged) and its untyped geometry-only variant S_geo (all
side-chain pseudo-atoms one type; as in scripts/v1_orthogonal/sensitivity_v1.py). Pockets extracted as in V1
(run_v1.load_pockets), cache data/large/v3/pockets.pkl (seeded from the V1 cache).
Re-ranking: scripts/v3_rerank/rerank_core.rerank_top1 (NaN never chosen, ties -> better fingerprint rank).
Classes: frozen A2 fallback classifier (scripts/a2/common_a2.classify), class names as in results/a2/nn_composition.tsv.
CIs: cluster bootstrap over query root family (Sites.root_family), N_BOOT, seed 0; class-share differences use the
same (paired) bootstrap weights.
Re-ranking within the fingerprint top-200 is a lower bound on any change (Addendum C).
Outputs: results/v3_rerank/{records.tsv.gz, composition.tsv, stats.tsv, v3_composition.png, SUMMARY.txt}
Run: .venv/bin/python scripts/v3_rerank/run_v3.py   (--plot-only redraws the PNG from composition.tsv)
"""
import os
import shutil
import sys
import time
from multiprocessing import Pool

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
P = lambda *a: os.path.join(ROOT, *a)  # noqa: E731
sys.path.insert(0, HERE); sys.path.insert(0, P("scripts", "v1_orthogonal"))
import pocketsim as ps  # noqa: E402
import rerank_core as rc  # noqa: E402
import run_v1  # noqa: E402  (V1 pocket extraction; imports scripts/a2/common_a2)

ca2 = run_v1.ca2
SEED = 0                 # Addendum C: seed 0
N_QUERIES = 1000         # Addendum C: <= 1,000 query sites
KNN_K = 200              # width of the stored kNN lists
N_PROC = 56              # CPU processes (64-core node, shared)
N_BOOT = ca2.N_BOOT
OUT = P("results", "v3_rerank"); LARGE = P("data", "large", "v3")
HOMOLOG = ["ortholog", "paralog_same_species", "paralog_between_species", "remote_homolog"]
os.makedirs(OUT, exist_ok=True); os.makedirs(LARGE, exist_ok=True)
log = ca2.log
_POCK = {}


def candidate_lists(S, q):
    knn = np.load(P("data", "large", "knn_idx.npy"), mmap_mode="r")
    assert knn.shape[1] == KNN_K
    rows = np.asarray(knn[S.rep_row[q]]).astype(np.int64)
    nb = S.row2site[rows]
    out = []
    for i in range(len(q)):
        x = nb[i]
        x = x[(x >= 0) & (S.prot[np.maximum(x, 0)] != S.prot[q[i]])]
        _, first = np.unique(x, return_index=True)
        out.append(x[np.sort(first)])
    return out


def _untyped(X):
    return {**X, "t": np.zeros_like(X["t"])}


def _score_query(args):
    q, cands = args
    A = _POCK.get(q)
    st = np.full(len(cands), np.nan); sg = np.full(len(cands), np.nan)
    if A is None:
        return st, sg
    Au = _untyped(A)
    for k, b in enumerate(cands):
        B = _POCK.get(int(b))
        if B is None:
            continue
        st[k] = ps.s_sup(A, B, SEED)
        sg[k] = ps.s_sup(Au, _untyped(B), SEED)
    return st, sg


def plot(comp, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    views = ["fingerprint top-1", "S_sup top-1", "S_geo top-1"]
    cols = {"fingerprint top-1": "#9b9b9b", "S_sup top-1": "#c0504d", "S_geo top-1": "#4f81bd"}
    classes = [c for c in ca2.CLASS_NAMES if c != "same_protein"]
    fig, ax = plt.subplots(figsize=(10, 4.2))
    w = 0.27
    for j, v in enumerate(views):
        g = comp[comp.view == v].set_index("cls").loc[classes]
        x = np.arange(len(classes)) + (j - 1) * w
        ax.bar(x, g.share, w, color=cols[v], label=v,
               yerr=[g.share - g.lo, g.hi - g.share], capsize=2, error_kw={"lw": 0.8})
    ax.set_xticks(np.arange(len(classes))); ax.set_xticklabels([c.replace("_", "\n", 1).replace("_", " ") for c in classes], fontsize=8)
    ax.set_ylabel("share of queries (95% cluster-bootstrap CI)")
    ax.legend(frameon=False, fontsize=8)
    ax.set_title("V3 (exploratory, not verified): class of top-1 within the fingerprint top-200, re-ranked by S",
                 fontsize=9)
    fig.tight_layout(); fig.savefig(path, dpi=150); plt.close(fig)


def main():
    global _POCK
    t0 = time.time()
    clf = ca2.load_classifier()
    S = ca2.Sites(clf)
    rng = np.random.default_rng(SEED)
    q = np.sort(rng.choice(S.n, size=min(N_QUERIES, S.n), replace=False))
    cands = candidate_lists(S, q)
    z = np.load(P("data", "large", "a2", "fallback", "nn_pairs.npz"))  # A2 top-1 table (scripts/a2/04_nn_view.py)
    b1, c1 = z["b1"], z["c1"]
    first = np.array([c[0] if len(c) else -1 for c in cands])
    agree = float((first == b1[q]).mean())
    log(f"queries {len(q)}; median candidates {np.median([len(c) for c in cands]):.0f}; "
        f"fingerprint top-1 == A2 b1 in {agree:.4f}")
    # pockets (V1 extraction code; cache seeded from V1)
    run_v1.LARGE = LARGE; run_v1.N_PROC = N_PROC
    v1c, v3c = P("data", "large", "v1", "pockets.pkl"), os.path.join(LARGE, "pockets.pkl")
    if not os.path.exists(v3c) and os.path.exists(v1c):
        shutil.copy(v1c, v3c)
    need = set(q.tolist()) | {int(b) for c in cands for b in c}
    _POCK = run_v1.load_pockets(sorted(need))
    log(f"pockets: {sum(_POCK.get(x) is not None for x in need):,}/{len(need):,} available; scoring "
        f"{sum(len(c) for c in cands):,} pairs x 2 scores")
    with Pool(N_PROC) as pool:
        sc = pool.map(_score_query, [(int(a), c) for a, c in zip(q, cands)], chunksize=1)
    rec = []
    for i, (a, c) in enumerate(zip(q, cands)):
        st, sg = sc[i]
        r = np.arange(1, len(c) + 1)
        it, ig = rc.rerank_top1(st, r), rc.rerank_top1(sg, r)
        rec.append(dict(q_site=int(a), n_cands=len(c), n_scored=int((~np.isnan(st)).sum()),
                        fp_top1=int(c[0]) if len(c) else -1, S_top1=int(c[it]) if it >= 0 else -1,
                        S_top1_fprank=it + 1 if it >= 0 else -1, S_top1_score=st[it] if it >= 0 else np.nan,
                        S_fp_top1_score=st[0] if len(c) else np.nan,
                        G_top1=int(c[ig]) if ig >= 0 else -1, G_top1_fprank=ig + 1 if ig >= 0 else -1,
                        G_top1_score=sg[ig] if ig >= 0 else np.nan))
    d = pd.DataFrame(rec)
    d["cluster"] = S.root_family[d.q_site]
    d["valid"] = (d.S_top1 >= 0) & (d.G_top1 >= 0) & (d.fp_top1 >= 0)
    v = d[d.valid].copy()
    for col, name in [("fp_top1", "fp_cls"), ("S_top1", "S_cls"), ("G_top1", "G_cls")]:
        v[name] = np.array(ca2.CLASS_NAMES)[ca2.classify(clf, v.q_site.to_numpy(np.int64), v[col].to_numpy(np.int64))]
    v["a2_c1"] = np.array(ca2.CLASS_NAMES)[c1[v.q_site]]
    d = d.merge(v[["q_site", "fp_cls", "S_cls", "G_cls", "a2_c1"]], on="q_site", how="left")
    d.to_csv(os.path.join(OUT, "records.tsv.gz"), sep="\t", index=False, float_format="%.5f")

    comp, Bs = [], {}
    for view, col in [("fingerprint top-1", "fp_cls"), ("S_sup top-1", "S_cls"), ("S_geo top-1", "G_cls")]:
        t, B, _ = rc.cluster_boot_shares(v[col], v.cluster, ca2.CLASS_NAMES, N_BOOT, SEED)
        t.insert(0, "view", view); comp.append(t); Bs[view] = B
        hom = v[col].isin(HOMOLOG).to_numpy()
        m, lo, hi = rc.cluster_boot_mean(hom, v.cluster, N_BOOT, SEED)
        comp.append(pd.DataFrame([dict(view=view, cls="ALL_HOMOLOG", share=m, lo=lo, hi=hi, n=int(hom.sum()))]))
    comp = pd.concat(comp, ignore_index=True)
    for view in ["S_sup top-1", "S_geo top-1"]:  # paired differences vs fingerprint (same bootstrap weights)
        D = Bs[view] - Bs["fingerprint top-1"]
        pt = comp[comp.view == view].share.to_numpy()[:len(ca2.CLASS_NAMES)] - \
            comp[comp.view == "fingerprint top-1"].share.to_numpy()[:len(ca2.CLASS_NAMES)]
        comp = pd.concat([comp, pd.DataFrame({"view": f"{view} minus fingerprint", "cls": ca2.CLASS_NAMES, "share": pt,
                                              "lo": np.percentile(D, 2.5, 0), "hi": np.percentile(D, 97.5, 0),
                                              "n": np.nan})], ignore_index=True)
    comp.to_csv(os.path.join(OUT, "composition.tsv"), sep="\t", index=False, float_format="%.4g")

    st_rows = []
    un = v[v.fp_cls == "unrelated"]
    for lab, col, pre in [("S_sup", "S_cls", "S"), ("S_geo", "G_cls", "G")]:
        m, lo, hi = rc.cluster_boot_mean(un[col].isin(HOMOLOG).to_numpy(), un.cluster, N_BOOT, SEED)
        st_rows.append(dict(stat=f"P({lab}-top1 homologous | fingerprint top-1 unrelated)", n=len(un), value=m, lo=lo, hi=hi))
        m, lo, hi = rc.cluster_boot_mean(un[col].isin(["unrelated"]).to_numpy(), un.cluster, N_BOOT, SEED)
        st_rows.append(dict(stat=f"P({lab}-top1 unrelated | fingerprint top-1 unrelated)", n=len(un), value=m, lo=lo, hi=hi))
        fr = v[f"{pre}_top1_fprank"].to_numpy(float)
        m, lo, hi = rc.cluster_boot_mean(fr, v.cluster, N_BOOT, SEED)
        st_rows.append(dict(stat=f"mean fingerprint rank of {lab}-top1", n=len(v), value=m, lo=lo, hi=hi))
        st_rows.append(dict(stat=f"median fingerprint rank of {lab}-top1", n=len(v), value=float(np.median(fr)),
                            lo=np.nan, hi=np.nan))
        same = (v[f"{pre}_top1"] == v.fp_top1).to_numpy()
        m, lo, hi = rc.cluster_boot_mean(same, v.cluster, N_BOOT, SEED)
        st_rows.append(dict(stat=f"P({lab}-top1 == fingerprint top-1)", n=len(v), value=m, lo=lo, hi=hi))
    st_rows += [dict(stat="queries sampled", n=len(d), value=len(d), lo=np.nan, hi=np.nan),
                dict(stat="queries valid (query pocket + >=1 scored candidate)", n=len(v), value=len(v), lo=np.nan, hi=np.nan),
                dict(stat="median candidates per query", n=len(d), value=float(d.n_cands.median()), lo=np.nan, hi=np.nan),
                dict(stat="median scored candidates per query", n=len(d), value=float(d.n_scored.median()), lo=np.nan, hi=np.nan),
                dict(stat="fingerprint top-1 == A2 nn_pairs b1", n=len(q), value=agree, lo=np.nan, hi=np.nan),
                dict(stat="fingerprint top-1 class == A2 c1 (valid queries)", n=len(v),
                     value=float((v.fp_cls == v.a2_c1).mean()), lo=np.nan, hi=np.nan),
                dict(stat="runtime_s", n=0, value=time.time() - t0, lo=np.nan, hi=np.nan)]
    stats = pd.DataFrame(st_rows)
    stats.to_csv(os.path.join(OUT, "stats.tsv"), sep="\t", index=False, float_format="%.4g")
    plot(comp, os.path.join(OUT, "v3_composition.png"))
    write_summary(comp, stats)


def write_summary(comp, stats):
    f = lambda r: f"{r.share:.3f} [{r.lo:.3f}, {r.hi:.3f}]"  # noqa: E731
    L = ["V3 - re-ranking the fingerprint top-200 by the frozen V1 superposition score (PREREG.md Addendum C)",
         "STATUS: EXPLORATORY, first attempt, NOT independently verified. Post hoc relative to the original pre-registration.",
         "Scripts: scripts/v3_rerank/ (test_rerank.py -> run_v3.py); seed 0; CIs = 95 % cluster bootstrap over query",
         "root family (1,000). Re-ranking within the fingerprint top-200 is a LOWER BOUND on any change.", "",
         "COUNTS"] + [f"  {r.stat}: {r.value:.4g}" for _, r in stats.iterrows() if np.isnan(r.lo)]
    L += ["", "TOP-1 CLASS COMPOSITION (share [CI]):  fingerprint | S_sup | S_geo | S_sup - fingerprint | S_geo - fingerprint"]
    views = ["fingerprint top-1", "S_sup top-1", "S_geo top-1", "S_sup top-1 minus fingerprint",
             "S_geo top-1 minus fingerprint"]
    for c in ca2.CLASS_NAMES + ["ALL_HOMOLOG"]:
        parts = []
        for vw in views:
            r = comp[(comp.view == vw) & (comp.cls == c)]
            parts.append(f(r.iloc[0]) if len(r) else "-")
        L.append(f"  {c:24s} " + " | ".join(parts))
    L += ["", "KEY STATISTICS"] + [f"  {r.stat}: {r.value:.3f} [{r.lo:.3f}, {r.hi:.3f}] (n {r.n})"
                                   for _, r in stats.iterrows() if not np.isnan(r.lo)]
    L += ["", "CAVEATS",
          "  - Candidates are only the fingerprint top-200 (site level); S-nearest sites outside it are not seen.",
          "  - S_sup's typed side-chain term rewards conserved residue identity, which favours homologs; S_geo removes it.",
          "  - S optimum is heuristic (finite seeds); candidates with unavailable pockets are skipped (n_scored).",
          "  - Classes from the frozen A2 fallback classifier; homolog = ortholog, paralogs (same/between species),",
          "    remote homolog. Queries are a uniform sample of all sites (not A2Y-conditioned).",
          "", "TOY TESTS (results/v3_rerank/toy_tests.txt)", open(os.path.join(OUT, "toy_tests.txt")).read().strip()]
    open(os.path.join(OUT, "SUMMARY.txt"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    if "--plot-only" in sys.argv:  # redraw the PNG from results/v3_rerank/composition.tsv
        plot(pd.read_csv(os.path.join(OUT, "composition.tsv"), sep="\t"), os.path.join(OUT, "v3_composition.png"))
    else:
        main()
