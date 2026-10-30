"""V3b (PREREG.md Addendum D, EXPLORATORY): re-rank every V3 query's fingerprint top-200 with the V3 verifier's two
independent geometry scorers (scripts/verification_independent/v1_check.similarity, unchanged):
  'geo' = all heavy atoms of the lining residues, untyped; 'bb' = backbone N, CA, C, O + CB, untyped.
Status: first attempt, not independently verified.

Queries: the 999 valid V3 queries (results/v3_rerank/records.tsv.gz: q_site and validity only). Candidate lists are
recomputed from data/large/knn_idx.npy (v3_check.cand_list). Queries are scored in a seed-SEED_ORDER random order, so
any fully scored prefix is a random subset; the analysis uses all queries scored when it runs, and SUMMARY.txt states
whether that is all 999. Scores already computed by the V3 verification (data/large/v3_verif/rerank_scores.pkl, same
functions and candidate lists) are reused.
Top-1 = max score (NaN never chosen; ties -> better fingerprint rank). Classes: frozen classifier
(scripts/a2/common_a2.classify); fingerprint class from data/large/a2/fallback/nn_pairs.npz c1.
CIs: cluster bootstrap over query Ancestra root family (Sites.root_family), N_BOOT resamples, seed SEED_BOOT;
differences use the same resampling weights (paired).
Outputs: results/v3b_geometry_rerank/{SUMMARY.txt, composition.tsv, stats.tsv, top1.tsv.gz, v3b_composition.png};
per-pair scores data/large/v3b/scores.pkl.
Run: .venv/bin/python scripts/v3b_geometry_rerank/run_v3b.py [--score] [--analyze]   (default: both)
"""
import os
import pickle
import sys
import time
from multiprocessing import Pool

import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "scripts", "verification_independent"))
sys.path.insert(0, os.path.join(ROOT, "scripts", "v3_rerank"))
import v3_check as VC  # noqa: E402  (imports v1_check scorer and scripts/a2/common_a2)
import rerank_core as rc  # noqa: E402
from common_a2 import CLASS_NAMES, Sites, classify, load_classifier  # noqa: E402

P = VC.P
SEED_ORDER = 2       # coordinator: seed-2 random subset if time is short
SEED_BOOT = 0        # coordinator: bootstrap seed 0
N_BOOT = 1000        # coordinator: 1,000 resamples
N_PROC = 62          # 64-core node
CHUNK = VC.CHUNK
HOMOLOG = VC.HOMOLOG                                  # = V3 ALL_HOMOLOG
HOMOLOG_SF = HOMOLOG + ["same_fold_unclear"]          # coordinator: also report incl. same_fold_unclear
OUT = P("results", "v3b_geometry_rerank")
LARGE = P("data", "large", "v3b")
SCORES = os.path.join(LARGE, "scores.pkl")
SCORERS = ["geo", "bb"]


def setup():
    rec = pd.read_csv(P("results", "v3_rerank", "records.tsv.gz"), sep="\t",
                      usecols=["q_site", "valid", "fp_top1", "S_top1", "G_top1"])
    v = rec[rec.valid.astype(bool)].reset_index(drop=True)
    clf = load_classifier()
    sites = Sites(clf)
    knn = np.load(P("data", "large", "knn_idx.npy"), mmap_mode="r")
    cands = {int(a): VC.cand_list(sites, knn, int(a)) for a in v.q_site}
    assert all(len(cands[int(a)]) and cands[int(a)][0] == f for a, f in zip(v.q_site, v.fp_top1))
    order = np.random.default_rng(SEED_ORDER).permutation(v.q_site.to_numpy(np.int64))
    return v, clf, sites, cands, order


def score(cands, order):
    os.makedirs(LARGE, exist_ok=True)
    sc = pickle.load(open(SCORES, "rb")) if os.path.exists(SCORES) else {}
    prev = P("data", "large", "v3_verif", "rerank_scores.pkl")
    if os.path.exists(prev):
        for a, s in pickle.load(open(prev, "rb")).items():
            if a in cands and a not in sc and len(s) == len(cands[a]):
                sc[a] = s
    todo = [int(a) for a in order if int(a) not in sc]
    print(f"scored already {len(sc)}; to score {len(todo)}", flush=True)
    VC.V._tables()
    tasks = [(a, [int(x) for x in cands[a][s:s + CHUNK]]) for a in todo for s in range(0, len(cands[a]), CHUNK)]
    part = {a: np.full((len(cands[a]), 2), np.nan) for a in todo}
    left = {a: (len(cands[a]) + CHUNK - 1) // CHUNK for a in todo}
    t0, done = time.time(), 0
    with Pool(N_PROC) as pool:
        for a, cc, o in pool.imap_unordered(VC.score_chunk, tasks, chunksize=1):
            pos = {int(x): i for i, x in enumerate(cands[a])}
            for b, row in zip(cc, o):
                part[a][pos[b]] = row
            left[a] -= 1
            if left[a] == 0:
                sc[a] = part.pop(a); done += 1
                if done % 50 == 0 or done == len(todo):
                    pickle.dump(sc, open(SCORES + ".tmp", "wb")); os.replace(SCORES + ".tmp", SCORES)
                    print(f"{time.strftime('%H:%M:%S')} queries done {len(sc)} ({time.time() - t0:.0f} s)", flush=True)
    pickle.dump(sc, open(SCORES + ".tmp", "wb")); os.replace(SCORES + ".tmp", SCORES)


def analyze(v, clf, sites, cands, order):
    sc = pickle.load(open(SCORES, "rb"))
    use = [int(a) for a in order if int(a) in sc]
    full = len(use) == len(order)
    vv = v.set_index("q_site").loc[use].reset_index()
    rows = []
    for a in use:
        c, s = cands[a], sc[a]
        d = dict(q_site=a, n_cands=len(c))
        for j, nm in enumerate(SCORERS):
            ok = ~np.isnan(s[:, j])
            d[f"n_scored_{nm}"] = int(ok.sum())
            i = int(np.nonzero(ok)[0][np.argmax(s[ok, j])]) if ok.any() else -1  # first max -> better fp rank
            d[f"{nm}_top1"], d[f"{nm}_fprank"] = (int(c[i]), i + 1) if i >= 0 else (-1, -1)
        rows.append(d)
    t = vv.merge(pd.DataFrame(rows), on="q_site")
    t = t[(t.geo_top1 >= 0) & (t.bb_top1 >= 0)].reset_index(drop=True)
    q = t.q_site.to_numpy(np.int64)
    c1 = np.load(P("data", "large", "a2", "fallback", "nn_pairs.npz"))["c1"]
    names = np.array(CLASS_NAMES)
    t["fp_cls"] = names[c1[q]]
    views = {"fingerprint": "fp_cls"}
    for nm, col in [("heavy-atom geo", "geo_top1"), ("backbone+CB", "bb_top1"), ("V3 S_sup", "S_top1"),
                    ("V3 S_geo", "G_top1")]:
        cc = nm.replace(" ", "_").replace("+", "") + "_cls"
        t[cc] = names[classify(clf, q, t[col].to_numpy(np.int64))]
        views[nm] = cc
    t["cluster"] = sites.root_family[q]
    t.to_csv(os.path.join(OUT, "top1.tsv.gz"), sep="\t", index=False)

    comp = []
    for vw, col in views.items():
        tab, _, _ = rc.cluster_boot_shares(t[col], t.cluster, CLASS_NAMES, N_BOOT, SEED_BOOT)
        tab.insert(0, "view", vw); comp.append(tab)
        for lab, cats in [("ALL_HOMOLOG", HOMOLOG), ("HOMOLOG_incl_same_fold_unclear", HOMOLOG_SF)]:
            m, lo, hi = rc.cluster_boot_mean(t[col].isin(cats).to_numpy(), t.cluster, N_BOOT, SEED_BOOT)
            comp.append(pd.DataFrame([dict(view=vw, cls=lab, share=m, lo=lo, hi=hi, n=int(t[col].isin(cats).sum()))]))
    comp = pd.concat(comp, ignore_index=True)
    comp.to_csv(os.path.join(OUT, "composition.tsv"), sep="\t", index=False, float_format="%.4g")

    st = []
    fpcol = views["fingerprint"]
    un = t[t.fp_cls == "unrelated"]
    for vw, col in list(views.items())[1:]:
        for lab, cats in [("unrelated", ["unrelated"]), ("ALL_HOMOLOG", HOMOLOG),
                          ("HOMOLOG_incl_same_fold_unclear", HOMOLOG_SF)]:
            dlt = t[col].isin(cats).to_numpy(float) - t[fpcol].isin(cats).to_numpy(float)
            m, lo, hi = rc.cluster_boot_mean(dlt, t.cluster, N_BOOT, SEED_BOOT)
            st.append(dict(view=vw, stat=f"change in {lab} share vs fingerprint", n=len(t), value=m, lo=lo, hi=hi))
        top = {"heavy-atom geo": "geo_top1", "backbone+CB": "bb_top1", "V3 S_sup": "S_top1", "V3 S_geo": "G_top1"}[vw]
        m, lo, hi = rc.cluster_boot_mean((t[top] == t.fp_top1).to_numpy(), t.cluster, N_BOOT, SEED_BOOT)
        st.append(dict(view=vw, stat="P(top-1 == fingerprint top-1)", n=len(t), value=m, lo=lo, hi=hi))
        m, lo, hi = rc.cluster_boot_mean(un[col].isin(HOMOLOG).to_numpy(), un.cluster, N_BOOT, SEED_BOOT)
        st.append(dict(view=vw, stat="P(top-1 homologous | fingerprint top-1 unrelated)", n=len(un), value=m, lo=lo, hi=hi))
        if top in ("geo_top1", "bb_top1"):
            fr = t[top.replace("top1", "fprank")]
            st.append(dict(view=vw, stat="median fingerprint rank of top-1", n=len(t), value=float(fr.median()),
                           lo=np.nan, hi=np.nan))
            st.append(dict(view=vw, stat="median scored candidates", n=len(t),
                           value=float(t[f"n_scored_{top[:-5]}"].median()), lo=np.nan, hi=np.nan))
    st = pd.DataFrame(st)
    st.to_csv(os.path.join(OUT, "stats.tsv"), sep="\t", index=False, float_format="%.4g")
    plot(comp, os.path.join(OUT, "v3b_composition.png"), len(t))
    summary(comp, st, len(t), len(order), full)


def plot(comp, path, n):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    views = ["fingerprint", "heavy-atom geo", "backbone+CB", "V3 S_sup", "V3 S_geo"]
    cols = ["#9b9b9b", "#2e7d32", "#81c784", "#c0504d", "#4f81bd"]
    classes = [c for c in CLASS_NAMES if c != "same_protein"] + ["ALL_HOMOLOG"]
    fig, ax = plt.subplots(figsize=(11, 4.2))
    w = 0.16
    for j, (vw, colr) in enumerate(zip(views, cols)):
        g = comp[comp.view == vw].set_index("cls").loc[classes]
        x = np.arange(len(classes)) + (j - 2) * w
        ax.bar(x, g.share, w, color=colr, label=vw, yerr=[g.share - g.lo, g.hi - g.share], capsize=2,
               error_kw={"lw": 0.7})
    ax.set_xticks(np.arange(len(classes)))
    ax.set_xticklabels([c.replace("_", "\n", 1).replace("_", " ") for c in classes], fontsize=8)
    ax.set_ylabel("share of queries (95% cluster-bootstrap CI)")
    ax.legend(frameon=False, fontsize=8, ncol=5)
    ax.set_title(f"V3b (exploratory, not verified): class of top-1 within fingerprint top-200, n = {n} queries",
                 fontsize=9)
    fig.tight_layout(); fig.savefig(path, dpi=150); plt.close(fig)


def summary(comp, st, n, n_all, full):
    f = lambda r: f"{r.share:.3f} [{r.lo:.3f}, {r.hi:.3f}]"  # noqa: E731
    views = ["fingerprint", "heavy-atom geo", "backbone+CB", "V3 S_sup", "V3 S_geo"]
    L = ["V3b - full-scale geometry-only re-ranking of the fingerprint top-200 (PREREG.md Addendum D)",
         "STATUS: EXPLORATORY, first attempt, NOT independently verified. Post hoc relative to the original pre-registration.",
         "Script: scripts/v3b_geometry_rerank/run_v3b.py. Scorers: scripts/verification_independent/v1_check.similarity",
         "(unchanged): 'heavy-atom geo' = all lining heavy atoms, untyped; 'backbone+CB' = N, CA, C, O, CB, untyped",
         "(no residue identity apart from Gly lacking CB). CIs: 95 % cluster bootstrap over query Ancestra root family,",
         f"{N_BOOT} resamples, seed {SEED_BOOT}; changes are paired per query.",
         f"QUERIES: {n} analysed of {n_all} valid V3 queries" +
         (" (ALL)." if full else f" (INCOMPLETE: a seed-{SEED_ORDER} random subset; scoring did not finish)."), "",
         "TOP-1 CLASS COMPOSITION (share [CI]): " + " | ".join(views)]
    for c in [c for c in CLASS_NAMES if c != "same_protein"] + ["ALL_HOMOLOG", "HOMOLOG_incl_same_fold_unclear"]:
        L.append(f"  {c:31s} " + " | ".join(f(comp[(comp.view == vw) & (comp.cls == c)].iloc[0]) for vw in views))
    L += ["", "KEY STATISTICS (value [CI], n)"]
    for _, r in st.iterrows():
        ci = "" if np.isnan(r.lo) else f" [{r.lo:+.3f}, {r.hi:+.3f}]" if "change" in r.stat else f" [{r.lo:.3f}, {r.hi:.3f}]"
        L.append(f"  {r.view:15s} {r.stat}: {r.value:+.3f}{ci} (n {r.n})" if "change" in r.stat else
                 f"  {r.view:15s} {r.stat}: {r.value:.3f}{ci} (n {r.n})")
    bb = st[(st.view == "backbone+CB") & (st.stat == "change in ALL_HOMOLOG share vs fingerprint")].iloc[0]
    excl = bb.lo > 0 or bb.hi < 0
    L += ["", "ADDENDUM D INTERPRETATION (rule fixed before this run, quoted verbatim):",
          '  "if the backbone + Cβ change has a 95 % CI excluding 0, "residue-type circularity" cannot explain the shift,',
          '  and the unrelated-majority NN share is attributed in part to descriptor resolution; if the CI includes 0,',
          '  V3\'s S_geo reading stands."',
          f"  Backbone+CB change in ALL_HOMOLOG share: {bb.value:+.3f} [{bb.lo:+.3f}, {bb.hi:+.3f}] -> CI "
          f"{'EXCLUDES' if excl else 'INCLUDES'} 0.",
          ("  => Applied: \"residue-type circularity\" cannot explain the shift, and the unrelated-majority NN share is "
           "attributed in part to descriptor resolution." if excl else "  => Applied: V3's S_geo reading stands."),
          "", "CAVEATS",
          "  - Candidates are only the fingerprint top-200; sites outside it are not seen (lower bound on any change).",
          "  - Both scorers are heuristic optimisers (finite start rotations); pockets that fail to load are skipped.",
          "  - Classes from the frozen A2 fallback classifier; homolog = ortholog + paralogs + remote homolog."]
    open(os.path.join(OUT, "SUMMARY.txt"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    args = set(sys.argv[1:]) or {"--score", "--analyze"}
    v, clf, sites, cands, order = setup()
    if "--score" in args:
        score(cands, order)
    if "--analyze" in args:
        analyze(v, clf, sites, cands, order)
