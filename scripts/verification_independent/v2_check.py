"""Independent verification of V2 rarefaction (results/v2_rarefaction/SUMMARY.txt). First attempt.

Written without reading scripts/v2_rarefaction/. Re-implements, with numpy only (no GPU), the top-1 cross-protein
nearest-neighbour (NN) of every site restricted to a universe of k proteomes (proteome = taxid in sites.parquet):
  query sites = sites of proteins in the subset; for each query, walk its representative pocket row's kNN list
  (data/large/knn_idx.npy, exact top-200 over the full universe), map pocket rows -> sites (sites.member_rows),
  drop unmapped rows, same-protein sites and sites outside the subset; the first survivor is the top-1 NN.
  Queries with no survivor are "missing" and excluded from the denominator.
Class of (query, NN) from scripts/orthology/classify.py via scripts/a2/common_a2.load_classifier (fallback mode,
as in scripts/a2/04_nn_view.py). Unconstrained rule: k proteomes drawn uniformly without replacement.

Decomposition: for each subset also reports the k=46 (full-universe) class composition of the SAME query sites
("composition baseline"), so  share(subset) - share(full) = [share(subset) - baseline]  (rarefaction effect)
                                                         + [baseline - share(full)]     (query-mix effect).
And within the rarefaction effect: queries whose full-universe NN lies inside the subset keep it (unchanged); the
rest are re-assigned, and their class transition (full class -> subset class) is tabulated.
"""
import json
import os
import sys
import time

import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "scripts", "a2"))
os.environ["CUDA_VISIBLE_DEVICES"] = ""  # classifier is CPU-only here
from common_a2 import CLASS_NAMES, classify, load_classifier  # noqa: E402

SEED = 20261029            # verifier's own seed (agent used seed 0)
K_GRID = [5, 10, 20, 30]   # subset sizes to check, besides the full set
N_SUBSETS = 10             # subsets per k (task asked for at least 3)
CHUNK = 100_000
OUT = os.path.join(ROOT, "results", "v2_rarefaction", "verification_v2_check.tsv")
OUT_TR = os.path.join(ROOT, "results", "v2_rarefaction", "verification_v2_transitions.tsv")
REF = os.path.join(ROOT, "results", "a2", "nn_composition.tsv")


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def load():
    s = pd.read_parquet(os.path.join(ROOT, "data", "derived", "sites.parquet"),
                        columns=["site_id", "accession", "taxid", "member_rows", "rep_row"])
    prot = pd.factorize(s.accession)[0].astype(np.int64)
    tax = s.taxid.to_numpy(np.int64)
    mr = s.member_rows.to_numpy()
    rows = np.concatenate(mr)
    lens = np.fromiter((len(x) for x in mr), np.int64, len(mr))
    n_rows = len(pd.read_parquet(os.path.join(ROOT, "data", "large", "pocket_meta.parquet"), columns=["fragment"]))
    row2site = np.full(n_rows, -1, np.int64)
    row2site[rows] = np.repeat(np.arange(len(s)), lens)
    knn = np.load(os.path.join(ROOT, "data", "large", "knn_idx.npy"))
    assert knn.shape[0] == n_rows
    return s, prot, tax, row2site, s.rep_row.to_numpy(np.int64), knn


def top1(in_sub, prot, row2site, rep_row, knn):
    """Top-1 cross-protein in-subset neighbour site per site (-1 = none / query not in subset)."""
    n = len(prot)
    out = np.full(n, -1, np.int64)
    q_all = np.nonzero(in_sub)[0]
    for s in range(0, len(q_all), CHUNK):
        q = q_all[s:s + CHUNK]
        nb = row2site[knn[rep_row[q]]]                      # [c, 200]
        ok = nb >= 0
        nbc = np.where(ok, nb, 0)
        ok &= (prot[nbc] != prot[q][:, None]) & in_sub[nbc]
        has = ok.any(1)
        first = ok.argmax(1)
        out[q[has]] = nb[np.nonzero(has)[0], first[has]]
    return out


def shares(cls):
    c = np.bincount(cls, minlength=len(CLASS_NAMES)).astype(float)
    return c / c.sum()


def main():
    log("loading")
    s, prot, tax, row2site, rep_row, knn = load()
    clf = load_classifier()
    taxa = np.unique(tax)
    log("proteomes", len(taxa), "sites", len(s))
    rng = np.random.default_rng(SEED)
    subsets = [("full", len(taxa), 0, taxa)]
    for k in K_GRID:
        for i in range(N_SUBSETS):
            subsets.append(("subset", k, i, np.sort(rng.choice(taxa, k, replace=False))))

    # full universe
    full_nb = top1(np.ones(len(s), bool), prot, row2site, rep_row, knn)
    q = np.nonzero(full_nb >= 0)[0]
    full_cls = np.full(len(s), -1, np.int64)
    full_cls[q] = classify(clf, q, full_nb[q])
    log("full: with NN", len(q))

    rows, trans = [], []
    for kind, k, i, sub in subsets:
        in_sub = np.isin(tax, sub)
        if kind == "full":
            nb, cls = full_nb, full_cls
        else:
            nb = top1(in_sub, prot, row2site, rep_row, knn)
            qq = np.nonzero(nb >= 0)[0]
            cls = np.full(len(s), -1, np.int64)
            cls[qq] = classify(clf, qq, nb[qq])
        qs = np.nonzero(in_sub)[0]
        qh = qs[nb[qs] >= 0]
        sh = shares(cls[qh])
        base = shares(full_cls[qh[full_cls[qh] >= 0]])      # same queries, full-universe NN class
        kept = nb[qh] == full_nb[qh]
        r = dict(kind=kind, k=k, rep=i, taxids=",".join(map(str, sub)), n_query=len(qs), n_with_nn=len(qh),
                 missing_frac=1 - len(qh) / len(qs), frac_nn_unchanged=float(kept.mean()))
        for j, c in enumerate(CLASS_NAMES):
            r[c] = sh[j]
            r["base_" + c] = base[j]
        hom = ["ortholog", "paralog_same_species", "paralog_between_species", "remote_homolog", "same_fold_unclear"]
        r["homologous"] = sum(r[c] for c in hom)
        r["base_homologous"] = sum(r["base_" + c] for c in hom)
        rows.append(r)
        log(kind, k, i, f"hom {r['homologous']:.4f} unrel {r['unrelated']:.4f} base_hom {r['base_homologous']:.4f}"
            f" unchanged {r['frac_nn_unchanged']:.3f} missing {r['missing_frac']:.5f}")
        if kind != "full":
            ch = qh[~kept]
            fc = full_cls[ch]
            m = fc >= 0
            t = pd.crosstab(pd.Categorical([CLASS_NAMES[x] for x in fc[m]], CLASS_NAMES),
                            pd.Categorical([CLASS_NAMES[x] for x in cls[ch[m]]], CLASS_NAMES), dropna=False)
            t = (t / len(qh)).stack().rename("frac_of_queries").reset_index()
            t.columns = ["full_cls", "subset_cls", "frac_of_queries"]
            t["k"], t["rep"] = k, i
            trans.append(t)
    df = pd.DataFrame(rows)
    df.to_csv(OUT, sep="\t", index=False)
    pd.concat(trans).to_csv(OUT_TR, sep="\t", index=False)

    ref = pd.read_csv(REF, sep="\t")
    ref = ref[ref.view == "top1_raw"].set_index("cls")
    f = df[df.kind == "full"].iloc[0]
    diff = {c: float(f[c] - ref.loc[c, "share"]) for c in CLASS_NAMES}
    nd = {c: int(round(f[c] * f.n_with_nn)) - int(ref.loc[c, "n"]) for c in CLASS_NAMES}
    log("full vs nn_composition top1_raw share diff", json.dumps(diff))
    log("full vs nn_composition top1_raw count diff", json.dumps(nd))


if __name__ == "__main__":
    main()
