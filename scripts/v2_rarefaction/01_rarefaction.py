"""V2 (PREREG Addendum B): universe-size dependence of the top-1 cross-protein NN class composition (rarefaction).

Proteome = taxid in data/derived/sites.parquet. For each k in K_GRID and each of N_SUBSETS random proteome subsets
(seed SEED; k = all proteomes is a single full set), queries and candidate neighbours are restricted to in-subset
proteomes; each in-subset query site's top-1 cross-protein neighbour is the first in-subset site in its top-200
cross-protein distinct neighbour list, built with neighbour_sites() of scripts/a2/04_nn_view.py (same pocket->site
mapping, same-protein and repeated-site removal) from data/large/knn_idx.npy. Queries with no in-subset neighbour in
the list are counted as missing. Pairs are classified with the frozen classifier (scripts/orthology/classify.py via
scripts/a2/common_a2.load_classifier, A2_MODE as in the published NN view, default fallback).
Two subset rules: "constrained" (each domain with >= MIN_PER_DOMAIN proteomes overall has >= MIN_PER_DOMAIN in the
subset; PREREG "where possible") and "unconstrained" (uniform k-subsets).
Shares are raw per query site (as nn_composition.tsv view top1_raw), denominator = queries with an in-subset NN.

Outputs: results/v2_rarefaction/{subsets.tsv, per_subset.tsv, per_subset_domain.tsv, reproduction_k46.tsv, meta.json}
Status: first attempt, not independently verified.
"""
import importlib.util
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "scripts", "a2"))
sys.path.insert(0, HERE)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from common_a2 import CLASS_NAMES, MODE, P, Sites, classify, load_classifier, log, write_json  # noqa: E402
from v2lib import first_in_subset, sample_subsets  # noqa: E402

K_GRID = [5, 10, 20, 30, 46]  # PREREG Addendum B V2
N_SUBSETS = 10  # PREREG Addendum B V2
SEED = 0  # PREREG Addendum B V2
MIN_PER_DOMAIN = 2  # PREREG Addendum B V2 subset rule
KNN_DEPTH = 200  # width of data/large/knn_idx.npy (checked below)
HOMOLOGOUS = ["ortholog", "paralog_same_species", "paralog_between_species", "remote_homolog", "same_fold_unclear"]
STRICT = [c for c in HOMOLOGOUS if c != "same_fold_unclear"]
OUT = P("results", "v2_rarefaction")
LARGE_V2 = P("data", "large", "v2_rarefaction")
REF = P("results", "a2", "nn_composition.tsv")


def load_nn_view():
    spec = importlib.util.spec_from_file_location("nn_view", P("scripts", "a2", "04_nn_view.py"))
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


def domains_of_taxids(taxids):
    """Domain (NCBI superkingdom/domain rank) per taxid, following scripts/a2x/a2x_nn_strata.py (merged.dmp)."""
    nodes = pd.read_csv(P("data/raw/ncbi_taxdump/nodes.dmp"), sep=r"\t\|\t?", engine="python", header=None,
                        usecols=[0, 1, 2], names=["t", "p", "r"]).astype({"t": int, "p": int})
    par = dict(zip(nodes.t, nodes.p)); rank = dict(zip(nodes.t, nodes.r.str.strip()))
    names = {}
    for line in open(P("data/raw/ncbi_taxdump/names.dmp")):
        f = [x.strip() for x in line.split("|")]
        if f[3] == "scientific name":
            names[int(f[0])] = f[1]
    merged = {}
    for line in open(P("data/raw/ncbi_taxdump/merged.dmp")):
        f = [x.strip() for x in line.split("|")]
        merged[int(f[0])] = int(f[1])
    out = []
    for t in taxids:
        t = merged.get(int(t), int(t)); d = None; seen = set()
        while t in par and t != 1 and t not in seen:
            seen.add(t)
            if rank[t] in ("superkingdom", "domain"):
                d = t; break
            t = par[t]
        out.append(names.get(d, "unresolved"))
    return np.array(out, dtype=object)


def shares(cls_counts):
    """Class counts (len CLASS_NAMES) -> dict of shares and aggregates."""
    n = cls_counts.sum()
    d = {f"share_{c}": cls_counts[i] / n if n else np.nan for i, c in enumerate(CLASS_NAMES)}
    idx = {c: i for i, c in enumerate(CLASS_NAMES)}
    d["share_homologous"] = sum(cls_counts[idx[c]] for c in HOMOLOGOUS) / n if n else np.nan
    d["share_homologous_strict"] = sum(cls_counts[idx[c]] for c in STRICT) / n if n else np.nan
    d["n_homologous"] = int(sum(cls_counts[idx[c]] for c in HOMOLOGOUS))
    return d


def main():
    t0 = time.time()
    os.makedirs(OUT, exist_ok=True); os.makedirs(LARGE_V2, exist_ok=True)
    clf = load_classifier()
    S = Sites(clf)
    taxid = pd.read_parquet(P("data", "derived", "sites.parquet"), columns=["taxid"]).taxid.to_numpy()
    site_prot, prot_taxid = pd.factorize(taxid, sort=True)
    prot_taxid = np.asarray(prot_taxid); n_prot = len(prot_taxid)
    prot_dom = domains_of_taxids(prot_taxid)
    site_dom = prot_dom[site_prot]
    log("proteomes", n_prot, "domains", dict(zip(*np.unique(prot_dom, return_counts=True))))
    assert max(K_GRID) == n_prot, "K_GRID max should equal the number of proteomes (full set)"

    cache = os.path.join(LARGE_V2, f"nn_sites_top{KNN_DEPTH}.npy")
    if os.path.exists(cache):
        nbr = np.load(cache)
    else:
        nnv = load_nn_view()
        nbr = nnv.neighbour_sites(S, k_keep=KNN_DEPTH).astype(np.int32)
        np.save(cache, nbr)
    assert nbr.shape == (S.n, KNN_DEPTH)
    log("neighbour lists", nbr.shape, f"{time.time() - t0:.0f}s")

    cls_cache = np.full(nbr.shape, -1, np.int8)  # class of (query, column) pair, filled lazily
    rng = np.random.default_rng(SEED)
    subs, rows, drows = [], [], []
    for variant in ("constrained", "unconstrained"):
        for k in K_GRID:
            kw = dict(prot_domain=prot_dom, min_per_domain=MIN_PER_DOMAIN) if variant == "constrained" else {}
            for si, sub in enumerate(sample_subsets(n_prot, k, N_SUBSETS, rng, **kw)):
                ins = np.zeros(n_prot, bool); ins[sub] = True
                subs.append(dict(variant=variant, k=k, subset=si, taxids=",".join(map(str, prot_taxid[sub])),
                                 domains=",".join(prot_dom[sub])))
                q, pos, has = first_in_subset(nbr, site_prot, ins)
                qh, ph = q[has], pos[has]
                todo = cls_cache[qh, ph] < 0
                if todo.any():
                    cls_cache[qh[todo], ph[todo]] = classify(clf, qh[todo], nbr[qh[todo], ph[todo]].astype(np.int64))
                c = cls_cache[qh, ph]
                cnt = np.bincount(c, minlength=len(CLASS_NAMES))
                base = dict(variant=variant, k=k, subset=si, n_query=len(q), n_with_nn=int(has.sum()),
                            n_missing=int((~has).sum()), missing_frac=float((~has).mean()),
                            median_rank_of_nn=float(np.median(ph)) if len(ph) else np.nan,
                            n_classified_new=int(todo.sum()))
                rows.append({**base, **{f"n_{x}": int(cnt[i]) for i, x in enumerate(CLASS_NAMES)}, **shares(cnt)})
                for d in np.unique(prot_dom):
                    mq = site_dom[q] == d
                    if not mq.any():
                        continue
                    mh = site_dom[qh] == d
                    cd = np.bincount(c[mh], minlength=len(CLASS_NAMES))
                    drows.append(dict(variant=variant, k=k, subset=si, query_domain=d,
                                      n_domain_proteomes_in_subset=int((prot_dom[sub] == d).sum()),
                                      n_query=int(mq.sum()), n_with_nn=int(mh.sum()),
                                      missing_frac=float(1 - mh.sum() / mq.sum()), **shares(cd)))
                log(variant, k, si, f"queries {len(q):,} missing {(~has).mean():.4f} "
                    f"hom {rows[-1]['share_homologous']:.4f} unrel {rows[-1]['share_unrelated']:.4f} "
                    f"new {todo.sum():,} {time.time() - t0:.0f}s")
    per = pd.DataFrame(rows); per["mode"] = MODE
    per.to_csv(os.path.join(OUT, "per_subset.tsv"), sep="\t", index=False)
    pd.DataFrame(drows).to_csv(os.path.join(OUT, "per_subset_domain.tsv"), sep="\t", index=False)
    pd.DataFrame(subs).to_csv(os.path.join(OUT, "subsets.tsv"), sep="\t", index=False)

    # reproduction of the published NN view (results/a2/nn_composition.tsv, view top1_raw) at k = all proteomes
    ref = pd.read_csv(REF, sep="\t"); ref = ref[ref.view == "top1_raw"].set_index("cls")
    full = per[(per.k == n_prot) & (per.variant == "unconstrained")].iloc[0]
    rep = pd.DataFrame([dict(cls=c, published_share=ref.loc[c, "share"], v2_share=full[f"share_{c}"],
                             published_n=int(ref.loc[c, "n"]), v2_n=int(full[f"n_{c}"])) for c in CLASS_NAMES])
    rep["share_diff"] = rep.v2_share - rep.published_share; rep["n_diff"] = rep.v2_n - rep.published_n
    rep.to_csv(os.path.join(OUT, "reproduction_k46.tsv"), sep="\t", index=False)
    log("reproduction max |n diff|", int(rep.n_diff.abs().max()))
    write_json(dict(mode=MODE, k_grid=K_GRID, n_subsets=N_SUBSETS, seed=SEED, min_per_domain=MIN_PER_DOMAIN,
                    knn_depth=KNN_DEPTH, n_proteomes=n_prot, n_sites=int(S.n),
                    proteomes_per_domain={d: int((prot_dom == d).sum()) for d in np.unique(prot_dom)},
                    homologous=HOMOLOGOUS, strict=STRICT, n_pairs_classified=int((cls_cache >= 0).sum()),
                    reproduction_max_abs_n_diff=int(rep.n_diff.abs().max()),
                    reproduction_max_abs_share_diff=float(rep.share_diff.abs().max()),
                    runtime_s=round(time.time() - t0)), os.path.join(OUT, "meta.json"))


if __name__ == "__main__":
    main()
