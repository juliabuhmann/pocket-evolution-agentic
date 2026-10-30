"""A2Y task 2 (EXPLORATORY, post hoc, reviewer-requested E6): where does a site's site-equivalent 1:1 ortholog site
rank among its cross-protein neighbours?

Input: A1 site records (data/derived/a1_site_records.parquet, scripts/a1/run_a1.py) restricted to pair_set 'orth11'
(Ancestra 1:1, <= 1 pair per (HOG, species pair)) and jac >= SITE_EQUIV_JACCARD; the ortholog site = A1 t_site
(best-Jaccard partner site). One record per query site (seed-0 random choice if several orthologs), then a seed-0
sample of N_SAMPLE query sites.
Neighbour list: the query site's representative pocket row's top-200 kNN rows (data/large/knn_idx.npy), mapped to
sites, same-protein sites and repeats dropped (same rule as scripts/a2/04_nn_view.neighbour_sites). Rank = 1-based
position of the ortholog site in that list, else '>200' (not among the top-200 kNN pocket rows).
Cosines: ortholog-site cosine = A1 cos_best (fp32 of fp16 representative vectors); top-1 cosine = A2 nn_pairs cos1.
Cluster bootstrap over the query protein's Ancestra root family (1,000, seed 0).
Outputs: results/a2y/t2_records.tsv.gz, t2_rank_summary.tsv, t2_top1_class_when_outranked.tsv
Status: first attempt; not independently verified.
"""
import os

import numpy as np
import pandas as pd

from common_a2y import CLASS_NAMES, NN_PAIRS, P, RES, SEED, SITE_EQUIV_JACCARD, boot_rates, load_sites

N_SAMPLE = 20_000  # task: seed-0 sample of 20,000 sites with a site-equivalent 1:1 ortholog
KNN_K = 200  # width of the stored kNN lists (data/large/knn_idx.npy)


def main():
    rec = pd.read_parquet(P("data", "derived", "a1_site_records.parquet"),
                          columns=["pair_id", "dir", "q_site", "jac", "t_site", "cos_best", "rank_best", "ident"])
    pairs = pd.read_parquet(P("data", "derived", "a1_pairs.parquet"), columns=["pair_id", "pair_set"])
    rec = rec.merge(pairs, on="pair_id")
    e = rec[(rec.pair_set == "orth11") & (rec.jac >= SITE_EQUIV_JACCARD) & (rec.t_site >= 0)]
    n_avail = e.q_site.nunique()
    e = e.sample(frac=1.0, random_state=SEED).drop_duplicates("q_site")
    e = e.sample(n=min(N_SAMPLE, len(e)), random_state=SEED).sort_values("q_site").reset_index(drop=True)
    print(f"[t2] query sites with a site-equivalent orth11 partner: {n_avail:,}; sampled {len(e):,}", flush=True)

    s = pd.read_parquet(P("data", "derived", "sites.parquet"), columns=["accession", "rep_row", "member_rows"])
    prot = pd.factorize(s.accession)[0]
    mr = s.member_rows.to_numpy()
    lens = np.fromiter((len(x) for x in mr), np.int64, len(mr))
    allr = np.concatenate(mr)
    row2site = np.full(int(allr.max()) + 1, -1, np.int64)
    row2site[allr] = np.repeat(np.arange(len(s)), lens)
    knn = np.load(P("data", "large", "knn_idx.npy"), mmap_mode="r")
    assert knn.shape[1] == KNN_K
    q = e.q_site.to_numpy()
    rows = np.asarray(knn[s.rep_row.to_numpy()[q]]).astype(np.int64)
    nb = row2site[rows]
    rank = np.full(len(q), -1, np.int64); n_list = np.zeros(len(q), np.int64); first_nb = np.full(len(q), -1, np.int64)
    for i in range(len(q)):
        x = nb[i]
        x = x[(x >= 0) & (prot[np.maximum(x, 0)] != prot[q[i]])]
        _, first = np.unique(x, return_index=True)
        x = x[np.sort(first)]
        n_list[i] = len(x)
        first_nb[i] = x[0] if len(x) else -1
        hit = np.nonzero(x == e.t_site.iloc[i])[0]
        if len(hit):
            rank[i] = hit[0] + 1
    z = np.load(NN_PAIRS)
    assert (z["q1"] == np.arange(len(s))).all()
    b1, c1, cos1 = z["b1"], z["c1"], z["cos1"]
    e["rank"] = rank; e["n_xprot_sites_in_top200"] = n_list
    e["top1_site"] = b1[q]; e["top1_cls"] = np.array(CLASS_NAMES)[c1[q]]; e["top1_cos"] = cos1[q]
    e["orth_cos"] = e.cos_best
    e["cos_gap"] = e.top1_cos - e.orth_cos
    S = load_sites()
    e["cluster"] = S.cluster.to_numpy()[q]
    e["rank1"] = e["rank"] == 1
    e["le10"] = (e["rank"] >= 1) & (e["rank"] <= 10)
    e["le200"] = e["rank"] >= 1
    e["all"] = "all"
    e["id_bin"] = pd.cut(e.ident, [0, .3, .5, .7, .9, 1.0001], right=False).astype(str)
    e.drop(columns=["cluster", "all"]).to_csv(os.path.join(RES, "t2_records.tsv.gz"), sep="\t", index=False)
    out = []
    for grp in ["all", "id_bin"]:
        for col in ["rank1", "le10", "le200"]:
            t, _, _ = boot_rates(e, col, grp)
            t.insert(0, "metric", col); t = t.rename(columns={grp: "group"}); out.append(t)
    summ = pd.concat(out).sort_values(["group", "metric"], kind="stable")
    summ.to_csv(os.path.join(RES, "t2_rank_summary.tsv"), sep="\t", index=False, float_format="%.5g")
    cos = pd.DataFrame([dict(stat=k, value=v) for k, v in {
        "median_orth_cos": e.orth_cos.median(), "median_top1_cos": e.top1_cos.median(),
        "median_cos_gap_top1_minus_orth": e.cos_gap.median(),
        "median_cos_gap_when_not_rank1": e.cos_gap[~e.rank1].median(),
        "median_orth_cos_when_gt200": e.orth_cos[~e.le200].median(),
        "frac_top1_is_ortholog_site_by_b1": float((e.top1_site == e.t_site).mean()),
        "frac_first_list_entry_matches_a2_top1": float((first_nb == b1[q]).mean()),
        "median_rank_when_in_top200": float(e["rank"][e.le200].median()),
        "median_xprot_sites_in_top200_list": float(np.median(n_list)),
        "a1_rank_best_eq1_frac (ortholog site is the most similar site in the ortholog protein)":
            float((e.rank_best == 1).mean())}.items()])
    cos.to_csv(os.path.join(RES, "t2_cosine_summary.tsv"), sep="\t", index=False, float_format="%.5g")
    ob = e[~e.rank1].top1_cls.value_counts(normalize=True).rename("share").reset_index()
    ob.to_csv(os.path.join(RES, "t2_top1_class_when_outranked.tsv"), sep="\t", index=False, float_format="%.4g")
    print(summ.to_string()); print(cos.to_string()); print(ob.to_string())


if __name__ == "__main__":
    main()
