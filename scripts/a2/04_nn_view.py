"""A2 step 4: nearest-neighbour (NN) view, the primary "how common" answer (PREREG Addendum A item 1).

For every site: its representative pocket row's exact top-200 kNN list (data/large/knn_idx.npy) -> neighbour pocket
rows mapped to sites; same-protein neighbours and repeated sites dropped; top-1 and top-10 cross-protein neighbour
sites. Relationship class from classify.py (MODE-dependent), fp32 site-level cosine recomputed on GPU.
Outputs (<RES>):
  nn_composition.tsv   class composition, top-1 and top-10, raw and root-family-weighted (A.12: family-weighted for
                       the NN view only), also restricted to NN pairs with cos >= TAU_PRIMARY; one-sided cluster
                       bootstrap CI over the query site's cluster (1,000, seed 0)
  nn_size_baseline.tsv size-only baseline: per site a random cross-protein partner at least as close in site volume
                       as its real top-1 neighbour (|dlogV| <= that of the NN pair), seed 0; class composition
  nn_unrelated_sample.tsv  PREREG A.7: seed-0 uniform sample of <= NN_HH_SAMPLE top-1 pairs classified unrelated
                       (input for 05_hidden_homology.py)
  nn_hidden_homology.json  h and corrected unrelated share if 05 has produced nn_unrelated_foldseek.parquet
Sites whose top-200 list holds no cross-protein site are counted (n_no_neighbour) and excluded.

Status: first attempt.
"""
import json
import os

import numpy as np
import pandas as pd

from common_a2 import (BANNER, CLASS_NAMES, LARGE, MODE, N_BOOT, NN_HH_SAMPLE, P, RES, SEED_TAU, GPUFingerprints,
                       Sites, classify, load_classifier, log, write_json)
from a2lib import PairAggregate, composition, family_weights, hidden_homology_corrected, multiplicities, percentile_ci

TOPK_SECONDARY = 10  # PREREG A.1: top-10 as secondary


def neighbour_sites(S, k_keep=TOPK_SECONDARY, chunk=200_000):
    """[n_sites, k_keep] cross-protein distinct neighbour sites in kNN order (-1 = fewer available)."""
    import torch
    knn = np.load(P("data", "large", "knn_idx.npy"))  # full sequential read (mmap on Lustre is slow)
    dev = torch.device("cuda:0")
    r2s = torch.from_numpy(S.row2site).to(dev)
    prot = torch.from_numpy(S.prot).to(dev)
    out = np.full((S.n, k_keep), -1, np.int64)
    for s in range(0, S.n, chunk):
        e = min(S.n, s + chunk)
        rows = torch.from_numpy(np.ascontiguousarray(knn[S.rep_row[s:e]]).astype(np.int64)).to(dev)
        nb = r2s[rows]  # [c, 200]
        q = torch.arange(s, e, device=dev)
        bad = (nb < 0) | (prot[nb.clamp(min=0)] == prot[q][:, None])
        # drop repeated sites (keep first occurrence in kNN order)
        srt, idx = torch.sort(nb, dim=1, stable=True)
        dup_s = torch.zeros_like(srt, dtype=torch.bool)
        dup_s[:, 1:] = srt[:, 1:] == srt[:, :-1]
        dup = torch.zeros_like(dup_s)
        dup.scatter_(1, idx, dup_s)
        keep = ~(bad | dup)
        # rank among kept, take first k_keep
        rank = torch.cumsum(keep.int(), 1) - 1
        sel = keep & (rank < k_keep)
        r_i, c_i = torch.nonzero(sel, as_tuple=True)
        o = torch.full((e - s, k_keep), -1, dtype=torch.int64, device=dev)
        o[r_i, rank[r_i, c_i]] = nb[r_i, c_i]
        out[s:e] = o.cpu().numpy()
    return out


def size_matched_partner(S, top1, seed=SEED_TAU, tries=20):
    """Random cross-protein site with |dlogV| <= |dlogV(site, top1)| (at least the nearest-volume sites)."""
    rng = np.random.default_rng(seed)
    o = np.argsort(S.logv, kind="stable"); v = S.logv[o]
    q = np.nonzero(top1 >= 0)[0]
    d = np.abs(S.logv[q] - S.logv[top1[q]])
    lo = np.searchsorted(v, S.logv[q] - d, side="left")
    hi = np.searchsorted(v, S.logv[q] + d, side="right")
    lo = np.minimum(lo, np.maximum(hi - 2, 0)); hi = np.maximum(hi, lo + 2)  # at least 2 candidates
    hi = np.minimum(hi, S.n)
    part = np.full(len(q), -1, np.int64)
    todo = np.arange(len(q))
    for _ in range(tries):
        if len(todo) == 0:
            break
        cand = o[lo[todo] + (rng.random(len(todo)) * (hi[todo] - lo[todo])).astype(np.int64)]
        ok = S.prot[cand] != S.prot[q[todo]]
        part[todo[ok]] = cand[ok]
        todo = todo[~ok]
    return q, part


def comp_rows(label, cls, w, ca, M_list, extra=None):
    """Composition + bootstrap CI rows. M_list: list of multiplicity batches (shared across calls)."""
    G = len(CLASS_NAMES)
    agg = PairAggregate(ca, None, cls, w, np.zeros(len(cls)), G)
    sw, _ = agg.point()
    point = sw / sw.sum()
    bs = []
    for M in M_list:
        bw, _ = agg.boot(M)
        bs.append(bw / bw.sum(1, keepdims=True))
    bs = np.concatenate(bs)
    lo, hi = percentile_ci(bs)
    rows = []
    for i, c in enumerate(CLASS_NAMES):
        rows.append(dict(view=label, cls=c, share=point[i], lo=lo[i], hi=hi[i], n=int((cls == i).sum()),
                         **(extra or {})))
    return rows


def main():
    import torch
    log(BANNER)
    clf = load_classifier()
    S = Sites(clf)
    G = GPUFingerprints(S)
    tau = json.load(open(os.path.join(RES, "tau.json")))["tau_cosine"]["primary"]
    nb = neighbour_sites(S)
    np.save(os.path.join(LARGE, "nn_sites_top10.npy"), nb)
    top1 = nb[:, 0]
    has = top1 >= 0
    log("sites with a cross-protein neighbour", int(has.sum()), "of", S.n)
    q1 = np.nonzero(has)[0]
    c1 = classify(clf, q1, top1[q1])
    cos1 = G.cos(q1, top1[q1])
    # top-10
    qq = np.repeat(np.arange(S.n), TOPK_SECONDARY); bb = nb.ravel()
    m10 = bb >= 0
    qq, bb = qq[m10], bb[m10]
    c10 = classify(clf, qq, bb)
    cos10 = G.cos(qq, bb)
    np.savez(os.path.join(LARGE, "nn_pairs.npz"), q1=q1, b1=top1[q1], c1=c1, cos1=cos1, q10=qq, b10=bb, c10=c10,
             cos10=cos10)
    fw1 = family_weights(S.root_family[q1])
    # top-10: each query's 10 neighbours share the query's weight equally
    fw10 = family_weights(S.root_family[qq]) * 1.0
    dev = torch.device("cuda:0")
    Ms = list(multiplicities(S.K, N_BOOT, SEED_TAU, device=dev, batch=50))
    rows = []
    hi1 = cos1 >= tau
    hi10 = cos10 >= tau
    rows += comp_rows("top1_raw", c1, None, S.cluster[q1], Ms)
    rows += comp_rows("top1_family_weighted", c1, fw1, S.cluster[q1], Ms)
    rows += comp_rows("top10_raw", c10, None, S.cluster[qq], Ms)
    rows += comp_rows("top10_family_weighted", c10, fw10, S.cluster[qq], Ms)
    rows += comp_rows("top1_raw_cos_ge_tau_primary", c1[hi1], None, S.cluster[q1[hi1]], Ms)
    rows += comp_rows("top10_raw_cos_ge_tau_primary", c10[hi10], None, S.cluster[qq[hi10]], Ms)
    # size-only baseline
    qs, ps = size_matched_partner(S, top1)
    ok = ps >= 0
    cs = classify(clf, qs[ok], ps[ok])
    rows += comp_rows("size_matched_random_partner", cs, None, S.cluster[qs[ok]], Ms)
    # uniform random partner reference (seed-0 null sample, query = side a)
    n0 = np.load(os.path.join(LARGE, "null_seed0.npz"))
    rows += comp_rows("uniform_random_partner(seed0 null)", n0["cls"], None, S.cluster[n0["a"]], Ms[:2])
    comp = pd.DataFrame(rows)
    comp["mode"] = MODE
    comp.to_csv(os.path.join(RES, "nn_composition.tsv"), sep="\t", index=False)

    # hidden-homology sample (PREREG A.7)
    U = CLASS_NAMES.index("unrelated")
    iu = np.nonzero(c1 == U)[0]
    rng = np.random.default_rng(SEED_TAU)
    pick = np.sort(rng.choice(iu, min(NN_HH_SAMPLE, len(iu)), replace=False))
    smp = pd.DataFrame({"site_a": S.site_id[q1[pick]], "site_b": S.site_id[top1[q1[pick]]],
                        "acc_a": S.acc[q1[pick]], "acc_b": S.acc[top1[q1[pick]]], "cos": cos1[pick],
                        "mode": MODE})
    smp.to_csv(os.path.join(RES, "nn_unrelated_sample.tsv"), sep="\t", index=False)
    meta = {"mode": MODE, "banner": BANNER, "n_sites": S.n, "n_with_neighbour": int(has.sum()),
            "n_no_neighbour": int((~has).sum()), "tau_primary": tau, "n_unrelated_top1": int(len(iu)),
            "hh_sample_n": int(len(pick)), "hh_sample_unique_protein_pairs":
                int(smp[["acc_a", "acc_b"]].drop_duplicates().shape[0])}
    hh = os.path.join(RES, "nn_unrelated_foldseek.parquet")
    raw = float(comp[(comp.view == "top1_raw") & (comp.cls == "unrelated")].share.iloc[0])
    meta["unrelated_share_top1_raw"] = raw
    if os.path.exists(hh):
        f = pd.read_parquet(hh)
        m = smp.merge(f, on=["acc_a", "acc_b"], how="left")
        for crit, col in (("foldseek_E", "foldseek_hit"), ("foldseek_E_or_TM", "hidden_any")):
            if col in m:
                h = float(m[col].fillna(False).astype(bool).mean())
                meta[f"h_{crit}"] = h
                meta[f"unrelated_share_top1_corrected_{crit}"] = hidden_homology_corrected(raw, h)
    write_json(meta, os.path.join(RES, "nn_meta.json"))
    plot(comp)
    log("done", meta)


def plot(comp):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    views = ["top1_raw", "top1_family_weighted", "top10_raw", "top10_family_weighted",
             "top1_raw_cos_ge_tau_primary", "size_matched_random_partner", "uniform_random_partner(seed0 null)"]
    cls = [c for c in CLASS_NAMES if c != "same_protein"]
    cols = ["#1b4965", "#5fa8d3", "#62b6cb", "#2a9d8f", "#8ab17d", "#e9c46a", "#bbbbbb"]
    fig, ax = plt.subplots(figsize=(9, 4.5))
    for i, v in enumerate(views):
        d = comp[comp.view == v].set_index("cls")
        left = 0
        for c, col in zip(cls, cols):
            x = d.loc[c, "share"]
            ax.barh(i, x, left=left, color=col, label=c if i == 0 else None, edgecolor="white")
            left += x
    ax.set_yticks(range(len(views))); ax.set_yticklabels(views, fontsize=8); ax.invert_yaxis()
    ax.set_xlabel("share of neighbour pairs"); ax.legend(fontsize=7, ncol=4, loc="upper center",
                                                         bbox_to_anchor=(0.5, -0.15))
    tag = {"fallback": "", "allvsall": "Robustness check (all-vs-all hits). ", "provisional": "PROVISIONAL - not for reporting. "}[MODE]
    ax.set_title(tag + "NN view: relationship class of each site's cross-protein neighbour", fontsize=9)
    fig.tight_layout(); fig.savefig(os.path.join(RES, "nn_composition.png"), dpi=150); plt.close(fig)


if __name__ == "__main__":
    main()
