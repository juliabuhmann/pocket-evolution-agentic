"""A1 analysis: H1 (orthologs vs between-species paralogs, 10 % identity bins, CMH), controls, ceiling,
LCA-rank decay, matched-site cosine vs null, functional vs unlabelled sites. Writes results/a1/*.tsv and PNGs.

Inputs: data/derived/a1_site_records.parquet (run_a1.py), data/derived/a1_pairs.parquet (build_pairs.py),
data/derived/site_labels.parquet, results/a1/fragment_ceiling.tsv (fragment_ceiling.py).

Uncertainty: sites within a protein pair and pairs within a family are not independent; 95 % CIs are cluster
bootstraps over Ancestra root families (of the query protein), BOOTSTRAP_N resamples, seed 0 (PREREG BOOTSTRAP
row: clusters = pocket-domain CATH superfamily, else Ancestra root family; here the root family is used for all
sites -- a simplification, noted in A1_summary.md). The CMH chi-square p-value assumes independent sites and is
reported alongside, not instead of, the bootstrap CI.
Status: first attempt; numbers not independently verified.
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from statsmodels.stats.contingency_tables import StratifiedTable  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from a1_core import NEAR_IDENTICAL_ID, PREREG, SITE_EQUIV_JACCARD  # noqa: E402

ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
DERIVED = os.path.join(ROOT, "data", "derived")
OUT = os.path.join(ROOT, "results", "a1")
SEED = 0
BOOTSTRAP_N = int(str(PREREG["BOOTSTRAP"]).split()[0].replace(",", ""))  # "1,000 cluster resamples ..." -> 1000
ID_BIN_WIDTH = 0.10  # PREREG H1: 10 % identity bins
N_BINS = int(round(1 / ID_BIN_WIDTH))
RANK_ORDER = ["species", "genus", "family", "order", "class", "phylum", "kingdom", "domain"]  # shallow -> deep split
NULL_QUANTILES = (0.95, 0.99)
LEN_RATIO_MIN = 0.8  # post-hoc sensitivity: shorter/longer protein length >= 0.8 (named choice, not pre-registered)
N_LR_BINS = 5        # post-hoc sensitivity: length-ratio strata of width 0.2
DPI = 150
COL = {"orth11": "#2a78d6", "oma_orth": "#1baf7a", "para": "#eb6834", "orth_all": "#4a3aa7",
       "shift": "#8a8984", "unrel": "#52514e"}  # dataviz reference palette, fixed slot order
LABEL = {"orth11": "Ancestra 1:1 orthologs", "oma_orth": "OMA-group orthologs", "para": "between-species paralogs",
         "orth_all": "Ancestra orthologs (all types)", "unrel": "unrelated, length-matched"}


# ---------------------------------------------------------------------------------------------- helpers
def cluster_counts(df, cell_col, ok_col, clusters):
    """Per-cluster (k, n) matrices over cells. Returns (K [C x cells], N [C x cells], cell labels)."""
    cells = sorted(df[cell_col].dropna().unique())
    ci = pd.Index(cells).get_indexer(df[cell_col])
    fi = clusters.get_indexer(df["cluster"])
    K = np.zeros((len(clusters), len(cells))); N = np.zeros_like(K)
    np.add.at(N, (fi, ci), 1)
    np.add.at(K, (fi, ci), df[ok_col].to_numpy(float))
    return K, N, cells


def boot_weights(n_clusters, n=BOOTSTRAP_N, seed=SEED):
    rng = np.random.default_rng(seed)
    return np.stack([np.bincount(rng.integers(0, n_clusters, n_clusters), minlength=n_clusters) for _ in range(n)])


def rate_ci(df, ok_col, group_cols, W, clusters):
    """Rate per group with cluster-bootstrap 95 % CI."""
    d = df.copy()
    if group_cols:
        cell = d[group_cols[0]].astype(str)
        for c in group_cols[1:]:
            cell = cell + "|" + d[c].astype(str)
        d["_cell"] = cell
    else:
        d["_cell"] = "all"
    K, N, cells = cluster_counts(d, "_cell", ok_col, clusters)
    k, n = K.sum(0), N.sum(0)
    bk, bn = W @ K, W @ N
    with np.errstate(invalid="ignore", divide="ignore"):
        br = bk / bn
    lo, hi = np.nanpercentile(br, [2.5, 97.5], axis=0)
    first = d.drop_duplicates("_cell").set_index("_cell")[group_cols] if group_cols else None
    out = pd.DataFrame({"n": n.astype(int), "k": k.astype(int), "rate": k / n, "ci_lo": lo, "ci_hi": hi}, index=cells)
    if first is not None:
        out = first.join(out, how="right")
    return out.reset_index(drop=True)


def mh_or(a, b, c, d):
    """Mantel-Haenszel common OR over strata from count arrays (last axis = strata)."""
    n = a + b + c + d
    with np.errstate(invalid="ignore", divide="ignore"):
        num = np.nansum(np.where(n > 0, a * d / n, 0), axis=-1)
        den = np.nansum(np.where(n > 0, b * c / n, 0), axis=-1)
        return num / den


def h1_test(df, cls1, cls0, W, clusters, label, strat_col="id_bin", n_strata=N_BINS):
    """CMH across identity bins: cls1 vs cls0 site-equivalence. Returns (per-bin table, summary dict)."""
    d = df[df.pair_set.isin([cls1, cls0])].copy()
    d["_cell"] = d.pair_set + "|" + d[strat_col].astype(str)
    K, N, cells = cluster_counts(d, "_cell", "equiv", clusters)
    idx = {c: i for i, c in enumerate(cells)}

    def arr(M, cls):
        return np.stack([M[..., idx[f"{cls}|{b}"]] if f"{cls}|{b}" in idx else np.zeros(M.shape[:-1])
                         for b in range(n_strata)], -1)
    k1, n1, k0, n0 = arr(K.sum(0), cls1), arr(N.sum(0), cls1), arr(K.sum(0), cls0), arr(N.sum(0), cls0)
    both = (n1 > 0) & (n0 > 0)
    tables = [np.array([[k1[b], n1[b] - k1[b]], [k0[b], n0[b] - k0[b]]]) for b in range(n_strata) if both[b]]
    st = StratifiedTable(tables)
    test = st.test_null_odds(correction=True)
    bk1, bn1, bk0, bn0 = arr(W @ K, cls1), arr(W @ N, cls1), arr(W @ K, cls0), arr(W @ N, cls0)
    m = both[None, :]
    bor = mh_or(np.where(m, bk1, 0), np.where(m, bn1 - bk1, 0), np.where(m, bk0, 0), np.where(m, bn0 - bk0, 0))
    # stratum-size-weighted rate difference (weights = paralog n per bin, i.e. standardised to the paralog
    # identity distribution) -- descriptive companion to the OR
    w = np.where(both, n0, 0)
    with np.errstate(invalid="ignore", divide="ignore"):
        rd = np.nansum(w * (k1 / n1 - k0 / n0)) / w.sum()
        brd = np.nansum(w * (bk1 / bn1 - bk0 / bn0), axis=-1) / w.sum()
    s = {"comparison": label, "n_bins_used": int(both.sum()), "n_sites_1": int(n1[both].sum()),
         "n_sites_0": int(n0[both].sum()), "MH_OR": float(st.oddsratio_pooled),
         "MH_OR_boot_lo": float(np.nanpercentile(bor, 2.5)), "MH_OR_boot_hi": float(np.nanpercentile(bor, 97.5)),
         "MH_OR_asym_lo": float(st.oddsratio_pooled_confint()[0]), "MH_OR_asym_hi": float(st.oddsratio_pooled_confint()[1]),
         "CMH_chi2": float(test.statistic), "CMH_p": float(test.pvalue),
         "std_rate_diff": float(rd), "std_rate_diff_lo": float(np.nanpercentile(brd, 2.5)),
         "std_rate_diff_hi": float(np.nanpercentile(brd, 97.5)),
         "boot_frac_OR_le_1": float(np.mean(bor <= 1))}
    tab = pd.DataFrame({strat_col: [f"{b / N_BINS:.1f}-{(b + 1) / N_BINS:.1f}" for b in range(N_BINS)]
                        if strat_col == "id_bin" else list(range(n_strata)),
                        f"n_{cls1}": n1.astype(int), f"rate_{cls1}": k1 / np.maximum(n1, 1),
                        f"n_{cls0}": n0.astype(int), f"rate_{cls0}": k0 / np.maximum(n0, 1)})
    return tab, s


def fmt(x, nd=3):
    return "nan" if pd.isna(x) else f"{x:.{nd}f}"


# ---------------------------------------------------------------------------------------------- main
def main():
    rec = pd.read_parquet(os.path.join(DERIVED, "a1_site_records.parquet"))
    pairs = pd.read_parquet(os.path.join(DERIVED, "a1_pairs.parquet"))
    labels = pd.read_parquet(os.path.join(DERIVED, "site_labels.parquet"),
                             columns=["lig_classes_exp", "lig_classes_inf", "has_generic_only"])
    rec = rec.merge(pairs[["pair_id", "pair_set", "split_rank", "family_a", "family_b", "acc_a", "acc_b", "orth_type"]],
                    on="pair_id")
    # cluster = root family of the query protein
    rec["cluster"] = np.where(rec["dir"] == 0, rec.family_a, rec.family_b)
    rec["equiv"] = rec.jac >= SITE_EQUIV_JACCARD
    rec["equiv_sp"] = rec.jac_sp >= SITE_EQUIV_JACCARD
    rec["equiv_sm"] = rec.jac_sm >= SITE_EQUIV_JACCARD
    rec["equiv_shift"] = rec.equiv_sp | rec.equiv_sm  # either offset hits = conservative (upper) chance rate
    rec["id_bin"] = np.minimum((rec.ident / ID_BIN_WIDTH).astype(int), N_BINS - 1)
    lr = (np.minimum(pairs.len_a, pairs.len_b) / np.maximum(pairs.len_a, pairs.len_b)).to_numpy()
    rec["len_ratio"] = lr[pairs.set_index("pair_id").index.get_indexer(rec.pair_id)]
    rec["lr_bin"] = np.minimum((rec.len_ratio * N_LR_BINS).astype(int), N_LR_BINS - 1)
    rec["id_lr_bin"] = rec.id_bin * N_LR_BINS + rec.lr_bin
    n_exp = labels.lig_classes_exp.map(len).to_numpy()
    n_inf = labels.lig_classes_inf.map(len).to_numpy()
    q = rec.q_site.to_numpy()
    rec["lab"] = np.where(n_exp[q] > 0, "experimental", np.where(n_inf[q] > 0, "inferred_only", "unlabelled"))
    clusters = pd.Index(np.unique(rec.cluster))
    W = boot_weights(len(clusters))
    os.makedirs(OUT, exist_ok=True)
    md = []

    # ---- 1. overview + controls ----
    ov = rate_ci(rec, "equiv", ["pair_set"], W, clusters)
    sh = rate_ci(rec, "equiv_shift", ["pair_set"], W, clusters).rename(
        columns={"rate": "shift_rate", "ci_lo": "shift_lo", "ci_hi": "shift_hi"})[["pair_set", "shift_rate", "shift_lo", "shift_hi"]]
    ov = ov.merge(sh, on="pair_set")
    for c in ("equiv_sp", "equiv_sm"):
        ov[c.replace("equiv_", "rate_shift_")] = ov.pair_set.map(rec.groupby("pair_set")[c].mean())
    g = rec.groupby("pair_set")
    ov["n_pairs"] = ov.pair_set.map(g.pair_id.nunique())
    ov["median_identity"] = ov.pair_set.map(rec.drop_duplicates("pair_id").groupby("pair_set").ident.median())
    ov["frac_no_mapped_res"] = ov.pair_set.map(g.n_mapped.apply(lambda s: (s == 0).mean()))
    ov.to_csv(os.path.join(OUT, "overview_controls.tsv"), sep="\t", index=False)

    # ---- 2. ceiling ----
    o11 = rec[rec.pair_set == "orth11"]
    ceil = rate_ci(o11.assign(hi=o11.ident >= NEAR_IDENTICAL_ID), "equiv", ["hi"], W, clusters)
    ceil_rate = float(ceil.loc[ceil.hi.astype(str) == "True", "rate"].iloc[0])
    ceil.to_csv(os.path.join(OUT, "ceiling.tsv"), sep="\t", index=False)
    frag = pd.read_csv(os.path.join(OUT, "fragment_ceiling.tsv"), sep="\t")

    # ---- 3. H1 ----
    oma_m = pd.read_parquet(os.path.join(DERIVED, "oma_group_membership.parquet"))
    og = dict(zip(oma_m.accession.astype(str), oma_m.oma_group))
    para_pairs = pairs[pairs.pair_set == "para"]
    same_oma = [og.get(a, -1) == og.get(b, -2) for a, b in zip(para_pairs.acc_a, para_pairs.acc_b)]
    n_para_same_oma = int(np.sum(same_oma))
    rec_h = rec.copy()
    if n_para_same_oma:
        drop = set(para_pairs.pair_id[np.array(same_oma)])
        rec_oma = rec_h[~rec_h.pair_id.isin(drop)]
    else:
        rec_oma = rec_h
    h1_rows, h1_tabs = [], {}
    for cls1, lab, src in [("orth11", "H1 primary: Ancestra 1:1 orthologs vs between-species paralogs", rec_h),
                           ("oma_orth", "H1 (PREREG A.10): OMA-group orthologs vs between-species paralogs", rec_oma),
                           ("orth_all", "secondary: Ancestra orthologs (all types) vs paralogs", rec_h)]:
        t, s = h1_test(src, cls1, "para", W, clusters, lab)
        h1_rows.append(s); h1_tabs[cls1] = t
    # Post-hoc sensitivity (exploratory, not pre-registered; added after seeing the bin table): length mismatch.
    # Between-species paralogs often differ in length / domain architecture, so sites outside the shared region
    # cannot be equivalent. (a) restrict to pairs with length ratio >= LEN_RATIO_MIN; (b) strata = identity bin x
    # length-ratio bin.
    for src, cls1, tag in [(rec_h, "orth11", "Ancestra 1:1"), (rec_oma, "oma_orth", "OMA-group")]:
        t, s = h1_test(src[src.len_ratio >= LEN_RATIO_MIN], cls1, "para", W, clusters,
                       f"sensitivity (post hoc): {tag} vs paralogs, length ratio >= {LEN_RATIO_MIN}")
        h1_rows.append(s); h1_tabs[cls1 + "_lenratio"] = t
        t, s = h1_test(src, cls1, "para", W, clusters,
                       f"sensitivity (post hoc): {tag} vs paralogs, strata identity bin x length-ratio bin",
                       strat_col="id_lr_bin", n_strata=N_BINS * N_LR_BINS)
        h1_rows.append(s)
    h1 = pd.DataFrame(h1_rows)
    h1.to_csv(os.path.join(OUT, "h1_cmh.tsv"), sep="\t", index=False)
    bins = rate_ci(rec[rec.pair_set != "unrel"], "equiv", ["pair_set", "id_bin"], W, clusters)
    bsh = rec[rec.pair_set != "unrel"].groupby(["pair_set", "id_bin"]).equiv_shift.mean().rename("shift_rate").reset_index()
    bins = bins.merge(bsh, on=["pair_set", "id_bin"])
    bins["rate_ceiling_norm"] = bins.rate / ceil_rate
    bins.sort_values(["pair_set", "id_bin"]).to_csv(os.path.join(OUT, "rate_by_identity_bin.tsv"), sep="\t", index=False)

    # ---- 4. by LCA (split) rank ----
    rk = rate_ci(rec[rec.pair_set != "unrel"], "equiv", ["pair_set", "split_rank"], W, clusters)
    rk["median_identity"] = [rec[(rec.pair_set == p) & (rec.split_rank == r)].drop_duplicates("pair_id").ident.median()
                             for p, r in zip(rk.pair_set, rk.split_rank)]
    rk["rate_ceiling_norm"] = rk.rate / ceil_rate
    rk["rank_ord"] = rk.split_rank.map({r: i for i, r in enumerate(RANK_ORDER)})
    rk = rk.sort_values(["pair_set", "rank_ord"])
    rk.drop(columns="rank_ord").to_csv(os.path.join(OUT, "rate_by_lca_rank.tsv"), sep="\t", index=False)
    rk_cmh = []
    for r in RANK_ORDER:
        sub = rec_h[rec_h.split_rank == r]
        try:
            _, s = h1_test(sub, "orth11", "para", W, clusters, r)
            rk_cmh.append(s)
        except Exception as e:  # too few strata
            rk_cmh.append({"comparison": r, "error": str(e)})
    rk_cmh = pd.DataFrame(rk_cmh)
    rk_cmh.to_csv(os.path.join(OUT, "h1_cmh_by_lca_rank.tsv"), sep="\t", index=False)

    # ---- 5. matched cosine vs null ----
    null = rec.loc[rec.pair_set == "unrel", "cos_rand"].to_numpy()
    nq = np.quantile(null, NULL_QUANTILES)
    eq = rec[rec.equiv & (rec.pair_set != "unrel")]
    cosrows = []
    for keys, gg in list(eq.groupby(["pair_set", "id_bin"])) + list(eq.groupby(["pair_set", "split_rank"])):
        cosrows.append({"pair_set": keys[0], "stratum": keys[1] if isinstance(keys[1], str) else
                        f"id {keys[1] / N_BINS:.1f}-{(keys[1] + 1) / N_BINS:.1f}", "n": len(gg),
                        "median_cos": gg.cos_best.median(), "q25": gg.cos_best.quantile(.25),
                        "q75": gg.cos_best.quantile(.75),
                        f"frac_gt_null_q{NULL_QUANTILES[0]}": (gg.cos_best > nq[0]).mean(),
                        f"frac_gt_null_q{NULL_QUANTILES[1]}": (gg.cos_best > nq[1]).mean(),
                        "frac_rank1": (gg.rank_best == 1).mean(),
                        "expected_rank1_if_random": (1 / gg.n_t_sites).mean()})
    for p, gg in eq.groupby("pair_set"):
        cosrows.append({"pair_set": p, "stratum": "all", "n": len(gg), "median_cos": gg.cos_best.median(),
                        "q25": gg.cos_best.quantile(.25), "q75": gg.cos_best.quantile(.75),
                        f"frac_gt_null_q{NULL_QUANTILES[0]}": (gg.cos_best > nq[0]).mean(),
                        f"frac_gt_null_q{NULL_QUANTILES[1]}": (gg.cos_best > nq[1]).mean(),
                        "frac_rank1": (gg.rank_best == 1).mean(),
                        "expected_rank1_if_random": (1 / gg.n_t_sites).mean()})
    cosdf = pd.DataFrame(cosrows)
    cosdf.to_csv(os.path.join(OUT, "matched_cosine.tsv"), sep="\t", index=False)
    null_tab = pd.DataFrame({"null": ["unrelated random site (cos_rand, unrel set)",
                                      "random other site in the 1:1 ortholog (cos_rand, orth11)"],
                             "n": [len(null), int((rec.pair_set == "orth11").sum())],
                             "median": [np.median(null), rec.loc[rec.pair_set == "orth11", "cos_rand"].median()],
                             "q95": [nq[0], np.nan], "q99": [nq[1], np.nan]})
    null_tab.to_csv(os.path.join(OUT, "cosine_null.tsv"), sep="\t", index=False)

    # ---- 6. functional sites ----
    f = o11.copy()
    fr = rate_ci(f, "equiv", ["lab"], W, clusters)
    fsub = f[f.lab.isin(["experimental", "unlabelled"])].copy()
    fsub["pair_set"] = np.where(fsub.lab == "experimental", "exp", "unl")
    _, fs = h1_test(fsub, "exp", "unl", W, clusters, "experimental-ligand vs unlabelled sites (1:1 orthologs)")
    fr.to_csv(os.path.join(OUT, "functional_sites.tsv"), sep="\t", index=False)
    pd.DataFrame([fs]).to_csv(os.path.join(OUT, "functional_sites_cmh.tsv"), sep="\t", index=False)

    # ---------------------------------------------------------------------------- figures
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
    x = (np.arange(N_BINS) + 0.5) * ID_BIN_WIDTH
    bins_lr = rate_ci(rec[(rec.pair_set != "unrel") & (rec.len_ratio >= LEN_RATIO_MIN)], "equiv",
                      ["pair_set", "id_bin"], W, clusters)
    bins_lr.sort_values(["pair_set", "id_bin"]).to_csv(os.path.join(OUT, "rate_by_identity_bin_lenratio.tsv"),
                                                       sep="\t", index=False)
    fig, axs = plt.subplots(1, 2, figsize=(10, 4.2), sharey=True)
    un = ov.set_index("pair_set").loc["unrel"]
    for ax, bt, ttl in [(axs[0], bins, "all pairs (pre-registered H1)"),
                        (axs[1], bins_lr, f"length ratio ≥ {LEN_RATIO_MIN} (post-hoc sensitivity)")]:
        for p in ["orth11", "oma_orth", "para"]:
            b = bt[bt.pair_set == p].set_index("id_bin").reindex(range(N_BINS))
            ok = (b.n >= 50).to_numpy()
            ax.errorbar(x[ok], b.rate[ok], yerr=[b.rate[ok] - b.ci_lo[ok], b.ci_hi[ok] - b.rate[ok]], color=COL[p],
                        lw=2, marker="o", ms=4, capsize=2, label=LABEL[p])
        src = rec[rec.pair_set == "orth11"] if bt is bins else rec[(rec.pair_set == "orth11") & (rec.len_ratio >= LEN_RATIO_MIN)]
        sb = src.groupby("id_bin").equiv_shift.mean().reindex(range(N_BINS))
        ax.plot(x, sb, color=COL["shift"], lw=1.5, ls="--", label="shift ±20 aa control (1:1 orthologs)")
        ax.axhline(un.rate, color=COL["unrel"], lw=1, ls=":", label=f"unrelated floor ({un.rate:.3f})")
        ax.axhline(ceil_rate, color="#0b0b0b", lw=1, ls="-.", label=f"ceiling, 1:1 id ≥ {NEAR_IDENTICAL_ID} ({ceil_rate:.2f})")
        ax.set_xlabel("sequence identity (identical / shorter length), 10 % bins")
        ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.grid(axis="y", color="#e6e5e0", lw=0.6)
        ax.set_title(ttl, fontsize=8)
    axs[0].set_ylabel(f"site-equivalence rate (Jaccard ≥ {SITE_EQUIV_JACCARD})")
    axs[0].legend(frameon=False, fontsize=7, loc="upper left")
    fig.suptitle("Pocket-site conservation vs identity (bins with ≥ 50 sites; 95 % family-bootstrap CI)", fontsize=9)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig1_conservation_vs_identity.png"), dpi=DPI); plt.close(fig)

    fig, axs = plt.subplots(1, 2, figsize=(9, 3.8))
    for p in ["orth11", "oma_orth", "para"]:
        b = rk[rk.pair_set == p].set_index("split_rank").reindex(RANK_ORDER)
        ok = b.n >= 50
        xi = np.arange(len(RANK_ORDER))
        axs[0].errorbar(xi[ok], b.rate[ok], yerr=[b.rate[ok] - b.ci_lo[ok], b.ci_hi[ok] - b.rate[ok]], color=COL[p],
                        lw=2, marker="o", ms=4, capsize=2, label=LABEL[p])
        axs[1].plot(xi[ok], b.median_identity[ok], color=COL[p], lw=2, marker="o", ms=4, label=LABEL[p])
    for a, yl in zip(axs, ["site-equivalence rate", "median sequence identity"]):
        a.set_xticks(range(len(RANK_ORDER))); a.set_xticklabels(RANK_ORDER, rotation=40, ha="right")
        a.set_xlabel("rank at which the two species split (shallow → deep)"); a.set_ylabel(yl); a.set_ylim(0, 1)
        a.grid(axis="y", color="#e6e5e0", lw=0.6)
    axs[0].axhline(ceil_rate, color="#0b0b0b", lw=1, ls="-.", label="ceiling")
    axs[0].legend(frameon=False, fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig2_conservation_vs_lca_rank.png"), dpi=DPI); plt.close(fig)

    fig, axs = plt.subplots(1, 2, figsize=(9, 3.8))
    bins_c = np.linspace(-0.6, 1.0, 81)
    axs[0].hist(null, bins=bins_c, density=True, histtype="step", color=COL["unrel"], lw=1.5,
                label="null: random site of unrelated protein")
    for p in ["orth11", "para"]:
        axs[0].hist(eq.loc[eq.pair_set == p, "cos_best"], bins=bins_c, density=True, histtype="step", color=COL[p],
                    lw=2, label=f"matched site, {LABEL[p]}")
    for qq, v in zip(NULL_QUANTILES, nq):
        axs[0].axvline(v, color=COL["unrel"], ls=":", lw=1)
    axs[0].set_xlabel("fp32 cosine (pocketcompare)"); axs[0].set_ylabel("density"); axs[0].legend(frameon=False, fontsize=7)
    for p in ["orth11", "oma_orth", "para"]:
        c = cosdf[(cosdf.pair_set == p) & cosdf.stratum.str.startswith("id ")].copy()
        c["b"] = c.stratum.str.slice(3, 6).astype(float) + ID_BIN_WIDTH / 2
        c = c[c.n >= 50]
        axs[1].plot(c.b, c.median_cos, color=COL[p], lw=2, marker="o", ms=4, label=LABEL[p])
        axs[1].fill_between(c.b, c.q25, c.q75, color=COL[p], alpha=0.15, lw=0)
    axs[1].axhline(np.median(null), color=COL["unrel"], ls=":", lw=1, label="null median")
    axs[1].axhline(nq[1], color=COL["unrel"], ls="--", lw=1, label=f"null q{NULL_QUANTILES[1]}")
    axs[1].set_xlabel("sequence identity"); axs[1].set_ylabel("matched-site cosine (median, IQR)")
    axs[1].set_xlim(0, 1); axs[1].legend(frameon=False, fontsize=7, loc="upper left")
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig3_matched_cosine_vs_null.png"), dpi=DPI); plt.close(fig)

    # ---------------------------------------------------------------------------- console summary
    pd.set_option("display.width", 250)
    for name, t in [("overview", ov), ("ceiling", ceil), ("fragment", frag), ("h1", h1), ("rank", rk),
                    ("rank_cmh", rk_cmh), ("cos", cosdf[cosdf.stratum == "all"]), ("null", null_tab),
                    ("functional", fr), ("functional_cmh", pd.DataFrame([fs]))]:
        print(f"== {name}\n{t.to_string(index=False)}")
    print(f"para pairs in same OMA group (excluded from OMA comparison): {n_para_same_oma}")
    for k, t in h1_tabs.items():
        print(f"== bins {k}\n{t.to_string(index=False)}")
        t.to_csv(os.path.join(OUT, f"h1_bins_{k}.tsv"), sep="\t", index=False)


if __name__ == "__main__":
    main()
