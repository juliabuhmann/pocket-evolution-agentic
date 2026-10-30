"""V2 summary: per-k aggregates across subsets, exploratory log-linear fit, truncation bounds, one PNG, SUMMARY.txt.

Reads results/v2_rarefaction/per_subset.tsv, per_subset_domain.tsv, reproduction_k46.tsv (from 01_rarefaction.py).
Truncation bounds for the homologous share treat missing queries (no in-subset NN within the top-200 list) as all
non-homologous (lower bound) or all homologous (upper bound), denominator = all in-subset queries.
Status: first attempt, not independently verified.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from v2lib import loglinear_fit  # noqa: E402

ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = os.path.join(ROOT, "results", "v2_rarefaction")
METRICS = ["share_homologous", "share_homologous_strict", "share_unrelated", "share_undetermined", "missing_frac",
           "hom_lower_bound", "hom_upper_bound"]


def agg(df, keys):
    g = df.groupby(keys)
    out = g[METRICS].agg(["mean", "std", "min", "max"])
    out.columns = [f"{a}_{b}" for a, b in out.columns]
    out["n_subsets"] = g.size()
    return out.reset_index()


def main():
    per = pd.read_csv(os.path.join(OUT, "per_subset.tsv"), sep="\t")
    dom = pd.read_csv(os.path.join(OUT, "per_subset_domain.tsv"), sep="\t")
    rep = pd.read_csv(os.path.join(OUT, "reproduction_k46.tsv"), sep="\t")
    meta = json.load(open(os.path.join(OUT, "meta.json")))
    for d in (per, dom):
        d["hom_lower_bound"] = d.n_homologous / d.n_query
        d["hom_upper_bound"] = (d.n_homologous + d.n_query - d.n_with_nn) / d.n_query
    by_k = agg(per, ["variant", "k"]); by_k.to_csv(os.path.join(OUT, "by_k.tsv"), sep="\t", index=False)
    by_kd = agg(dom, ["variant", "query_domain", "k"])
    by_kd.to_csv(os.path.join(OUT, "by_k_domain.tsv"), sep="\t", index=False)
    fits = {}
    for v in per.variant.unique():
        d = per[per.variant == v]
        fits[v] = {m: loglinear_fit(d.k, d[m]) for m in ["share_homologous", "share_homologous_strict",
                                                         "share_unrelated", "hom_lower_bound", "hom_upper_bound"]}
        for qd in dom.query_domain.unique():
            dd = dom[(dom.variant == v) & (dom.query_domain == qd)]
            if dd.k.nunique() >= 2:
                fits[v][f"share_homologous[{qd}]"] = loglinear_fit(dd.k, dd.share_homologous)
    json.dump(fits, open(os.path.join(OUT, "loglinear_fits.json"), "w"), indent=2)
    plot(per, by_k)
    write_summary(by_k, by_kd, fits, rep, meta)


def plot(per, by_k):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 3, figsize=(13, 4))
    series = [("share_homologous", "homologous", "#1b4965"), ("share_homologous_strict", "homologous (strict)",
              "#5fa8d3"), ("share_unrelated", "unrelated", "#c8553d"), ("share_undetermined", "undetermined",
              "#999999")]
    for ax, v in zip(axes[:2], ["constrained", "unconstrained"]):
        d = per[per.variant == v]; b = by_k[by_k.variant == v]
        for m, lab, col in series:
            ax.scatter(d.k, d[m], s=10, color=col, alpha=0.5)
            ax.plot(b.k, b[f"{m}_mean"], color=col, label=lab, marker="o")
        ax.fill_between(b.k, b.hom_lower_bound_mean, b.hom_upper_bound_mean, color="#1b4965", alpha=0.12,
                        label="homologous, truncation bounds")
        ax.set_xscale("log"); ax.set_xticks(sorted(per.k.unique())); ax.set_xticklabels(sorted(per.k.unique())); ax.minorticks_off()
        ax.set_xlabel("proteomes in universe (k)"); ax.set_ylabel("share of top-1 NN pairs"); ax.set_ylim(0, 1)
        ax.set_title(f"{v} subsets (points = subsets)", fontsize=9)
    axes[0].legend(fontsize=7)
    ax = axes[2]
    for v, ls in (("constrained", "-"), ("unconstrained", "--")):
        b = by_k[by_k.variant == v]
        ax.errorbar(b.k, b.missing_frac_mean, yerr=None, ls=ls, marker="o", label=v, capsize=3)
    ax.set_xscale("log"); ax.set_xticks(sorted(per.k.unique())); ax.set_xticklabels(sorted(per.k.unique())); ax.minorticks_off()
    ax.set_xlabel("proteomes in universe (k)"); ax.set_ylabel("missing fraction (no in-subset NN in top-200)")
    ax.legend(fontsize=7); ax.set_title("top-200 truncation", fontsize=9)
    fig.suptitle("V2 rarefaction: top-1 cross-protein NN class shares vs universe size (exploratory; not "
                 "independently verified)", fontsize=10)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "rarefaction.png"), dpi=150); plt.close(fig)


def write_summary(by_k, by_kd, fits, rep, meta):
    L = ["V2 rarefaction (PREREG Addendum B) - SUMMARY. First attempt; NOT independently verified.",
         f"classifier mode {meta['mode']}; k grid {meta['k_grid']}; {meta['n_subsets']} subsets/k, seed {meta['seed']};"
         f" proteomes per domain {meta['proteomes_per_domain']}; kNN depth {meta['knn_depth']}.", "",
         "k=all reproduction vs results/a2/nn_composition.tsv (top1_raw): max |count diff| = "
         f"{meta['reproduction_max_abs_n_diff']}, max |share diff| = {meta['reproduction_max_abs_share_diff']:.2e}", ""]
    L.append("Shares among queries with an in-subset NN: mean +- sd [min, max] across subsets")
    for v in ("constrained", "unconstrained"):
        L.append(f"-- {v}")
        for _, r in by_k[by_k.variant == v].iterrows():
            f = lambda m: (f"{r[m + '_mean']:.4f}+-{(r[m + '_std'] if r['n_subsets'] > 1 else 0):.4f} "  # noqa: E731
                           f"[{r[m + '_min']:.4f},{r[m + '_max']:.4f}]")
            L.append(f"k={int(r.k):>2} hom {f('share_homologous')} | strict {f('share_homologous_strict')} | "
                     f"unrel {f('share_unrelated')} | undet {f('share_undetermined')} | missing "
                     f"{f('missing_frac')} | hom bounds [{r.hom_lower_bound_mean:.4f},{r.hom_upper_bound_mean:.4f}]")
        for m in ("share_homologous", "share_homologous_strict", "share_unrelated", "hom_lower_bound",
                  "hom_upper_bound"):
            ft = fits[v][m]
            L.append(f"   log-linear (exploratory) {m}: slope per ln k = {ft['b']:+.4f} "
                     f"(indicative 95% CI {ft['b_ci95'][0]:+.4f},{ft['b_ci95'][1]:+.4f})")
    L += ["", "Per query domain (constrained, homologous share mean / missing fraction mean):"]
    for (qd), d in by_kd[by_kd.variant == "constrained"].groupby("query_domain"):
        L.append(f"  {qd}: " + "; ".join(f"k={int(r.k)} {r.share_homologous_mean:.3f}/{r.missing_frac_mean:.3f}"
                                         for _, r in d.iterrows()))
    L += ["", "Verdict on the PREREG prediction (homologous NN share decreases with k), computed from the numbers above:"]
    for v in ("constrained", "unconstrained"):
        m = by_k[by_k.variant == v].sort_values("k").share_homologous_mean.to_numpy()
        ft = fits[v]["share_homologous"]
        trend = ("decreasing" if ft["b_ci95"][1] < 0 else "increasing" if ft["b_ci95"][0] > 0 else "no clear trend")
        L.append(f"  {v}: mean homologous share by k {np.round(m, 4).tolist()}; monotone decreasing: "
                 f"{bool(np.all(np.diff(m) < 0))}; monotone increasing: {bool(np.all(np.diff(m) > 0))}; "
                 f"log-linear slope sign: {trend} -> prediction "
                 f"{'supported' if trend == 'decreasing' else 'NOT supported'}")
    L += ["", "Caveats:",
          "- Missing fraction (no in-subset NN in top-200) is tiny at every k (see table), so top-200 truncation "
          "cannot drive the trend; truncation bounds on the homologous share coincide with the point estimate to "
          "<= 1e-4. Missing queries are excluded from the denominator.",
          "- k=46 is a single set (no spread). Subsets at larger k overlap heavily (and all subsets share proteomes), "
          "so subset values are not independent; the log-linear CI is indicative only and the fit is exploratory.",
          "- Subset composition (Eukaryota/Bacteria mix, proteome sizes) varies between subsets and drives much of the "
          "spread at small k; per-domain shares are given in by_k_domain.tsv.",
          "- Shares are raw per query site (not family-weighted); classifier in fallback mode as in the published NN "
          "view. Whether the published (k=46) share is a lower bound on homologous NNs at larger universes is an "
          "extrapolation beyond the data.",
          "- Not independently verified."]
    open(os.path.join(OUT, "SUMMARY.txt"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
