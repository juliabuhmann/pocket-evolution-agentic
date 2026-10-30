#!/usr/bin/env python
"""Main REPORT.md figures, built only from results files (no numbers typed in).

Run from the project root:  .venv/bin/python scripts/report/make_figures.py
Outputs: figures/fig1_descent.png, fig2_how_common.png, fig3_e3.png, fig4_controls.png,
fig5_exploratory_nn.png (PNG, dpi 150).

Status: first version; the figures reproduce numbers from the result tables named below, but the layout has
only been checked by eye by the writing agent, not by a human.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results"
OUT = ROOT / "figures"
DPI = 150

# Inputs (all produced by the pipelines scripts/a1, scripts/a2, scripts/a3 and their verification scripts)
A1_ID = RES / "a1/rate_by_identity_bin.tsv"
A1_ID_LEN = RES / "a1/rate_by_identity_bin_lenratio.tsv"
A1_CEIL = RES / "a1/ceiling.tsv"
A1_CTRL = RES / "a1/overview_controls.tsv"
A1_RANK = RES / "a1/rate_by_lca_rank.tsv"
A2_NN = RES / "a2/nn_composition.tsv"
A2_E1 = RES / "a2/e1_rates.tsv"
A3_MAIN = RES / "a3/e3_main.tsv"
A3_CLASS = RES / "a3/e3_per_class.tsv"
A3_NORIBO_LOG = RES / "a3/verification/v3.log"  # verifier's post-hoc "excl. ribosomal proteins" E3 (no CI)
A3_CTRL_PAIRS = ROOT / "data/large/a3/controls_pairs.parquet"  # per-pair control cosines (gitignored, from scripts/a3/06_controls.py)
A3_CTRL_SUMMARY = RES / "a3/controls_group_pairs.tsv"  # fallback if the parquet is absent
A2_TAU = RES / "a2/tau.json"
A2X_COS = RES / "a2x/a2x_1_cosine.tsv"  # exploratory NN composition by top-1 cosine bin (scripts/a2x)
A2X_TAX = RES / "a2x/a2x_2_taxon_top1.tsv"  # exploratory NN composition by taxonomic relation (taxid bug fixed)
A3Y_SPLIT = RES / "a3y/a3y_split.tsv"  # exploratory NN descent / ligand-supported / unexplained split (scripts/a3y)
A2Y_EQ_NW = RES / "a2y/t1_equiv_by_class.tsv"  # exploratory: is a homologous top-1 NN the same site? (NW map)
A2Y_EQ_FS = RES / "a2y/t1_foldseek_equiv_by_class.tsv"  # same, Foldseek-alignment map
A2Y_RANK = RES / "a2y/t2_rank_summary.tsv"  # rank of the site-equivalent 1:1 ortholog site in the query's NN list

# Reference categorical palette (dataviz skill default, validated order)
PAL = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#4a3aa7", "#e34948"]
GREY = "#8a8985"
INK = "#0b0b0b"
INK2 = "#52514e"

plt.rcParams.update({
    "font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
    "axes.grid": True, "grid.color": "#e6e5e1", "grid.linewidth": 0.6, "axes.axisbelow": True,
    "legend.frameon": False, "lines.linewidth": 2,
})


def id_label(b: int) -> float:
    """id_bin k covers identity [k/10, (k+1)/10); plot at the bin centre."""
    return b / 10 + 0.05


def fig1() -> None:
    ident = pd.read_csv(A1_ID, sep="\t")
    ident_len = pd.read_csv(A1_ID_LEN, sep="\t")
    ceil = pd.read_csv(A1_CEIL, sep="\t").set_index("hi").loc[True]
    ctrl = pd.read_csv(A1_CTRL, sep="\t").set_index("pair_set")
    rank = pd.read_csv(A1_RANK, sep="\t")
    sets = [("orth11", "Ancestra 1:1 orthologs", PAL[0]), ("oma_orth", "OMA-group orthologs", PAL[2]),
            ("para", "between-species paralogs", PAL[1])]

    fig, axes = plt.subplots(1, 3, figsize=(13, 4))
    for ax, tab, title in [(axes[0], ident, "a  All pairs (pre-registered H1 strata)"),
                           (axes[1], ident_len, "b  Length ratio ≥ 0.8 (post hoc)")]:
        for key, lab, col in sets:
            d = tab[tab.pair_set == key].sort_values("id_bin")
            if d.empty:
                continue
            x = d.id_bin.map(id_label)
            ax.fill_between(x, d.ci_lo, d.ci_hi, color=col, alpha=0.18, lw=0)
            ax.plot(x, d.rate, "-o", color=col, ms=4, label=lab)
        ax.axhline(ceil.rate, color=INK2, ls="--", lw=1)
        ax.text(0.12, ceil.rate + 0.015, f"ceiling (orthologs ≥95% id) {ceil.rate:.2f}", color=INK2, fontsize=8)
        ax.axhline(ctrl.loc["orth11", "shift_rate"], color=GREY, ls=":", lw=1)
        ax.axhline(ctrl.loc["unrel", "rate"], color=GREY, ls="-.", lw=1)
        ax.text(0.12, ctrl.loc["orth11", "shift_rate"] + 0.012,
                f"shift ±20 aa {ctrl.loc['orth11', 'shift_rate']:.3f}; unrelated {ctrl.loc['unrel', 'rate']:.3f}",
                color=GREY, fontsize=8)
        ax.set_xlim(0.1, 1.0)
        ax.set_ylim(0, 0.72)
        ax.set_xlabel("global sequence identity (bin centre)")
        ax.set_ylabel("site-equivalence rate (Jaccard ≥ 0.3)")
        ax.set_title(title, loc="left", fontsize=9)
    axes[0].legend(loc="upper left", bbox_to_anchor=(0.0, 0.93), fontsize=8)

    ax = axes[2]
    order = ["species", "genus", "family", "order", "class", "phylum", "kingdom", "domain"]
    for key, lab, col in sets:
        d = rank[rank.pair_set == key].set_index("split_rank").reindex(order).dropna(subset=["rate"])
        x = [order.index(r) for r in d.index]
        ax.errorbar(x, d.rate, yerr=[d.rate - d.ci_lo, d.ci_hi - d.rate], fmt="-o", color=col, ms=4,
                    capsize=0, label=lab)
    ax.axhline(ceil.rate, color=INK2, ls="--", lw=1)
    ax.set_xticks(range(len(order)), order, rotation=35, ha="right")
    ax.set_ylim(0, 0.72)
    ax.set_ylabel("site-equivalence rate")
    ax.set_title("c  By rank at which the species pair split", loc="left", fontsize=9)
    fig.tight_layout()
    fig.savefig(OUT / "fig1_descent.png", dpi=DPI)
    plt.close(fig)


NN_CLASSES = [("ortholog", "ortholog"), ("paralog_same_species", "paralog (same species)"),
              ("paralog_between_species", "paralog (between species)"), ("remote_homolog", "remote homolog"),
              ("same_fold_unclear", "same fold, unclear"), ("unrelated", "unrelated"),
              ("undetermined", "undetermined")]
NN_COLORS = [PAL[0], PAL[6], PAL[4], PAL[2], PAL[3], PAL[1], GREY]


def fig2() -> None:
    nn = pd.read_csv(A2_NN, sep="\t")
    e1 = pd.read_csv(A2_E1, sep="\t")
    views = [("top1_raw", "top-1 neighbour"), ("top1_raw_cos_ge_tau_primary", "top-1, cos ≥ τ"),
             ("top10_raw", "top-10 neighbours"), ("top1_family_weighted", "top-1, family-weighted"),
             ("size_matched_random_partner", "size-matched random partner"),
             ("uniform_random_partner(seed0 null)", "uniform random partner")]
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.2), gridspec_kw={"width_ratios": [1.35, 1]})
    ax = axes[0]
    for i, (v, vl) in enumerate(views):
        d = nn[nn.view == v].set_index("cls")
        left = 0.0
        for (c, cl), col in zip(NN_CLASSES, NN_COLORS):
            s = float(d.loc[c, "share"]) if c in d.index else 0.0
            ax.barh(i, s, left=left, color=col, edgecolor="white", lw=1, height=0.7,
                    label=cl if i == 0 else None)
            if s >= 0.06:
                ax.text(left + s / 2, i, f"{100 * s:.0f}", ha="center", va="center", fontsize=7.5, color="white")
            left += s
    ax.set_yticks(range(len(views)), [vl for _, vl in views])
    ax.invert_yaxis()
    ax.set_xlim(0, 1)
    ax.set_xlabel("share of sites (bar labels in %) — class of the partner site")
    ax.set_title("a  Nearest cross-protein neighbour (NN view, primary)", loc="left", fontsize=9)
    ax.legend(ncol=4, fontsize=7.5, loc="upper center", bbox_to_anchor=(0.45, -0.15))
    ax.grid(False)

    ax = axes[1]
    classes = [("oma_ortholog", "OMA-group ortholog"), ("ortholog", "Ancestra ortholog"),
               ("paralog_same_species", "paralog, same species"),
               ("paralog_between_species", "paralog, between species"), ("remote_homolog", "remote homolog"),
               ("same_fold_unclear", "same fold, unclear"), ("undetermined", "undetermined")]
    taus = [("sens_99", "τ 99th", PAL[2]), ("primary", "τ 99.9th (primary)", PAL[0]),
            ("sens_99.99", "τ 99.99th", PAL[6])]
    cos = e1[e1.similarity == "cosine"]
    for j, (tn, tl, col) in enumerate(taus):
        d = cos[cos.tau_name == tn].set_index("cls")
        y = np.arange(len(classes)) + (j - 1) * 0.22
        r = d.loc[[c for c, _ in classes]]
        ax.errorbar(r.RR, y, xerr=[r.RR - r.RR_lo, r.RR_hi - r.RR], fmt="o", color=col, ms=5, capsize=0,
                    label=tl)
    ax.axvline(1, color=INK2, lw=1)
    ax.set_xscale("log")
    ax.set_yticks(range(len(classes)), [cl for _, cl in classes])
    ax.invert_yaxis()
    ax.set_xlabel("E1 rate ratio vs unrelated, P(cos ≥ τ) (log)")
    ax.set_title("b  E1: enrichment of high similarity by class", loc="left", fontsize=9)
    ax.legend(fontsize=7.5, loc="lower right")
    fig.tight_layout()
    fig.savefig(OUT / "fig2_how_common.png", dpi=DPI)
    plt.close(fig)


def parse_noribo() -> float | None:
    if not A3_NORIBO_LOG.exists():
        return None
    for line in A3_NORIBO_LOG.read_text().splitlines():
        if line.startswith("excl. ribosomal proteins"):
            m = re.search(r"'MH': (?:np\.float64\()?([0-9.]+)", line)
            if m:
                return float(m.group(1))
    return None


def fig3() -> None:
    main = pd.read_csv(A3_MAIN, sep="\t").set_index("analysis")
    per = pd.read_csv(A3_CLASS, sep="\t")
    rows = [("primary", "all unrelated pairs (pre-registered)", PAL[0]),
            ("tau_sens_99", "  τ 99th", PAL[0]), ("tau_sens_99.99", "  τ 99.99th", PAL[0]),
            ("small_molecule_universe", "small-molecule sites only (post hoc)", PAL[2]),
            ("noribo", "without ribosomal proteins (post hoc, verifier; no CI)", PAL[2]),
            ("size_only_count_matched", "size-only similarity (control)", GREY),
            ("small_molecule_universe_size_only_count_matched", "  size-only, small-molecule universe", GREY),
            ("negative_shuffled_labels", "shuffled ligand labels (negative control)", GREY)]
    noribo = parse_noribo()
    fig, axes = plt.subplots(1, 2, figsize=(13, 5), gridspec_kw={"width_ratios": [1, 1]})
    ax = axes[0]
    labels = []
    for i, (k, lab, col) in enumerate(rows):
        labels.append(lab)
        if k == "noribo":
            if noribo is not None:
                ax.plot(noribo, i, "D", color=col, ms=6)
            continue
        r = main.loc[k]
        ax.errorbar(r.mh_or, i, xerr=[[r.mh_or - r.ci_lo], [r.ci_hi - r.mh_or]], fmt="o", color=col, ms=6,
                    capsize=0)
        ax.text(r.ci_hi * 1.15 if np.isfinite(r.ci_hi) else r.mh_or * 1.2, i, f"{r.mh_or:.2f}", va="center",
                fontsize=7.5, color=INK2)
    if noribo is not None:
        ax.text(noribo * 1.15, rows.index(next(x for x in rows if x[0] == "noribo")), f"{noribo:.2f}",
                va="center", fontsize=7.5, color=INK2)
    ax.axvline(1, color=INK2, lw=1)
    ax.set_xscale("log")
    ax.set_yticks(range(len(rows)), labels, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel("MH odds ratio of sharing a ligand class, cos ≥ τ vs < τ (log)")
    ax.set_title("a  E3 among unrelated site pairs with experimental labels", loc="left", fontsize=9)

    ax = axes[1]
    d = per[np.isfinite(per.mh_or) & (per.mh_or > 0) & np.isfinite(per.ci_lo)].sort_values("mh_or")
    y = np.arange(len(d))
    sig = d.bh_q < 0.05
    lo = np.clip(d.ci_lo, 0.1, None)
    hi = np.clip(d.ci_hi, None, 2000)
    for yi, (_, r), l, h, s in zip(y, d.iterrows(), lo, hi, sig):
        col = PAL[0] if (s and r.ci_lo > 1) else GREY
        ax.plot([l, h], [yi, yi], color=col, lw=1.6)
        ax.plot(r.mh_or, yi, "o", color=col, ms=5)
        ax.text(2500, yi, f"{int(r.obs_high_both)}/{r.exp_high_both_strat:.1f}", va="center", fontsize=7,
                color=INK2)
    ax.axvline(1, color=INK2, lw=1)
    ax.set_xscale("log")
    ax.set_xlim(0.1, 8000)
    ax.set_yticks(y, d.ligand_class, fontsize=8)
    ax.set_xlabel("per-class MH OR (log; CI clipped at 2000)")
    ax.set_title("b  Per ligand class (blue: BH q<0.05, CI>1); text = obs/exp high pairs", loc="left",
                 fontsize=9)
    fig.tight_layout()
    fig.savefig(OUT / "fig3_e3.png", dpi=DPI)
    plt.close(fig)


def fig4() -> None:
    tau = json.loads(A2_TAU.read_text())
    role_col = {"positive": PAL[0], "negative": GREY, "trap": PAL[1], "ligand_set": PAL[2]}
    fig, ax = plt.subplots(figsize=(12, 5.2))
    if A3_CTRL_PAIRS.exists():
        p = pd.read_parquet(A3_CTRL_PAIRS, columns=["control", "role", "null_pct", "ge_tau_primary"])
        groups = (p.groupby(["role", "control"]).null_pct.median().reset_index()
                  .assign(o=lambda x: x.role.map({"positive": 0, "ligand_set": 1, "negative": 2, "trap": 3}))
                  .sort_values(["o", "null_pct"], ascending=[True, False]))
        data = [p.loc[(p.control == c), "null_pct"].to_numpy() for c in groups.control]
        bp = ax.boxplot(data, orientation="horizontal", widths=0.6, showfliers=False, patch_artist=True,
                        medianprops={"color": INK, "lw": 1.5})
        for patch, role in zip(bp["boxes"], groups.role):
            patch.set_facecolor(role_col[role])
            patch.set_alpha(0.55)
        for i, c in enumerate(groups.control, start=1):
            x = p.loc[p.control == c, "null_pct"].to_numpy()
            ge = p.loc[p.control == c, "ge_tau_primary"].mean()
            ax.text(101, i, f"n={len(x):,}; ≥τ {100 * ge:.2f}%; max {x.max():.2f}", va="center", fontsize=7,
                    color=INK2)
        ax.set_yticks(range(1, len(groups) + 1), [f"{c} [{r}]" for c, r in zip(groups.control, groups.role)],
                      fontsize=8)
        ax.set_xlim(0, 122)
        ax.set_xticks(range(0, 101, 20))
        note = "boxes: per-pair percentile of the unrelated null (IQR, whiskers 1.5 IQR)"
    else:  # summary-only fallback: median and fraction >= tau per group pair
        s = pd.read_csv(A3_CTRL_SUMMARY, sep="\t")
        s["lab"] = s.control + ": " + s.group_a + " vs " + s.group_b
        ax.scatter(s.median_null_pct, range(len(s)), c=[role_col[r] for r in s.role])
        ax.set_yticks(range(len(s)), s.lab, fontsize=7)
        note = "points: median per-pair null percentile (per group pair)"
    ax.axvline(99.0, color=PAL[3], lw=1.2, ls="--", label=f"τ 99th (cos {tau['tau_cosine']['sens_99']:.3f})")
    ax.axvline(99.9, color=PAL[7], lw=1.2, ls="--",
               label=f"τ primary, 99.9th (cos {tau['tau_cosine']['primary']:.3f})")
    ax.legend(loc="lower left", fontsize=8, frameon=True, framealpha=0.9)
    ax.invert_yaxis()
    ax.set_xlabel("percentile of the cosine among random unrelated site pairs")
    ax.set_title(f"Named controls (one active/ligand site per protein). {note}", loc="left", fontsize=9)
    fig.tight_layout()
    fig.savefig(OUT / "fig4_controls.png", dpi=DPI)
    plt.close(fig)


def _stack(ax, rows, labels, title, legend=False):
    for i, d in enumerate(rows):
        left = 0.0
        for (c, cl), col in zip(NN_CLASSES, NN_COLORS):
            v = float(d.get(c, 0.0))
            ax.barh(i, v, left=left, color=col, edgecolor="white", lw=1, height=0.7,
                    label=cl if (legend and i == 0) else None)
            if v >= 0.08:
                ax.text(left + v / 2, i, f"{100 * v:.0f}", ha="center", va="center", fontsize=7, color="white")
            left += v
    ax.set_yticks(range(len(rows)), labels, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlim(0, 1)
    ax.grid(False)
    ax.set_title(title, loc="left", fontsize=9)


def fig5() -> None:
    """Exploratory: NN composition by cosine bin and taxonomic relation (A2X); labelled-site split (A3Y)."""
    cos = pd.read_csv(A2X_COS, sep="\t")
    tax = pd.read_csv(A2X_TAX, sep="\t")
    order_tax = ["same species", "same kingdom, other species", "cross-kingdom (same domain)", "cross-domain"]
    tax = tax.set_index("relation").loc[order_tax].reset_index()
    a3y = pd.read_csv(A3Y_SPLIT, sep="\t")
    views = [("all_sites", "any_nongeneric", "with_ribosomal", "all", "NN among all sites"),
             ("labelled_only", "any_nongeneric", "with_ribosomal", "all", "NN among labelled sites"),
             ("labelled_only", "any_nongeneric", "without_ribosomal", "all", "  without ribosomal"),
             ("labelled_only", "small_molecule", "with_ribosomal", "all", "  small-molecule queries"),
             ("labelled_only", "any_nongeneric", "with_ribosomal", "cos_ge_tau", "  NN cos ≥ τ")]
    parts = [("descent_site_equivalent", "descent, site-equivalent", PAL[0]),
             ("descent_non_equivalent", "descent, not equivalent", "#86b6ef"),
             ("descent_homologous_unmapped", "descent, not mapped by A1", "#b7d3f6"),
             ("ligand_supported_excess", "ligand-supported analogy (excess over chance)", PAL[1]),
             ("unexplained", "unrelated, unexplained", "#f4b8a0"),
             ("undetermined", "undetermined / same fold", GREY)]
    fig = plt.figure(figsize=(16, 8.8))
    gs = fig.add_gridspec(2, 3, width_ratios=[1, 1, 1.15], height_ratios=[1, 0.9], hspace=0.65,
                          wspace=0.6, left=0.08, right=0.95)
    axes = [fig.add_subplot(gs[0, i]) for i in range(3)] + [fig.add_subplot(gs[1, i]) for i in range(2)]
    _stack(axes[0], [r for _, r in cos.iterrows()], list(cos.cos_bin),
           "a  Top-1 class by neighbour cosine (τ = 0.783)", legend=True)
    axes[0].set_xlabel("share of query sites")
    _stack(axes[1], [r for _, r in tax.iterrows()], [t.replace(" (same domain)", "") for t in tax.relation],
           "b  Top-1 class by taxonomic relation")
    axes[1].set_xlabel("share of query sites")
    axes[0].legend(loc="upper center", ncol=4, fontsize=7, bbox_to_anchor=(1.1, -0.2))
    ax = axes[2]
    for i, (nv, oc, rb, cf, lab) in enumerate(views):
        d = a3y[(a3y.nn_view == nv) & (a3y.outcome == oc) & (a3y.ribosomal == rb) & (a3y.cos_filter == cf)]
        d = d.set_index("quantity")
        left = 0.0
        for q, ql, col in parts:
            v = float(d.loc[q, "share"])
            ax.barh(i, v, left=left, color=col, edgecolor="white", lw=1, height=0.7, label=ql if i == 0 else None)
            if v >= 0.07:
                ax.text(left + v / 2, i, f"{100 * v:.0f}", ha="center", va="center", fontsize=7, color=INK)
            left += v
        ls = float(d.loc["ligand_supported_excess", "share"])
        ax.text(1.01, i, f"lig. {100 * ls:.1f}%", va="center", fontsize=7, color=INK2)
    ax.set_yticks(range(len(views)), [v[-1] for v in views], fontsize=8)
    ax.invert_yaxis()
    ax.set_xlim(0, 1.12)
    ax.grid(False)
    ax.set_xlabel("share of labelled query sites")
    ax.set_title("c  Labelled sites: descent / analogy / unexplained (A3Y)", loc="left", fontsize=9)
    ax.legend(fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2)
    # d: A2Y same-site fraction of homologous top-1 neighbours
    nw = pd.read_csv(A2Y_EQ_NW, sep="\t")
    fs = pd.read_csv(A2Y_EQ_FS, sep="\t")
    cls = [("ortholog", "ortholog"), ("paralog_same_species", "paralog,\nsame sp."),
           ("paralog_between_species", "paralog,\nbetween sp."), ("remote_homolog", "remote\nhomolog")]
    ax = axes[3]
    for j, (tab, metric, lab, col) in enumerate([(nw, "nn_equiv", "NW alignment (A1 rule)", PAL[0]),
                                                 (fs, "nn_equiv_fs", "Foldseek alignment", PAL[2]),
                                                 (nw, "shift_equiv", "shift ±20 control", GREY)]):
        d = tab[tab.metric == metric].set_index("cls").loc[[c for c, _ in cls]]
        x = np.arange(len(cls)) + (j - 1) * 0.27
        ax.bar(x, d.rate, width=0.25, color=col, label=lab, edgecolor="white")
        ax.errorbar(x, d.rate, yerr=[d.rate - d.lo, d.hi - d.rate], fmt="none", ecolor=INK, elinewidth=1)
    ax.set_xticks(range(len(cls)), [l for _, l in cls], fontsize=8)
    ax.set_ylim(0, 1)
    ax.set_ylabel("top-1 neighbour is the same site")
    ax.set_title("d  Homologous top-1 neighbour = same aligned site? (A2Y)", loc="left", fontsize=9)
    ax.legend(fontsize=7.5, loc="upper right")
    # e: A2Y rank of the site-equivalent 1:1 ortholog site
    rk = pd.read_csv(A2Y_RANK, sep="\t")
    groups = ["[0.0, 0.3)", "[0.3, 0.5)", "[0.5, 0.7)", "[0.7, 0.9)", "[0.9, 1.0)", "all"]
    ax = axes[4]
    for j, (m, lab, col) in enumerate([("rank1", "rank 1", PAL[0]), ("le10", "rank ≤ 10", PAL[2]),
                                       ("le200", "rank ≤ 200", PAL[3])]):
        d = rk[rk.metric == m].set_index("group").loc[groups]
        x = np.arange(len(groups)) + (j - 1) * 0.27
        ax.bar(x, d.rate, width=0.25, color=col, label=lab, edgecolor="white")
        ax.errorbar(x, d.rate, yerr=[d.rate - d.lo, d.hi - d.rate], fmt="none", ecolor=INK, elinewidth=1)
    ax.set_xticks(range(len(groups)), [g if g == "all" else "id\n" + g.strip("[)").replace(", ", "–") for g in groups],
                  fontsize=7.5)
    ax.set_ylim(0, 1)
    ax.set_ylabel("share of sites")
    ax.set_title("e  Rank of the site-equivalent 1:1 ortholog site among cross-protein neighbours", loc="left",
                 fontsize=9)
    ax.legend(fontsize=7.5, loc="upper left")
    fig.suptitle("Exploratory (not pre-registered; A2X, A3Y, A2Y independently re-implemented)", x=0.01, ha="left", fontsize=8, color=INK2)
    fig.savefig(OUT / "fig5_exploratory_nn.png", dpi=DPI, bbox_inches="tight")  # layout set by gridspec
    plt.close(fig)


def main() -> None:
    OUT.mkdir(exist_ok=True)
    fig1()
    fig2()
    fig3()
    fig4()
    fig5()
    print("wrote", sorted(str(p.relative_to(ROOT)) for p in OUT.glob("fig*.png")))


if __name__ == "__main__":
    main()
