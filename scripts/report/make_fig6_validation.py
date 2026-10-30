"""Figure 6: stress test of the crowding result (V1-V3), drawn from the committed result tables.
Panels: (a) V1 superposition scores, (b) V2 class shares vs proteome count, (c) V3 top-1 composition after re-ranking."""
import os
import matplotlib; matplotlib.use("Agg")
import matplotlib.ticker
import matplotlib.pyplot as plt
import pandas as pd
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
R = lambda *a: os.path.join(ROOT, "results", *a)
COL = {"ortholog": "#2a7ae2", "paralog_same_species": "#4c3aa8", "paralog_between_species": "#e47fa8",
       "remote_homolog": "#1fa774", "same_fold_unclear": "#f0a500", "unrelated": "#e8673a", "undetermined": "#8b8a86"}
V2_VARIANT = "unconstrained"   # PREREG Addendum B reports both; unconstrained is the plain random-subset rule

pairs = pd.read_csv(R("v1_orthogonal", "pairs.tsv.gz"), sep="\t")
byk = pd.read_csv(R("v2_rarefaction", "by_k.tsv"), sep="\t")
comp = pd.read_csv(R("v3_rerank", "composition.tsv"), sep="\t")
comp3b = pd.read_csv(R("v3b_geometry_rerank", "composition.tsv"), sep="\t")
# V3b re-scores the same 999 queries with the verifier's geometry scorers; its fingerprint/S_sup/S_geo rows duplicate V3
comp = pd.concat([comp, comp3b[comp3b.view.isin(["heavy-atom geo", "backbone+CB"])]], ignore_index=True)

fig, ax = plt.subplots(1, 3, figsize=(15, 4.6), gridspec_kw={"width_ratios": [1.1, 1, 1.3]})
# (a)
groups = [("U_unrelatedNN", "fingerprint top-1\nunrelated"), ("H_homologNN", "fingerprint top-1\nhomologous")]
data, pos, cols = [], [], []
for gi, (g, _) in enumerate(groups):
    sub = pairs[pairs.set == g]
    for j, (c, colr) in enumerate([("S_sup_NN", "#c0504d"), ("S_sup_ORTH", "#2a7ae2"), ("S_sup_RAND", "#9a9a9a")]):
        data.append(sub[c].dropna().values); pos.append(gi * 4 + j); cols.append(colr)
bp = ax[0].boxplot(data, positions=pos, widths=0.75, patch_artist=True, showfliers=False)
for b, c in zip(bp["boxes"], cols): b.set_facecolor(c)
for m in bp["medians"]: m.set_color("black")
ax[0].set_xticks([1, 5]); ax[0].set_xticklabels([g[1] for g in groups])
ax[0].set_ylabel("superposition score S (typed)")
for lab, c in [("top-1 neighbour", "#c0504d"), ("conserved ortholog site", "#2a7ae2"), ("random unrelated", "#9a9a9a")]:
    ax[0].bar(0, 0, color=c, label=lab)
ax[0].legend(fontsize=8, loc="upper left", frameon=False); ax[0].set_ylim(0, 1.15)
ax[0].set_title("a  V1: independent pocket superposition", loc="left", fontsize=10)
# (b)
b = byk[byk.variant == V2_VARIANT].sort_values("k")
for key, lab, c in [("share_homologous", "homologous", "#2a7ae2"), ("share_unrelated", "unrelated", "#e8673a"),
                    ("share_undetermined", "undetermined", "#8b8a86")]:
    ax[1].errorbar(b.k, b[f"{key}_mean"], yerr=b[f"{key}_std"], marker="o", color=c, label=lab, capsize=3)
ax[1].set_xscale("log"); ax[1].xaxis.set_minor_locator(matplotlib.ticker.NullLocator()); ax[1].set_xticks(b.k); ax[1].set_xticklabels(b.k)
ax[1].set_xlabel("proteomes in the universe (k; mean ± SD over subsets)"); ax[1].set_ylabel("share of top-1 neighbours")
ax[1].set_ylim(0, 0.8); ax[1].legend(fontsize=8, frameon=False)
ax[1].set_title("b  V2: share vs number of proteomes", loc="left", fontsize=10)
# (c)
views = [v for v in dict.fromkeys(comp.view) if "minus" not in v]   # drop difference rows
VIEW_LAB = {"fingerprint top-1": "fingerprint", "S_sup top-1": "CA+side chain, typed", "S_geo top-1": "CA+side chain, untyped",
            "heavy-atom geo": "all heavy atoms, untyped", "backbone+CB": "backbone + C\u03b2 only"}
order = list(COL)
left = {v: 0.0 for v in views}
for cls in order:
    for yi, v in enumerate(views):
        sh = comp[(comp.view == v) & (comp.cls == cls)].share
        w = float(sh.iloc[0]) if len(sh) else 0.0
        ax[2].barh(yi, w, left=left[v], color=COL[cls], label=cls.replace("_", " ") if yi == 0 else None)
        if w >= 0.06: ax[2].text(left[v] + w / 2, yi, f"{100 * w:.0f}", ha="center", va="center", color="white", fontsize=8)
        left[v] += w
ax[2].set_yticks(range(len(views))); ax[2].set_yticklabels([VIEW_LAB.get(v, v) for v in views]); ax[2].invert_yaxis(); ax[2].set_xlim(0, 1)
ax[2].set_xlabel("share of queries (top-1 within fingerprint top-200)")
ax[2].legend(fontsize=7, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.2), frameon=False)
ax[2].set_title("c  V3/V3b: top-200 re-ranked by superposition (exploratory)", loc="left", fontsize=10)
for a in ax: a.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
out = os.path.join(ROOT, "figures", "fig6_crowding_stress_test.png")
fig.savefig(out, dpi=150, bbox_inches="tight"); print(out)
