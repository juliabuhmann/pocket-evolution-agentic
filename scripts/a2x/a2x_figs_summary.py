"""A2X (EXPLORATORY, not pre-registered): figures + summary from results/a2x/a2x_*.tsv (made by a2x_nn_strata.py)."""
import json, os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
O = os.path.join(ROOT, "results", "a2x")
T = lambda k, idx=0: pd.read_csv(os.path.join(O, f"a2x_{k}.tsv"), sep="\t", index_col=idx)
CL = ["ortholog", "paralog_same_species", "paralog_between_species", "remote_homolog", "same_fold_unclear", "unrelated", "undetermined"]
COL = ["#1b4965", "#5fa8d3", "#62b6cb", "#8ab17d", "#e9c46a", "#bbbbbb", "#e76f51"]
meta = json.load(open(os.path.join(O, "a2x_tables.json")))
tag = "EXPLORATORY (not pre-registered) - "

def stack(ax, d, title, horiz=False):
    left = np.zeros(len(d))
    for c, col in zip(CL, COL):
        ax.bar(range(len(d)), d[c].values, bottom=left, color=col, label=c, edgecolor="white", width=0.8)
        left += d[c].values
    ax.set_xticks(range(len(d))); ax.set_xticklabels([f"{i}\n(n={int(n):,})" for i, n in zip(d.index, d.n)], fontsize=6)
    ax.set_ylabel("share of top-1 neighbours"); ax.set_title(title, fontsize=8)

# Fig 1
c = T("1_cosine"); r = T("2_taxon_top1"); x = T("2_cosbin_x_relation_strict_hom"); xn = T("2_cosbin_x_relation_n")
fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
stack(ax[0], c, "(a) composition vs neighbour cosine")
ax[0].legend(fontsize=6, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=3)
order = ["same species", "same kingdom, other species", "cross-kingdom (same domain)", "cross-domain"]
stack(ax[1], r.loc[order], "(b) composition by partner taxonomic relation")
for rel, m in zip(order, "osd^"):
    ok = xn[rel] >= 200
    ax[2].plot(np.arange(len(x))[ok.values], x[rel][ok].values, m + "-", label=rel)
ax[2].set_xticks(range(len(x))); ax[2].set_xticklabels(x.index, fontsize=7); ax[2].set_xlabel("top-1 cosine bin")
ax[2].set_ylabel("strict homologous share (orth+paralog+remote)"); ax[2].legend(fontsize=7)
ax[2].set_title("(c) homologous share vs cosine, by relation (bins n>=200)", fontsize=8)
fig.suptitle(tag + "A2X fig 1 (not independently verified)", fontsize=9); fig.tight_layout()
fig.savefig(os.path.join(O, "a2x_fig1_cosine_taxonomy.png"), dpi=150); plt.close(fig)

# Fig 2
s = T("3_species").sort_values("strict_hom"); s["kingdom"] = s["kingdom"].fillna("no kingdom rank (protist)")
kc = {k: c for k, c in zip(sorted(s.kingdom.unique()), ["#1b4965", "#e9c46a", "#2a9d8f", "#e76f51", "#8ab17d", "#6d597a", "#999999"])}
fig = plt.figure(figsize=(15, 6)); g = fig.add_gridspec(1, 2, width_ratios=[1.3, 1])
a = fig.add_subplot(g[0]); lab = [i.rsplit(" (", 1)[0][:26] for i in s.index]
a.barh(range(len(s)), s.strict_hom, color=[kc[k] for k in s.kingdom])
a.set_yticks(range(len(s))); a.set_yticklabels(lab, fontsize=6); a.set_xlabel("strict homologous share of top-1 neighbours")
for k, col in kc.items(): a.barh([], [], color=col, label=k)
a.legend(fontsize=6, loc="lower right"); a.set_title("(a) by query proteome", fontsize=8)
b = fig.add_subplot(g[1]); rows = []
for k, nm in [("4_burrow", "burrow"), ("4_volume", "volume"), ("4_plddt", "pLDDT"), ("4_ligand_exp", "exp. ligand")]:
    d = T(k); d.index = [f"{nm} {i}" for i in d.index]; rows.append(d)
d = pd.concat(rows); stack(b, d, "(b) by site property"); b.tick_params(axis="x", labelrotation=90)
b.legend(fontsize=6, ncol=2, loc="upper center", bbox_to_anchor=(0.5, -0.4))
fig.suptitle(tag + "A2X fig 2 (not independently verified)", fontsize=9); fig.tight_layout()
fig.savefig(os.path.join(O, "a2x_fig2_species_properties.png"), dpi=150); plt.close(fig)

# summary
def md(d, cols, idx, fmt="{:.3f}"):
    L = ["| " + " | ".join([idx] + cols) + " |", "|" + "---|" * (len(cols) + 1)]
    for i, r in d.iterrows():
        L.append("| " + " | ".join([str(i)] + [("{:,}".format(int(r[c])) if c == "n" else fmt.format(r[c])) for c in cols]) + " |")
    return L
SH = ["n", "ortholog", "paralog_same_species", "paralog_between_species", "remote_homolog", "unrelated", "undetermined", "strict_hom"]
tau = meta["tau"]
S = ["# A2X - NN-view stratification (EXPLORATORY, not pre-registered)", "",
     "Status: exploratory extension of A2, first attempt, not independently verified; no CIs (raw per-query-site shares). Code: scripts/a2x/. "
     "Input: data/large/a2/fallback/nn_pairs.npz (A2 top-1/top-10 + classes, fallback mode). Classes as in A2 (same_fold_unclear shown only in tables/*.tsv). "
     f"strict_hom = ortholog + paralog(2) + remote_homolog. tau = {tau:.4f}. Figures: a2x_fig1_cosine_taxonomy.png, a2x_fig2_species_properties.png.", "",
     "**1. Top-1 composition vs neighbour cosine**"] + md(c, SH, "cos bin") + ["", "**2. By taxonomic relation of the top-1 partner** (NCBI taxdump; same species = same taxid)"] + \
    md(r.loc[order], SH, "relation") + ["", "Other-species-only (first top-10 partner with a different taxid; same queries, n=%s of %s):" % (f"{meta['n_with_other_species_in_top10']:,}", f"{meta['n_sites']:,}")] + \
    md(pd.concat([T("2_top1_vs_other_species_same_queries"), T("2_other_species_first")]), SH, "set") + [""] + \
    md(T("2_other_species_by_relation"), SH, "relation (other-sp)") + ["", "**3. By query proteome** (46 species; top 4/bottom 3 by strict_hom, outliers |z|>2 flagged; full: a2x_3_species.tsv)"]
sp = T("3_species"); sp.index = [i.rsplit(" (", 1)[0][:30] + (" *" if o else "") for i, o in zip(sp.index, sp.outlier)]
S += md(pd.concat([sp.head(4), sp.tail(3)]), ["n", "ortholog", "paralog_same_species", "remote_homolog", "unrelated", "strict_hom", "frac_partner_same_species"], "species")
S += ["", "**4. By site property** (top-1 composition)"]
for k, nm in [("4_burrow", "burrow"), ("4_volume", "volume"), ("4_plddt", "pLDDT"), ("4_ligand_exp", "ligand")]:
    S += md(T(k), SH, nm)
o1 = T("2_other_species_first").iloc[0]; t1 = T("2_top1_vs_other_species_same_queries").iloc[0]
rel = r.loc[order]; bl = T("4_burrow"); pl = T("4_plddt"); le = T("4_ligand_exp"); vo = T("4_volume")
spx = T("3_species")
S += ["", "**Findings (exploratory; descriptive, no causal claim)**",
 f"1. Homologous share rises with cosine but is flat below tau: strict_hom {c.strict_hom.iloc[0]:.2f}/{c.strict_hom.iloc[1]:.2f}/{c.strict_hom.iloc[2]:.2f} for cos<0.783, then {c.strict_hom.iloc[3]:.2f}, {c.strict_hom.iloc[4]:.2f}, {c.strict_hom.iloc[5]:.2f}; even at cos>=0.9, {c.unrelated.iloc[5]:.2f} of top-1 partners are classified unrelated.",
 f"2. Taxonomic relation matters more than cosine bin (homologous share keeps falling from cross-kingdom to cross-domain): strict_hom {rel.strict_hom.iloc[0]:.2f} (same species), {rel.strict_hom.iloc[1]:.2f} (same kingdom), {rel.strict_hom.iloc[2]:.2f} (cross-kingdom), {rel.strict_hom.iloc[3]:.2f} (cross-domain); the same-species > same-kingdom >> cross-kingdom ordering holds within every cosine bin (fig 1c), so it is not only a cosine effect. Other-species-only partners: strict_hom {o1.strict_hom:.2f} vs {t1.strict_hom:.2f} for top-1 of the same queries (paralog_same_species removed, ortholog {o1.ortholog:.2f}).",
 f"3. Proteomes: strict_hom ranges {spx.strict_hom.min():.2f}-{spx.strict_hom.max():.2f}; high end = Enterobacteriaceae/rodents (many close relatives in the set -> orthologs); plants and kinetoplastids have inflated same-species paralogs (soybean {spx.filter(like='Glycine',axis=0).paralog_same_species.iloc[0]:.2f}, T. cruzi {spx.filter(like='cruzi',axis=0).paralog_same_species.iloc[0]:.2f}); * = |z|>2.",
 f"4. Site properties: burrow tertile T1->T3 strict_hom {bl.strict_hom.iloc[0]:.2f}->{bl.strict_hom.iloc[2]:.2f}; pLDDT {pl.strict_hom.iloc[0]:.2f}->{pl.strict_hom.iloc[2]:.2f}; volume quintile Q1->Q5 {vo.strict_hom.iloc[0]:.2f}->{vo.strict_hom.iloc[4]:.2f} (non-monotone); exp. ligand label {le.strict_hom.iloc[0]:.2f} vs {le.strict_hom.iloc[1]:.2f} (n={int(le.n.iloc[0]):,}); mean top-1 cosine differs little between strata (0.86-0.89), so this is not just cosine.",
 "5. Caveats: classes come from annotation layers (A2 fallback) so unrelated is inflated where annotation is sparse (undetermined falls with pLDDT/burrow/label); strata are correlated with each other and with taxon; same-species = same taxid (strains count as different species); protists have no NCBI kingdom rank and are grouped by domain."]
open(os.path.join(O, "A2X_summary.md"), "w").write("\n".join(S) + "\n")
print(len(S))
