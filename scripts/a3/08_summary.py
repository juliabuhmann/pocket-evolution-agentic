"""A3 step 8: conservative event collapse, deep-dive shortlist, figures and results/a3/A3_summary.md (tables generated
from the result files of steps 01-07; interpretation text is templated on those numbers).

Conservative event unit (in addition to the PREREG unit): cluster labels (CATH superfamily 'C..' / Ancestra root family
'F..') that co-occur on the same catalogue site are merged (union-find), so one lineage cannot appear as two units.
Deep-dive shortlist: experimental small-molecule events in the independent-origin tier, highest max cosine per ligand
class (up to SHORTLIST_PER_CLASS each), Foldseek E-value / TM proxy shown.
Status: first attempt.
"""
import json

import numpy as np
import pandas as pd

from common_a3 import A2, LARGE, RES, log

SHORTLIST_PER_CLASS = 2
SHORTLIST_N = 12


class UF:
    def __init__(self):
        self.p = {}

    def find(self, x):
        self.p.setdefault(x, x)
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def union(self, a, b):
        self.p[self.find(a)] = self.find(b)


def fmt(x, d=2):
    return "nan" if x is None or (isinstance(x, float) and not np.isfinite(x)) else f"{x:.{d}f}"


def main():
    clf = A2.load_classifier()
    S = A2.Sites(clf)
    cat = pd.read_parquet(f"{LARGE}/catalogue_exp_io.parquet")
    cat2 = pd.read_parquet(f"{LARGE}/catalogue_inf.parquet")
    fam = S.root_family
    clu = np.asarray(S.cluster_names)[S.cluster]

    def conservative(df):
        uf = UF()
        for r in np.unique(np.r_[df.row_a, df.row_b]):
            uf.union(clu[r], f"F{fam[r]}")
        ca = df.row_a.map(lambda r: uf.find(clu[r])); cb = df.row_b.map(lambda r: uf.find(clu[r]))
        lo, hi = np.minimum(ca, cb), np.maximum(ca, cb)
        return lo + "|" + hi + "|" + df.ligand_class

    cat["event_conservative"] = conservative(cat)
    cat2["event_conservative"] = conservative(cat2)
    ev = pd.read_csv(f"{RES}/catalogue_events.tsv", sep="\t")
    counts = []
    for name, df in (("experimental", cat), ("inferred_on_at_least_one_side", cat2)):
        for macro in (False, True):
            d = df[df.macromolecular == macro]
            counts.append(dict(label_tier=name, macromolecular=macro, site_pairs=len(d),
                               protein_pairs=len(set(zip(d.acc_a, d.acc_b))), events_prereg=d.event.nunique(),
                               events_conservative=d.event_conservative.nunique(),
                               events_independent_origin=(int(d.groupby("event").io_both.any().sum())
                                                          if "io_both" in d else None),
                               events_independent_origin_conservative=(
                                   int(d.groupby("event_conservative").io_both.any().sum()) if "io_both" in d else None)))
    counts = pd.DataFrame(counts)
    counts.to_csv(f"{RES}/catalogue_counts.tsv", sep="\t", index=False)
    per_class = (cat.groupby(["ligand_class"]).agg(site_pairs=("cos", "size"), events=("event", "nunique"),
                                                   events_conservative=("event_conservative", "nunique"))
                 .join(cat.groupby("event").agg(lc=("ligand_class", "first"), io=("io_both", "any"))
                       .groupby("lc").io.sum().rename("events_independent_origin"))
                 .join(cat2.groupby("ligand_class").agg(events_inferred_list=("event", "nunique")), how="outer")
                 .fillna(0).astype(int).sort_values("events", ascending=False))
    per_class.to_csv(f"{RES}/catalogue_per_class.tsv", sep="\t")

    # deep-dive shortlist
    e = ev[(ev.label_tier == "experimental") & (~ev.macromolecular) & (ev.io_tier == True)]  # noqa: E712
    e = e.sort_values("max_cos", ascending=False)
    short = e.groupby("ligand_class").head(SHORTLIST_PER_CLASS).sort_values("max_cos", ascending=False).head(SHORTLIST_N)
    short.to_csv(f"{RES}/deep_dive_shortlist.tsv", sep="\t", index=False)

    # figure: events per class
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    pc = per_class.sort_values("events")
    fig, ax = plt.subplots(figsize=(8, 7))
    y = np.arange(len(pc))
    ax.barh(y - 0.2, pc.events, 0.4, color="#3b6ea5", label="experimental (PREREG unit)")
    ax.barh(y + 0.2, pc.events_independent_origin, 0.4, color="#2a7f62", label="experimental, independent-origin tier")
    ax.set_yticks(y); ax.set_yticklabels(pc.index); ax.set_xscale("symlog"); ax.set_xlabel("independent events")
    ax.legend(fontsize=8); ax.set_title("Analogy catalogue (unrelated, cos >= tau, same ligand class)")
    fig.tight_layout(); fig.savefig(f"{RES}/catalogue_events_per_class.png", dpi=150)

    # ---------------------------------------------------------------- markdown
    m = pd.read_csv(f"{RES}/e3_main.tsv", sep="\t").set_index("analysis")
    pcl = pd.read_csv(f"{RES}/e3_per_class.tsv", sep="\t")
    hom = pd.read_csv(f"{RES}/e3_by_relationship_class.tsv", sep="\t")
    inf = pd.read_csv(f"{RES}/e3_inferred_sensitivity.tsv", sep="\t")
    js = json.load(open(f"{RES}/e3_summary.json"))
    cal = json.load(open(f"{RES}/calibration.json"))
    ctl = pd.read_csv(f"{RES}/controls_group_pairs.tsv", sep="\t")
    aars = json.load(open(f"{RES}/controls_aaRS.json"))
    toy = json.load(open(f"{RES}/toy_tests.json"))
    ps = json.load(open(f"{RES}/pairs_summary.json"))
    tau = js["tau"]

    def row(k):
        r = m.loc[k]
        p = r.get("perm_p", np.nan)
        return (f"| {k} | {fmt(r.mh_or)} | {fmt(r.ci_lo)}–{fmt(r.ci_hi)} | {fmt(r.crude_or)} | {int(r.n_pairs):,} | "
                f"{int(r.n_exposed):,} | {int(r.n_exposed_same):,} | {'' if not np.isfinite(p) else fmt(p, 4)} |")

    pr = m.loc["primary"]; sm = m.loc["small_molecule_universe"]
    L = []
    L.append("# A3 — Analogy / convergence (Q2, Q3): summary\n")
    L.append("Generated by scripts/a3/08_summary.py from results/a3/* (pipeline: scripts/a3/run_a3.sh). "
             "Status: first run, not independently verified. Classification = PREREG A.6 fallback (annotation-based "
             "'unrelated' + pairwise Foldseek/TM recheck of every unrelated pair in the E3 high cells and in the catalogue). "
             f"tau from results/a2/tau.json (A2 agent, seed-0 unrelated null): primary {tau['primary']:.4f} (99.9th pct), "
             f"99th {tau['sens_99']:.4f}, 99.99th {tau['sens_99.99']:.4f}.\n")
    L.append("## 1. E3 (PREREG E3 / A.3)\n")
    L.append(f"Universe: {ps['exp']['n_sites']:,} sites with experimental non-generic labels → {ps['exp']['n_pairs']:,} "
             f"cross-protein site pairs, of which {int(pr.n_pairs):,} unrelated after recheck. Strata: 15 volume-quintile "
             "pairs × 6 burrow-tertile pairs. CI: 1,000 two-sided cluster bootstrap resamples (cluster = pocket-domain CATH "
             "superfamily, else Ancestra root family); p: 1,000 within-cell label permutations (minimum attainable p = 1/1001).\n")
    L.append("| analysis | MH OR | 95% CI | crude OR | pairs | exposed | exposed & same ligand | perm p |")
    L.append("|---|---|---|---|---|---|---|---|")
    for k in m.index:
        L.append(row(k))
    eo = js["expected_vs_observed"]
    L.append(f"\nExpected vs observed shared-ligand pairs among unrelated pairs with cos ≥ tau: observed "
             f"{eo['any_class']['observed']:,.0f}, expected {eo['any_class']['expected_strat']:,.0f} (stratum-adjusted; "
             f"crude {eo['any_class']['expected_crude']:,.0f}) → excess {eo['any_class']['observed'] - eo['any_class']['expected_strat']:,.0f}. "
             f"Specific classes ('other' excluded): observed {eo['specific_classes']['observed']:,.0f}, expected "
             f"{eo['specific_classes']['expected_strat']:,.0f}.\n")
    na = pcl.set_index("ligand_class").loc["nucleic_acid"]
    L.append(f"**Composition caveat.** {int(na.obs_high_both):,} of the {int(pr.n_exposed_same):,} shared-ligand high pairs "
             "share `nucleic_acid` (mostly rRNA-contact surfaces of different ribosomal proteins, plus histones / HMG / "
             "nuclear-receptor DNA-binding sites). The primary OR is therefore dominated by positively charged "
             "nucleic-acid-binding surfaces. The small-molecule analyses (not pre-registered; added after seeing this) restrict "
             "the outcome or the universe to small-molecule classes (nucleic_acid, peptide and the catch-all 'other' excluded).\n")
    L.append(f"Foldseek recheck (A.6): {js['recheck_primary_high']['n_unrelated_high_annotation']:,} annotation-unrelated "
             f"high pairs checked; reclassified {json.dumps(js['recheck_primary_high']['reclassified'])}. Low-cell sample of "
             f"{js['hidden_homology_low_cells_protein_pairs']['n']:,} unrelated protein pairs: Foldseek hit rate "
             f"{js['hidden_homology_low_cells_protein_pairs']['foldseek_hit']:.4f}. **Sensitivity of this recheck is limited**: "
             "on 300 random annotation-remote-homolog site pairs of the same universe, pairwise Foldseek (3Di+AA, whole "
             "chains) gave E < 1e-3 for 8 % (orthologs 94 %, same-fold-unclear 0 %; logs/a3/foldseek_positive_check.log), "
             "so hidden remote homology among 'unrelated' pairs is not excluded by the recheck.\n")
    L.append("### Per ligand class (outcome: both sites carry class L, among unrelated pairs where ≥ 1 does; BH over classes)\n")
    L.append("| class | pairs | high | obs high both | exp (strat) | MH OR | 95% CI | perm p | BH q |")
    L.append("|---|---|---|---|---|---|---|---|---|")
    for r in pcl.sort_values("mh_or", ascending=False).itertuples():
        L.append(f"| {r.ligand_class} | {r.n_pairs:,} | {r.n_high:,} | {r.obs_high_both:.0f} | {r.exp_high_both_strat:.1f} | "
                 f"{fmt(r.mh_or)} | {fmt(r.ci_lo)}–{fmt(r.ci_hi)} | {fmt(r.perm_p, 4)} | {fmt(r.bh_q, 4)} |")
    L.append("\n### Same estimator by relationship class (tau primary; homologous classes not Foldseek-rechecked)\n")
    L.append("| class | MH OR | 95% CI | pairs | P(cos ≥ tau) | P(same) | P(same | cos ≥ tau) |")
    L.append("|---|---|---|---|---|---|---|")
    for r in hom.itertuples():
        L.append(f"| {r.rel_class} | {fmt(r.mh_or)} | {fmt(r.ci_lo)}–{fmt(r.ci_hi)} | {int(r.n_pairs):,} | {r.p_high:.4f} | "
                 f"{r.p_same:.3f} | {r.p_same_given_high:.3f} |")
    L.append("\n### Inferred-label sensitivity (exp ∪ inferred labels; all high pairs exact + 40 M random pairs weighted for the low cells; high cells NOT Foldseek-rechecked)\n")
    L.append("| analysis | MH OR | 95% CI | exposed | exposed & same |")
    L.append("|---|---|---|---|---|")
    for r in inf.itertuples():
        L.append(f"| {r.analysis} | {fmt(r.mh_or)} | {fmt(r.ci_lo)}–{fmt(r.ci_hi)} | {int(r.n_exposed):,} | {int(r.n_exposed_same):,} |")
    L.append("\n## 2. Calibration split (DESIGN A3; root families split in half, seed 0)\n")
    L.append(f"{cal['n_families']:,} root families; fit pairs {cal['n_pairs_fit']:,}, report pairs {cal['n_pairs_report']:,}.\n")
    L.append("| outcome | precision at tau, fit half | report half observed | report half predicted | base rate (report) | weighted abs. calibration error |")
    L.append("|---|---|---|---|---|---|")
    for k in ("any_class", "specific_class", "small_molecule_class"):
        c = cal[k]
        L.append(f"| {k} | {fmt(c['precision_at_tau_fit_half'], 3)} | {fmt(c['precision_at_tau_report_half_observed'], 3)} | "
                 f"{fmt(c['precision_at_tau_report_half_predicted'], 3)} | {fmt(c['base_rate_report'], 3)} | "
                 f"{fmt(c['weighted_abs_calibration_error_report'], 4)} |")
    L.append("\n## 3. Catalogue (unrelated ∧ cos ≥ tau ∧ shared specific class; Foldseek/TM rechecked)\n")
    L.append("| label tier | macromolecular | site pairs | protein pairs | events (PREREG unit) | events (conservative, lineage-merged) | IO-tier events (PREREG unit) | IO-tier events (conservative) |")
    L.append("|---|---|---|---|---|---|---|---|")
    for r in counts.itertuples():
        L.append(f"| {r.label_tier} | {r.macromolecular} | {r.site_pairs:,} | {r.protein_pairs:,} | {r.events_prereg:,} | "
                 f"{r.events_conservative:,} | {'' if r.events_independent_origin is None or pd.isna(r.events_independent_origin) else int(r.events_independent_origin)} | {'' if r.events_independent_origin_conservative is None or pd.isna(r.events_independent_origin_conservative) else int(r.events_independent_origin_conservative)} |")
    L.append("\nIndependent-origin tier (A.8) run for the experimental list only (A1 site-equivalence code, ≤ 5 deep orthologs "
             "per protein, split rank phylum/kingdom/domain). Per class: results/a3/catalogue_per_class.tsv; full lists: "
             "catalogue_pairs_experimental.tsv, catalogue_pairs_inferred.tsv, catalogue_events.tsv.\n")
    L.append("| class | site pairs | events | conservative | IO-tier events | events, inferred list |")
    L.append("|---|---|---|---|---|---|")
    for k, r in per_class.iterrows():
        L.append(f"| {k} | {r.site_pairs:,} | {r.events:,} | {r.events_conservative:,} | {r.events_independent_origin:,} | {r.events_inferred_list:,} |")
    L.append("\n### Deep-dive shortlist (experimental, small-molecule, independent-origin tier; top per class by cosine)\n")
    L.append("| class | cos | A (gene, species) | B (gene, species) | ligands A / B | Foldseek E (min) | TM max | site pairs |")
    L.append("|---|---|---|---|---|---|---|---|")
    for r in short.itertuples():
        L.append(f"| {r.ligand_class} | {r.max_cos:.3f} | {r.rep_gene_a} {r.rep_acc_a} ({r.rep_species_a}) | "
                 f"{r.rep_gene_b} {r.rep_acc_b} ({r.rep_species_b}) | {r.rep_side_a_ligands_exp} / {r.rep_side_b_ligands_exp} | "
                 f"{fmt(r.min_foldseek_evalue, 1)} | {fmt(r.max_tm, 3)} | {r.n_site_pairs} |")
    L.append("\n## 4. Controls (one active site per protein; results/a3/controls_group_pairs.tsv, controls.png)\n")
    L.append("| control | role | groups | pairs | median cos | median null pct | frac ≥ tau | frac ≥ tau99 | frac unrelated |")
    L.append("|---|---|---|---|---|---|---|---|---|")
    for r in ctl.sort_values(["role", "control"]).itertuples():
        L.append(f"| {r.control} | {r.role} | {r.group_a} vs {r.group_b} | {r.n_pairs:,} | {r.median_cos:.3f} | "
                 f"{r.median_null_pct:.1f} | {r.frac_ge_tau:.3f} | {r.frac_ge_tau99:.3f} | {r.frac_unrelated:.3f} |")
    a = aars["aaRS_classI_vs_classII"]
    L.append(f"\naaRS class I vs class II: only different-amino-acid pairs have labelled active sites on both sides "
             f"(n = {a['different_aa']['n_pairs']:,}; median null pct {a['different_aa']['median_null_pct']:.1f}; "
             f"fraction ≥ tau {a['different_aa']['frac_ge_tau']:.3f}); the same-amino-acid contrast exists only for LysRS, "
             "whose class I member (M. jannaschii Q57959) has no ligand / catalytic annotation. All three Q57959 sites "
             "vs the LysRS-II active sites: " + "; ".join(
                 f"{s['site']} ({s['n_res']} res) median cos {s['median_cos_vs_classII']:.2f}, max {s['max_cos']:.2f}, "
                 f"median null pct {s['median_null_pct']:.0f}"
                 for s in aars.get("LysRS_I_Mjannaschii_all_sites_vs_LysRS_II_active_sites", {}).get("sites", [])) +
             ". → The pre-registered primary positive control is NOT recovered by the fingerprint at tau.\n")
    L.append(f"Shuffled-label negative control: MH OR {fmt(m.loc['negative_shuffled_labels'].mh_or)} "
             f"({fmt(m.loc['negative_shuffled_labels'].ci_lo)}–{fmt(m.loc['negative_shuffled_labels'].ci_hi)}); "
             "within-cell permutation null median OR "
             f"{fmt(m.loc['primary'].get('perm_or_median', np.nan))}.\n")
    L.append("## 5. Toy tests (scripts/a3/tests/test_a3lib.py → results/a3/toy_tests.json)\n")
    for k, v in toy.items():
        if isinstance(v, dict):
            L.append(f"- {k}: passed={v.get('passed')}" + (f", MH OR {v['mh_or']:.2f}, CI {v['ci'][0]:.2f}–{v['ci'][1]:.2f}, "
                                                          f"p {v['p']:.3f}" if "ci" in v else ""))
    L.append("\n## 6. Deviations / decisions (to be copied to DEVIATIONS.md by the PI)\n")
    L.append("- TM-score for the A.6/A.14 same-fold rule: whole-chain Foldseek max(qTM, tTM) used as a proxy for the "
             "pocket-domain TM-score (domain extraction not done in the window).\n"
             "- Size-only control: A2's size threshold is |Δlog V| ≤ 0 (99.9th pct of −|Δlog V| hits the tie at 0); "
             "reported both at that threshold and count-matched to the cosine exposure (ties broken at random, seed 0).\n"
             "- Per-class OR definition (not spelled out in PREREG): outcome 'both sites carry L' among pairs where ≥ 1 does; "
             "p by the same within-cell permutations; BH over classes.\n"
             "- Small-molecule restriction (nucleic_acid / peptide / other excluded) added after seeing the class "
             "composition of the high cells — post hoc.\n"
             "- Catalogue excludes matches on the catch-all 'other' class (heterogeneous; e.g. contains ANP, glutamate, "
             "glutathione).\n"
             "- Inferred-label E3: high cells exact, low cells from a 40 M uniform pair sample (weights), no permutation p, "
             "high cells not Foldseek-rechecked (the inferred catalogue pairs were rechecked).\n"
             "- Independent-origin tier: ≤ 5 deep orthologs tried per protein (compute cap).\n"
             "- Controls: one active site per protein, labels of any tier; proteins without a labelled/catalytic site "
             "skipped (coverage in controls_active_site_coverage.tsv; often < 25 % of members).\n")
    open(f"{RES}/A3_summary.md", "w").write("\n".join(L) + "\n")
    log("written", f"{RES}/A3_summary.md")
    print(counts.to_string()); print(short[["ligand_class", "max_cos", "rep_gene_a", "rep_species_a", "rep_gene_b",
                                            "rep_species_b", "min_foldseek_evalue", "max_tm"]].to_string())


if __name__ == "__main__":
    main()
