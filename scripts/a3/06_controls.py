"""A3 step 6: control panel (DESIGN A3 controls; PREREG A.13, A.15). Panel membership from
results/controls/panel_members.tsv (scripts/controls/check_panel.py).

Per protein, ONE "active site" is chosen: the site carrying the panel ligand's class(es) (PANEL_LIGAND_CLASSES; label
of any tier - controls are not ancestry tests) with the most annotated lining residues (ties: higher burrow_score);
fallback: the site with most UniProt ACT_SITE / M-CSA residues; else the protein is skipped (counted).
For every pair of groups within a control (cross-protein, up to MAX_PER_GROUP proteins per group, seed 0), the single
active-site pair's fp32 cosine is compared with the seed-0 unrelated null (percentile) and tau; relationship class
from the classifier (A.6 fallback mode, no pairwise Foldseek here). Trap controls -> fraction 'unrelated' (A.13 QC).
aaRS class I x class II: same amino acid (same EC 6.1.1.x) vs different amino acid; LysRS-I (M. jannaschii) vs LysRS-II.
Outputs: results/a3/controls_group_pairs.tsv, controls_pairs.parquet (data/large/a3), controls_aaRS.json, controls.png
Status: first attempt.
"""
import itertools

import numpy as np
import pandas as pd

from common_a3 import (A2, CLASS_NAMES, LARGE, P, RES, SEED, U, Labels, load_tau, log, null_percentile,
                       torch_setup, unrelated_null_cos, write_json)

MAX_PER_GROUP = 200
# panel 'ligand' column -> site ligand classes that identify the active site (mapping by chemistry of the panel ligand)
PANEL_LIGAND_CLASSES = {
    "ATP": ["adenine_nucleotide"], "ATP+L-lysine": ["adenine_nucleotide", "other"],
    "ATP+amino acid": ["adenine_nucleotide", "other"], "FAD": ["FAD/FMN"], "NADP(H)": ["NAD(P)"],
    "SAM": ["SAM/SAH"], "heme": ["heme"], "heme b": ["heme"], "PLP": ["PLP"], "PLP+L-ornithine": ["PLP"],
    "FBP": ["carbohydrate", "metal:Zn", "other"], "IPP": ["other", "FAD/FMN", "metal:Mg", "metal:Mn"],
    "sugar/amino acid": ["carbohydrate", "other"], "2/3-phosphoglycerate": ["other", "carbohydrate", "metal:Mn"],
    "metal (Cu/Zn vs Fe/Mn)": ["metal:Cu", "metal:Zn", "metal:Fe", "metal:Mn"],
}
LYSRS_I = "Q57959"  # panel member: class I LysRS, M. jannaschii (results/controls/panel_members.tsv)


def main():
    torch_setup()
    tau = load_tau()["tau_cosine"]
    clf = A2.load_classifier()
    S = A2.Sites(clf)
    G = A2.GPUFingerprints(S)
    Lb = Labels()
    null = unrelated_null_cos()
    pm = pd.read_csv(P("results", "controls", "panel_members.tsv"), sep="\t")
    pm = pm[~pm.ambiguous_group]
    sites = pd.read_parquet(P("data", "derived", "sites.parquet"), columns=["site_id", "accession", "rep_burrow_score"])
    sites["row"] = np.arange(len(sites))
    lab = pd.read_parquet(P("data", "derived", "site_labels.parquet"), columns=["n_act_site_res", "n_mcsa_res"])
    sites["n_cat"] = lab.n_act_site_res.to_numpy() + lab.n_mcsa_res.to_numpy()
    lig = Lb.ligands[Lb.ligands.generic == 0].groupby(["site_id", "ligand_class"]).n_res_in_site.max().reset_index()
    lig = lig.merge(sites[["site_id", "accession", "row", "rep_burrow_score"]], on="site_id")

    def active_site(acc, classes):
        x = lig[(lig.accession == acc) & lig.ligand_class.isin(classes)]
        if len(x):
            return int(x.sort_values(["n_res_in_site", "rep_burrow_score"], ascending=False).row.iat[0]), "ligand"
        y = sites[(sites.accession == acc) & (sites.n_cat > 0)]
        if len(y):
            return int(y.sort_values(["n_cat", "rep_burrow_score"], ascending=False).row.iat[0]), "catalytic"
        return -1, "none"

    lig_by_acc = dict(tuple(lig.groupby("accession")))
    sites_by_acc = dict(tuple(sites[sites.n_cat > 0].groupby("accession")))

    def active_site_fast(acc, classes):
        x = lig_by_acc.get(acc)
        if x is not None:
            x = x[x.ligand_class.isin(classes)]
            if len(x):
                return int(x.sort_values(["n_res_in_site", "rep_burrow_score"], ascending=False).row.iat[0]), "ligand"
        y = sites_by_acc.get(acc)
        if y is not None and len(y):
            return int(y.sort_values(["n_cat", "rep_burrow_score"], ascending=False).row.iat[0]), "catalytic"
        return -1, "none"

    rng = np.random.default_rng(SEED)
    members = []
    for (ctrl, grp), g in pm.groupby(["control", "group"], sort=True):
        g = g.drop_duplicates("accession").sort_values("accession")
        if ctrl == "LysRS_classI_vs_classII" or len(g) <= MAX_PER_GROUP:
            pass
        else:
            g = g.iloc[np.sort(rng.choice(len(g), MAX_PER_GROUP, replace=False))]
        cl = PANEL_LIGAND_CLASSES[g.ligand.iat[0]]
        for r in g.itertuples():
            row, how = active_site_fast(r.accession, cl)
            members.append(dict(control=ctrl, role=r.role, group=grp, accession=r.accession, ec=r.ec, row=row,
                                how=how, species=r.taxid, gene=r.gene))
    M = pd.DataFrame(members)
    cov = M.groupby(["control", "group", "how"]).size().unstack(fill_value=0)
    log("active-site coverage\n", cov)
    cov.to_csv(f"{RES}/controls_active_site_coverage.tsv", sep="\t")
    M = M[M.row >= 0]
    pairs = []
    for ctrl, g in M.groupby("control"):
        groups = sorted(g.group.unique())
        for g1, g2 in itertools.combinations(groups, 2):
            x, y = g[g.group == g1], g[g.group == g2]
            ia, ib = np.meshgrid(np.arange(len(x)), np.arange(len(y)), indexing="ij")
            ia, ib = ia.ravel(), ib.ravel()
            df = pd.DataFrame({"control": ctrl, "role": x.role.iat[0], "group_a": g1, "group_b": g2,
                               "acc_a": x.accession.to_numpy()[ia], "acc_b": y.accession.to_numpy()[ib],
                               "row_a": x.row.to_numpy()[ia], "row_b": y.row.to_numpy()[ib],
                               "ec_a": x.ec.to_numpy()[ia], "ec_b": y.ec.to_numpy()[ib],
                               "how_a": x.how.to_numpy()[ia], "how_b": y.how.to_numpy()[ib]})
            pairs.append(df[df.acc_a != df.acc_b])
    D = pd.concat(pairs, ignore_index=True)
    a, b = D.row_a.to_numpy(np.int64), D.row_b.to_numpy(np.int64)
    D["cos"] = G.cos(a, b)
    D["cls"] = np.asarray(CLASS_NAMES)[A2.classify(clf, a, b)]
    D["null_pct"] = null_percentile(null, D.cos)
    for k in ("primary", "sens_99", "sens_99.99"):
        D[f"ge_tau_{k}"] = D.cos >= tau[k]
    D.to_parquet(f"{LARGE}/controls_pairs.parquet", index=False)
    summ = D.groupby(["control", "role", "group_a", "group_b"]).agg(
        n_pairs=("cos", "size"), median_cos=("cos", "median"), q90_cos=("cos", lambda s: s.quantile(0.9)),
        max_cos=("cos", "max"), median_null_pct=("null_pct", "median"), frac_ge_tau=("ge_tau_primary", "mean"),
        frac_ge_tau99=("ge_tau_sens_99", "mean"), frac_unrelated=("cls", lambda s: (s == "unrelated").mean()),
        frac_remote=("cls", lambda s: (s == "remote_homolog").mean()),
        frac_same_fold=("cls", lambda s: (s == "same_fold_unclear").mean()),
        frac_undetermined=("cls", lambda s: (s == "undetermined").mean())).reset_index()
    summ.to_csv(f"{RES}/controls_group_pairs.tsv", sep="\t", index=False)
    log("\n" + summ.to_string())

    # aaRS class I x class II: same vs different amino acid (EC 6.1.1.x identifies the amino acid)
    from scipy.stats import mannwhitneyu
    out = {"tau": tau}
    for ctrl in ("aaRS_classI_vs_classII",):
        x = D[(D.control == ctrl) & D.ec_a.notna() & D.ec_b.notna()].copy()
        x["same_aa"] = [len(set(str(p).split("; ")) & set(str(q).split("; "))) > 0 for p, q in zip(x.ec_a, x.ec_b)]
        r = {}
        for k, g in x.groupby("same_aa"):
            r["same_aa" if k else "different_aa"] = {
                "n_pairs": int(len(g)), "median_cos": float(g.cos.median()),
                "median_null_pct": float(g.null_pct.median()), "frac_ge_tau": float(g.ge_tau_primary.mean()),
                "frac_ge_tau99": float(g.ge_tau_sens_99.mean()), "frac_unrelated": float((g.cls == "unrelated").mean()),
                "n_ligand_both": int(((g.how_a == "ligand") & (g.how_b == "ligand")).sum())}
        if x.same_aa.any() and (~x.same_aa).any():
            r["mannwhitney_p_same_gt_diff"] = float(mannwhitneyu(x.cos[x.same_aa], x.cos[~x.same_aa],
                                                                 alternative="greater").pvalue)
        out[ctrl] = r
    ly = D[(D.control == "LysRS_classI_vs_classII")]
    out["LysRS_I_Mjannaschii_vs_LysRS_II"] = {
        "n_pairs": int(len(ly)), "median_cos": float(ly.cos.median()) if len(ly) else None,
        "max_cos": float(ly.cos.max()) if len(ly) else None,
        "median_null_pct": float(ly.null_pct.median()) if len(ly) else None,
        "frac_ge_tau": float(ly.ge_tau_primary.mean()) if len(ly) else None,
        "classes": ly.cls.value_counts().to_dict(),
        "how_classI": M[(M.control == "LysRS_classI_vs_classII") & (M.accession == LYSRS_I)].how.tolist()}
    # LysRS-I has no labelled / catalytic site: every site of LysRS-I vs every LysRS-II active site; the class I
    # catalytic signature motifs HIGH (regex H.GH) and KMSKS (regex K[MLIF]S[KA]S) are located in the sequence to
    # tell whether the best-matching site is the class I active site (motif residues among its lining residues).
    import re
    sys_ = __import__("sys"); sys_.path.insert(0, P("scripts", "a1"))
    from run_a1 import FASTA_DIR, read_fasta_dir
    seq = read_fasta_dir(FASTA_DIR, {LYSRS_I}).get(LYSRS_I, "")
    motif_res = set()
    for pat in (r"H.GH", r"K[MLIF]S[KA]S"):
        for mt in re.finditer(pat, seq):
            motif_res |= set(range(mt.start() + 1, mt.end() + 1))
    allres = pd.read_parquet(P("data", "derived", "sites.parquet"), columns=["accession", "residues"])
    s1 = np.flatnonzero(allres.accession.to_numpy() == LYSRS_I)
    s2 = M[(M.control == "LysRS_classI_vs_classII") & (M.group == "classII")].row.to_numpy(np.int64)
    if len(s1) and len(s2):
        ia, ib = np.meshgrid(s1, s2, indexing="ij")
        cc = G.cos(ia.ravel(), ib.ravel()).reshape(len(s1), len(s2))
        per_site = []
        for i, r in enumerate(s1):
            res = set(np.asarray(allres.residues.iat[r]).tolist())
            per_site.append(dict(site=S.site_id[r], n_res=len(res), motif_residues_in_site=len(res & motif_res),
                                 median_cos_vs_classII=float(np.median(cc[i])), max_cos=float(cc[i].max()),
                                 median_null_pct=float(np.median(null_percentile(null, cc[i]))),
                                 frac_ge_tau=float((cc[i] >= tau["primary"]).mean())))
        out["LysRS_I_Mjannaschii_all_sites_vs_LysRS_II_active_sites"] = {
            "n_classII_sites": int(len(s2)), "motif_residues_found": len(motif_res), "sites": per_site}
    write_json(out, f"{RES}/controls_aaRS.json")
    log(out)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    order = summ.sort_values(["role", "median_cos"]).reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(9, 0.32 * len(order) + 1.5))
    col = {"positive": "#2a7f62", "negative": "#b5523b", "trap": "#7a6cb0", "ligand_set": "#3b6ea5"}
    for i, r in order.iterrows():
        v = D[(D.control == r.control) & (D.group_a == r.group_a) & (D.group_b == r.group_b)].cos
        ax.boxplot(v, positions=[i], orientation="horizontal", widths=0.6, showfliers=False,
                   patch_artist=True, boxprops=dict(facecolor=col.get(r.role, "grey"), alpha=0.6))
    ax.axvline(tau["primary"], color="k", ls="--", lw=1, label=f"tau (99.9th pct unrelated null) = {tau['primary']:.3f}")
    ax.axvline(null[len(null) // 2], color="grey", ls=":", lw=1, label="unrelated null median")
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([f"{r.control}: {r.group_a} vs {r.group_b} ({r.role}, n={r.n_pairs})" for r in order.itertuples()],
                       fontsize=7)
    ax.set_xlabel("active-site cosine (one site per protein)")
    ax.legend(fontsize=7, loc="lower right")
    fig.tight_layout(); fig.savefig(f"{RES}/controls.png", dpi=150)


if __name__ == "__main__":
    main()
