"""A3 step 4: catalogue of operational-analogy candidates (DESIGN A3; PREREG catalogue unit).

Primary list   : unrelated (annotation rule + pairwise Foldseek/TM recheck, 02) AND cos >= TAU_PRIMARY AND the two sites
                 share >= 1 specific non-generic ligand class with EXPERIMENTAL evidence on both sides
                 ('other' = heterogeneous catch-all, excluded as a match).
Secondary list : same, with labels of any tier (experimental or inferred) on at least one side; pairs already in the
                 primary list are excluded. Inferred labels are by-similarity transfers (DESIGN §2.3) - lower confidence.
Independent event = (pocket-domain CATH superfamily, else Ancestra root family, of A; same of B; ligand class),
                 unordered in A/B (PREREG catalogue unit). A pair sharing two classes contributes to two events.
Flags          : macromolecular (nucleic_acid / peptide: binding surfaces rather than small-molecule pockets).
Outputs        : results/a3/catalogue_pairs_experimental.tsv, catalogue_pairs_inferred.tsv, catalogue_events.tsv
Status: first attempt.
"""
import numpy as np
import pandas as pd

from common_a3 import A2, LARGE, P, RES, U, Labels, load_tau, log, null_percentile, unrelated_null_cos

FOLDSEEK_EVALUE = float(A2.PREREG["FOLDSEEK_EVALUE"])
SAME_FOLD_TM = 0.5
MACRO = ("nucleic_acid", "peptide")


def key_frame(acc, a, b):
    x, y = acc[a], acc[b]
    sw = x > y
    return pd.DataFrame({"acc_a": np.where(sw, y, x), "acc_b": np.where(sw, x, y)})


def main():
    tau = load_tau()["tau_cosine"]["primary"]
    clf = A2.load_classifier()
    S = A2.Sites(clf)
    Lb = Labels()
    acc = S.acc.astype(str)
    spec = ~Lb.nonspecific
    null = unrelated_null_cos()
    fs = pd.read_parquet(f"{LARGE}/foldseek_recheck.parquet")[["acc_a", "acc_b", "evalue", "tm_max", "alntmscore"]]
    site = pd.read_parquet(P("data", "derived", "sites.parquet"),
                           columns=["site_id", "accession", "taxid", "n_res", "site_volume_A3", "plddt_mean",
                                    "rep_burrow_score", "residues"])
    dom = pd.read_parquet(P("data", "derived", "site_domains.parquet"), columns=["pocket_cath"])
    ann = pd.read_parquet(P("data", "derived", "uniprot_annot_atlas.parquet"),
                          columns=["Entry", "Gene Names (primary)", "Protein names", "EC number", "Pfam"]).set_index("Entry")
    prot = pd.read_csv(P("data", "derived", "proteomes.tsv"), sep="\t").set_index("taxid").mnemonic
    lig = Lb.ligands[Lb.ligands.generic == 0]
    lig_names = lig.groupby(["site_id", "ligand_class", "tier"]).ligand_name.agg(
        lambda s: ";".join(sorted(set(map(str, s)))[:6])).reset_index()
    ln = {(r.site_id, r.ligand_class, r.tier): r.ligand_name for r in lig_names.itertuples()}
    clu = np.asarray(S.cluster_names)[S.cluster]

    def build(a, b, cos, shared_mask, tier):
        k = key_frame(acc, a, b).merge(fs, how="left", on=["acc_a", "acc_b"])
        ok = ~((np.nan_to_num(k.evalue.to_numpy(float), nan=np.inf) < FOLDSEEK_EVALUE) |
               (np.nan_to_num(k.tm_max.to_numpy(float), nan=-1) >= SAME_FOLD_TM))
        checked = k.evalue.notna().to_numpy()
        rows = []
        for i in np.flatnonzero(ok):
            sa, sb = int(a[i]), int(b[i])
            for c in Lb.names(shared_mask[i]):
                ra = dict(side_a_ligands_exp=ln.get((S.site_id[sa], c, "experimental"), ""),
                          side_a_ligands_inf=ln.get((S.site_id[sa], c, "inferred"), ""),
                          side_b_ligands_exp=ln.get((S.site_id[sb], c, "experimental"), ""),
                          side_b_ligands_inf=ln.get((S.site_id[sb], c, "inferred"), ""))
                rows.append(dict(ligand_class=c, macromolecular=c in MACRO, cos=float(cos[i]),
                                 null_pct=float(null_percentile(null, cos[i])), site_a=S.site_id[sa],
                                 site_b=S.site_id[sb], acc_a=acc[sa], acc_b=acc[sb],
                                 cluster_a=clu[sa], cluster_b=clu[sb], foldseek_evalue=k.evalue.iat[i],
                                 tm_max=k.tm_max.iat[i], foldseek_checked=bool(checked[i]), label_tier=tier,
                                 row_a=sa, row_b=sb, **ra))
        df = pd.DataFrame(rows)
        if len(df) == 0:
            return df
        for s_ in ("a", "b"):
            r = df[f"row_{s_}"].to_numpy()
            df[f"species_{s_}"] = prot.reindex(site.taxid.to_numpy()[r]).to_numpy()
            df[f"gene_{s_}"] = ann["Gene Names (primary)"].reindex(df[f"acc_{s_}"]).to_numpy()
            df[f"protein_{s_}"] = ann["Protein names"].reindex(df[f"acc_{s_}"]).str[:60].to_numpy()
            df[f"ec_{s_}"] = ann["EC number"].reindex(df[f"acc_{s_}"]).to_numpy()
            df[f"pocket_cath_{s_}"] = dom.pocket_cath.to_numpy()[r]
            df[f"n_res_{s_}"] = site.n_res.to_numpy()[r]
            df[f"volume_{s_}"] = site.site_volume_A3.to_numpy()[r]
            df[f"plddt_{s_}"] = site.plddt_mean.to_numpy()[r].round(1)
        lo = np.minimum(df.cluster_a, df.cluster_b); hi = np.maximum(df.cluster_a, df.cluster_b)
        df["event"] = lo + "|" + hi + "|" + df.ligand_class
        return df.sort_values("cos", ascending=False).reset_index(drop=True)

    # primary (experimental both sides)
    e = np.load(f"{LARGE}/pairs_exp.npz")
    cls = np.load(f"{LARGE}/pairs_exp_cls_rechecked.npy")
    a, b, cos = e["a"].astype(np.int64), e["b"].astype(np.int64), e["cos"]
    sh = Lb.exp[a] & Lb.exp[b] & spec
    m = (cls == U) & (cos >= tau) & (sh != 0)
    cat = build(a[m], b[m], cos[m], sh[m], "experimental")
    log("primary catalogue rows", len(cat))
    # secondary (any tier)
    h = np.load(f"{LARGE}/pairs_inf_high.npz")
    ha, hb, hc = h["a"].astype(np.int64), h["b"].astype(np.int64), h["cos"]
    shi = Lb.any[ha] & Lb.any[hb] & spec
    mi = (h["cls"] == U) & (hc >= tau) & (shi != 0)
    # exclude pairs whose every shared class is already experimental on both sides
    shi_new = shi & ~(Lb.exp[ha] & Lb.exp[hb])
    mi &= shi_new != 0
    cat2 = build(ha[mi], hb[mi], hc[mi], shi_new[mi], "inferred_on_at_least_one_side")
    log("secondary catalogue rows", len(cat2))
    cat.drop(columns=["row_a", "row_b"]).to_csv(f"{RES}/catalogue_pairs_experimental.tsv", sep="\t", index=False)
    cat2.drop(columns=["row_a", "row_b"]).to_csv(f"{RES}/catalogue_pairs_inferred.tsv", sep="\t", index=False)
    cat.to_parquet(f"{LARGE}/catalogue_exp.parquet", index=False)
    cat2.to_parquet(f"{LARGE}/catalogue_inf.parquet", index=False)

    ev = []
    for name, df in (("experimental", cat), ("inferred_on_at_least_one_side", cat2)):
        if len(df) == 0:
            continue
        g = df.groupby("event")
        x = g.agg(ligand_class=("ligand_class", "first"), macromolecular=("macromolecular", "first"),
                  n_site_pairs=("cos", "size"), max_cos=("cos", "max"), max_null_pct=("null_pct", "max"),
                  n_proteins=("acc_a", lambda s: len(set(s) | set(df.loc[s.index, "acc_b"]))),
                  n_species=("species_a", lambda s: len(set(s) | set(df.loc[s.index, "species_b"]))),
                  min_foldseek_evalue=("foldseek_evalue", "min"), max_tm=("tm_max", "max")).reset_index()
        rep = df.loc[g.cos.idxmax()].set_index("event")
        for c in ("site_a", "site_b", "acc_a", "acc_b", "gene_a", "gene_b", "protein_a", "protein_b", "species_a",
                  "species_b", "pocket_cath_a", "pocket_cath_b", "side_a_ligands_exp", "side_b_ligands_exp",
                  "side_a_ligands_inf", "side_b_ligands_inf"):
            x["rep_" + c] = rep[c].reindex(x.event).to_numpy()
        x["label_tier"] = name
        ev.append(x)
    ev = pd.concat(ev, ignore_index=True).sort_values(["label_tier", "max_cos"], ascending=[True, False])
    ev.to_csv(f"{RES}/catalogue_events.tsv", sep="\t", index=False)
    s = ev.groupby(["label_tier", "macromolecular"]).size()
    log("events\n", s, "\nby class\n", ev.groupby(["label_tier", "ligand_class"]).size())


if __name__ == "__main__":
    main()
