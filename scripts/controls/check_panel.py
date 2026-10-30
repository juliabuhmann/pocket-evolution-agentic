#!/usr/bin/env python
"""Find members of the named control panel (DESIGN v2 §A3, reviews/R1_evolution.md C3) among atlas proteins.

Status: first attempt, not yet independently verified. Membership is decided ONLY by the criteria in PANEL below
(EC numbers, Pfam accessions, Gene3D superfamilies, all from UniProt annotations in the parquet); every row
records which criterion matched so the call can be audited. Expected outcomes per control are hypotheses, not results.

Inputs : data/derived/uniprot_annot_atlas.parquet  (UniProt fields; built by scripts/01_fetch_uniprot.py)
         data/derived/atlas_acc.list               (atlas accessions; built by scripts/00_atlas_accessions.py)
Outputs: results/controls/panel_members.tsv        (one row per control x group x protein)
         results/controls/panel_summary.tsv        (counts per control x group; species; anchor-species presence)
Run    : conda_envs/pocketcompare/bin/python scripts/controls/check_panel.py
"""
import argparse
import re
from pathlib import Path

import pandas as pd

# ---------------------------------------------------------------------------------------------------------------------
# Panel definition. Each control has >= 2 groups; a protein joins a group if it satisfies ALL given fields of the group:
#   ec      : any listed EC (exact match, or prefix match if the entry ends with '.')
#   pfam    : any listed Pfam accession
#   gene3d  : any listed Gene3D/CATH superfamily (prefix match on the CATH code)
#   name_re : regex on UniProt 'Protein names' (case-insensitive)
# role: positive  = same ligand/reaction, unrelated fold, intra-chain site -> expected high pocket similarity (hypothesis)
#       negative  = same EC but different mechanism/site (Riziotis paradigm iii-like) -> no strong expectation / lower
#       trap      = homologous across CATH topologies -> classifier must NOT call these "unrelated"
#       ligand_set= same cofactor class in several folds -> ligand-class calibration
# site: intra / partial / interface (active site formed within one chain or at an oligomer interface; from literature,
#       to be re-checked against PDB assemblies via BioLiP2)
# ---------------------------------------------------------------------------------------------------------------------
PANEL = [
    dict(control="LysRS_classI_vs_classII", role="positive", site="intra", ligand="ATP+L-lysine",
         source="Eriani 1990 Nature 347:203; class I LysRS: Terada 2002 NSMB 9:257",
         groups={"classI": dict(ec=["6.1.1.6"], pfam=["PF01921"]),
                 "classII": dict(ec=["6.1.1.6"], pfam=["PF00152"])}),
    dict(control="aaRS_classI_vs_classII", role="positive", site="intra", ligand="ATP+amino acid",
         source="Eriani 1990 Nature 347:203",
         groups={"classI": dict(ec=["6.1.1."], gene3d=["3.40.50.620"]),
                 "classII": dict(ec=["6.1.1."], gene3d=["3.30.930.10"])}),
    dict(control="catalase_vs_KatG", role="positive", site="intra", ligand="heme b",
         source="Omelchenko 2010 Biol Direct 5:31 (EC 1.11.1.6 forms)",
         groups={"monofunctional_catalase": dict(ec=["1.11.1.6"], pfam=["PF00199"]),
                 "catalase_peroxidase_KatG": dict(ec=["1.11.1.21"], pfam=["PF00141"])}),
    dict(control="PLP_aminotransferase_foldI_vs_foldIV", role="positive", site="partial", ligand="PLP",
         source="Grishin 1995 Protein Sci 4:1291; Eliot & Kirsch 2004 Annu Rev Biochem 73:383",
         groups={"foldI": dict(ec=["2.6.1."], pfam=["PF00155"]),
                 "foldIV": dict(ec=["2.6.1."], pfam=["PF01063"])}),
    dict(control="ODC_foldIII_vs_foldI", role="positive", site="partial", ligand="PLP+L-ornithine",
         source="Riziotis 2024 FEBS J 292:537 (EC 4.1.1.17)",
         groups={"foldIII_eukaryotic": dict(ec=["4.1.1.17"], pfam=["PF02784", "PF00278"]),
                 "foldI_bacterial": dict(ec=["4.1.1.17"], pfam=["PF01276"])}),
    dict(control="SOD_CuZn_vs_FeMn", role="positive", site="partial", ligand="metal (Cu/Zn vs Fe/Mn)",
         source="Omelchenko 2010 (EC 1.15.1.1); metal site, report separately from organic cofactors",
         groups={"CuZn": dict(ec=["1.15.1.1"], pfam=["PF00080"]),
                 "FeMn": dict(ec=["1.15.1.1"], pfam=["PF00081", "PF02777"])}),
    dict(control="PGM_dependent_vs_independent", role="negative", site="intra", ligand="2/3-phosphoglycerate",
         source="Riziotis 2024 / Galperin 1998 (EC 5.4.2.11 vs 5.4.2.12; different mechanisms)",
         groups={"dPGM": dict(ec=["5.4.2.11"], pfam=["PF00300"]),
                 "iPGM": dict(ec=["5.4.2.12"], pfam=["PF06415", "PF01676"])}),
    dict(control="IPP_isomerase_typeI_vs_typeII", role="negative", site="intra", ligand="IPP",
         source="Omelchenko 2010 (EC 5.3.3.2); type II is FMN-dependent",
         groups={"typeI_Nudix": dict(ec=["5.3.3.2"], gene3d=["3.90.79.10"]),
                 "typeII_TIM_FMN": dict(ec=["5.3.3.2"], gene3d=["3.20.20.70"])}),
    dict(control="PK_vs_PI3K_PI4K", role="trap", site="intra", ligand="ATP",
         source="ECOD protein-kinase X-group; Pfam clan CL0016",
         groups={"protein_kinase": dict(pfam=["PF00069", "PF07714"]),
                 "PI3K_PI4K": dict(pfam=["PF00454"])}),
    dict(control="PK_vs_ATPgrasp", role="trap", site="intra", ligand="ATP",
         source="Grishin 1999 J Mol Biol 291:239",
         groups={"protein_kinase": dict(pfam=["PF00069", "PF07714"]),
                 "ATP_grasp": dict(pfam=["PF02786", "PF02222", "PF13535", "PF08443", "PF07478", "PF02655"])}),
    dict(control="PBP_typeI_vs_typeII", role="trap", site="intra", ligand="sugar/amino acid",
         source="Fukami-Kobayashi 1999 J Mol Biol 286:279",
         groups={"typeI": dict(pfam=["PF13407", "PF00532", "PF13377"]),
                 "typeII": dict(pfam=["PF00497", "PF13416", "PF01547", "PF12849"])}),
    dict(control="FBA_classI_vs_classII", role="trap", site="intra", ligand="FBP",
         source="Same CATH superfamily 3.20.20.70 in UniProt Gene3D; homology debated -> expected same-fold/remote tier",
         groups={"classI": dict(ec=["4.1.2.13"], pfam=["PF00274"]),
                 "classII": dict(ec=["4.1.2.13"], pfam=["PF01116"])}),
    dict(control="SAM_folds", role="ligand_set", site="intra", ligand="SAM",
         source="Schubert, Blumenthal & Cheng 2003 TIBS 28:329",
         groups={"RFM_classI_MTase": dict(pfam=["PF13649", "PF08241", "PF08242", "PF01596", "PF13847"]),
                 "SET": dict(pfam=["PF00856"]),
                 "SPOUT": dict(pfam=["PF00588", "PF01746"]),
                 "radical_SAM": dict(pfam=["PF04055"])}),
    dict(control="NADPH_Rossmann_vs_AKR", role="ligand_set", site="intra", ligand="NADP(H)",
         source="Jez 1997 Biochem J 326:625 (AKR TIM barrel)",
         groups={"SDR": dict(pfam=["PF00106", "PF13561"]),
                 "AKR": dict(pfam=["PF00248"])}),
    dict(control="ATP_folds", role="ligand_set", site="intra", ligand="ATP",
         source="Moodie 1996 J Mol Biol 263:486; Dutta & Inouye 2000 TIBS 25:24 (GHKL)",
         groups={"protein_kinase": dict(pfam=["PF00069", "PF07714"]),
                 "GHKL": dict(pfam=["PF02518", "PF13589"]),
                 "ASKHA_HSP70": dict(pfam=["PF00012"]),
                 "classII_aaRS": dict(pfam=["PF00152"])}),
    dict(control="heme_folds", role="ligand_set", site="intra", ligand="heme",
         source="Smith, Kahraman & Thornton 2010 Proteins 78:2349",
         groups={"globin": dict(pfam=["PF00042"]), "P450": dict(pfam=["PF00067"]),
                 "catalase": dict(pfam=["PF00199"]), "peroxidase": dict(pfam=["PF00141"]),
                 "cyt_b5": dict(pfam=["PF00173"])}),
    dict(control="FAD_folds", role="ligand_set", site="intra", ligand="FAD",
         source="Dym & Eisenberg 2001 Protein Sci 10:1712",
         groups={"GR_family": dict(pfam=["PF07992"]), "PCMH": dict(pfam=["PF01565"]),
                 "acylCoA_DH": dict(pfam=["PF00441", "PF02770"])}),
]

# Anchor species for the presence summary (NCBI taxon IDs of the proteomes; names for readability only).
ANCHORS = {"9606": "human", "559292": "S_cerevisiae", "83333": "E_coli_K12", "3702": "A_thaliana",
           "243232": "M_jannaschii"}


def split_field(x, sep=";"):
    if not isinstance(x, str):
        return []
    return [t.strip() for t in re.split(r"[;]", x) if t.strip()]


def ec_match(ecs, wanted):
    for w in wanted:
        for e in ecs:
            if (w.endswith(".") and e.startswith(w)) or e == w:
                return e
    return None


def match_group(row, crit):
    """Return a string describing the matched criteria, or None if any criterion fails."""
    hits = []
    if "ec" in crit:
        e = ec_match(row["_ec"], crit["ec"])
        if e is None:
            return None
        hits.append(f"EC={e}")
    if "pfam" in crit:
        p = sorted(set(row["_pfam"]) & set(crit["pfam"]))
        if not p:
            return None
        hits.append("Pfam=" + ",".join(p))
    if "gene3d" in crit:
        g = sorted({x for x in row["_g3d"] for w in crit["gene3d"] if x.startswith(w)})
        if not g:
            return None
        hits.append("Gene3D=" + ",".join(g))
    if "name_re" in crit:
        if not re.search(crit["name_re"], str(row["Protein names"]), re.I):
            return None
        hits.append("name")
    return ";".join(hits)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--annot", default="data/derived/uniprot_annot_atlas.parquet")
    ap.add_argument("--acc", default="data/derived/atlas_acc.list")
    ap.add_argument("--out", default="results/controls")
    a = ap.parse_args()

    d = pd.read_parquet(a.annot)
    atlas = set(Path(a.acc).read_text().split())
    n0 = len(d)
    d = d[d["Entry"].isin(atlas)].copy()
    print(f"annotation rows {n0}; in atlas {len(d)}; atlas accessions {len(atlas)}")
    d["_ec"] = d["EC number"].apply(split_field)
    d["_pfam"] = d["Pfam"].apply(split_field)
    d["_g3d"] = d["Gene3D"].apply(split_field)
    d["_org"] = d["Organism (ID)"].astype(str)
    # Prefilter: only rows with any EC/Pfam/Gene3D the panel mentions (speed).
    rows = []
    for c in PANEL:
        for gname, crit in c["groups"].items():
            m = d.apply(lambda r: match_group(r, crit), axis=1)
            sub = d[m.notna()]
            for (_, r), why in zip(sub.iterrows(), m[m.notna()]):
                rows.append(dict(control=c["control"], role=c["role"], site=c["site"], ligand=c["ligand"],
                                 group=gname, accession=r["Entry"], taxid=r["_org"], gene=r["Gene Names (primary)"],
                                 reviewed=r["Reviewed"], ec=r["EC number"], matched=why,
                                 gene3d=r["Gene3D"], pfam=r["Pfam"], has_pdb=isinstance(r["PDB"], str),
                                 source=c["source"]))
    out = pd.DataFrame(rows)
    # Proteins matching >1 group of the same control are ambiguous -> flagged, not silently assigned.
    amb = out.groupby(["control", "accession"])["group"].transform("nunique") > 1
    out["ambiguous_group"] = amb
    Path(a.out).mkdir(parents=True, exist_ok=True)
    out.to_csv(Path(a.out) / "panel_members.tsv", sep="\t", index=False)

    ok = out[~out["ambiguous_group"]]
    summ = ok.groupby(["control", "role", "site", "group"]).agg(
        n_proteins=("accession", "nunique"), n_species=("taxid", "nunique"),
        n_with_pdb=("has_pdb", "sum")).reset_index()
    for tid, nm in ANCHORS.items():
        g = ok[ok["taxid"] == tid].groupby(["control", "group"])["gene"].apply(
            lambda s: ",".join(sorted(map(str, s.unique()))[:6]))
        summ = summ.merge(g.rename(nm).reset_index(), on=["control", "group"], how="left")
    # Ambiguous counts per control
    summ = summ.merge(out[out["ambiguous_group"]].groupby("control")["accession"].nunique()
                      .rename("n_ambiguous").reset_index(), on="control", how="left").fillna({"n_ambiguous": 0})
    # A control is usable only if every group has >= 1 member
    ng = {c["control"]: len(c["groups"]) for c in PANEL}
    present = summ.groupby("control")["group"].nunique()
    summ["all_groups_present"] = summ["control"].map(lambda c: present.get(c, 0) == ng[c])
    summ.to_csv(Path(a.out) / "panel_summary.tsv", sep="\t", index=False)
    missing = [c for c in ng if present.get(c, 0) < ng[c]]
    print(summ[["control", "group", "n_proteins", "n_species", "n_with_pdb"]].to_string(index=False))
    print("controls with a missing group:", missing or "none")


if __name__ == "__main__":
    main()
