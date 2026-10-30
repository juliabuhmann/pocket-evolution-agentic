"""A4: compile per-case numbers into results/a4/deep_dive_table.tsv (+ group-level in-site fractions, metal–metal
distances) from the outputs of steps 01–04. Figure: results/a4/ligand_group_contacts.png (contact residues per ligand
chemical group, split into inside / outside the atlas site). Status: first attempt, not independently verified.
"""
import itertools
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from common_a4 import CASES, RES, case_dir, case_row, site_residues  # noqa: E402

GROUP_ORDER = ["phosphate", "N1 (pyridine)", "O3 (phenolate)", "C4' (Schiff base C)", "ring/methyl", "isoalloxazine",
               "ribityl", "diphosphate", "adenosine", "Fe", "porphyrin", "propionates", "ligand"]


def load(case, name):
    p = os.path.join(case_dir(case), name)
    return json.load(open(p)) if os.path.exists(p) else {}


def group_in_site(case):
    """Per ligand group and side: n contact residues and how many are atlas-site lining residues."""
    d = case_dir(case)
    t = pd.read_csv(os.path.join(d, "ligand_group_contacts.tsv"), sep="\t", index_col=0)
    r = case_row(case)
    rows = []
    for side in ("a", "b"):
        if side not in t.columns:
            continue
        sres = set(site_residues(r[f"rep_site_{side}"]).tolist())
        for grp, cell in t[side].dropna().items():
            pos = [int(x.split("(")[0][1:]) for x in cell.split() if x.split("(")[0][1:].isdigit()]
            rows.append(dict(case=case, side=side, group=grp, n_contact_res=len(pos),
                             n_in_site=sum(p in sres for p in pos)))
    return pd.DataFrame(rows)


def main():
    rows, groups, metal = [], [], {}
    for case in CASES:
        r = case_row(case)
        u, lg, pc, ph = (load(case, f) for f in ("unrelatedness.json", "ligand_evidence.json", "pocket_compare.json",
                                                  "phylo_spread.json"))
        fs = [h["evalue"] for h in u.get("foldseek_full", [])]
        fsd = [h["evalue"] for h in u.get("foldseek_pocket_domain", [])]
        ua, ud = u.get("usalign_full", {}), u.get("usalign_pocket_domain", {})
        row = dict(case=case, event=r.event, ligand_class=r.ligand_class, gene_a=r.rep_gene_a, gene_b=r.rep_gene_b,
                   acc_a=r.rep_acc_a, acc_b=r.rep_acc_b, site_a=r.rep_site_a, site_b=r.rep_site_b, cos=r.max_cos,
                   tm_full_max=max(ua.get("tm_norm_a", np.nan), ua.get("tm_norm_b", np.nan)),
                   tm_domain_max=max(ud.get("tm_norm_a", np.nan), ud.get("tm_norm_b", np.nan)) if ud else np.nan,
                   foldseek_min_e_full=min(fs) if fs else np.nan, foldseek_min_e_domain=min(fsd) if fsd else np.nan,
                   shared_annotation_labels=";".join(f"{k}:{','.join(v)}" for k, v in u.get("shared_labels", {}).items()
                                                     if v) or "none",
                   same_ancestra_root=u.get("same_root_family"))
        for side in "ab":
            s = u.get(f"side_{side}", {})
            row[f"cath_pocket_{side}"] = s.get("pocket_cath")
            row[f"ecod_h_{side}"] = ",".join(s.get("ecod_h_good") or [])
            row[f"pfam_{side}"] = ",".join(s.get("pfam") or [])
            row[f"panther_{side}"] = ",".join(s.get("panther") or [])
            cx = lg.get(f"side_{side}", {}).get("complex", {})
            row[f"complex_{side}"] = f"{cx.get('pdb')}:{cx.get('chain')} {cx.get('ccd')} ({cx.get('source')})" if cx else ""
            row[f"frac_contacts_in_site_{side}"] = cx.get("frac_contacts_in_site")
            row[f"frac_site_contacting_{side}"] = cx.get("frac_site_contacting")
            p = ph.get(f"side_{side}", {})
            row[f"species_with_ortholog_{side}"] = p.get("n_species_with_ortholog")
            row[f"species_site_equivalent_{side}"] = p.get("n_species_site_equivalent")
            row[f"deepest_equivalent_split_{side}"] = p.get("deepest_equivalent_split")
            # 1:1 orthologs only (review: 1:m / m:m Ancestra pairs include paralogous globins and contamination-prone
            # nematode proteomes), from results/a4/<case>/phylo_orthologs.tsv written by step 04
            po = pd.read_csv(os.path.join(case_dir(case), "phylo_orthologs.tsv"), sep="\t")
            po = po[(po.side == side) & po.equivalent & (po.orth_type == "1:1")]
            ranks = ["genus", "family", "order", "class", "phylum", "kingdom", "domain"]
            got = [k for k in ranks if k in set(po.split_rank)]
            row[f"species_site_equivalent_1to1_{side}"] = int(po.species.nunique())
            row[f"deepest_equivalent_split_1to1_{side}"] = got[-1] if got else None
        sp = pc.get("ligand_superposition") or {}
        row["ligand_superposition_rmsd"] = sp.get("rmsd")
        row["n_positional_equivalent_residues"] = len(pc.get("superposition_pairs") or []) if sp else None
        rows.append(row)
        g = group_in_site(case)
        if len(g):
            groups.append(g)
        sh = pc.get("metal_first_shell", [])
        metal[case] = {side: [dict(ion=x["ion"], ligands=x["ligands"]) for x in sh if x["side"] == side] for side in "ab"}
        for side in "ab":
            xyz = [np.array(x["coord"]) for x in sh if x["side"] == side and not x["ion"].startswith("HE")]
            metal[case][f"metal_distances_{side}"] = [round(float(np.linalg.norm(p - q)), 2)
                                                      for p, q in itertools.combinations(xyz, 2)]
    T = pd.DataFrame(rows)
    T.to_csv(os.path.join(RES, "deep_dive_table.tsv"), sep="\t", index=False)
    G = pd.concat(groups)
    G.to_csv(os.path.join(RES, "ligand_group_in_site.tsv"), sep="\t", index=False)
    json.dump(metal, open(os.path.join(RES, "metal_first_shell.json"), "w"), indent=1)
    print(T.T.to_string()); print(G.to_string()); print(json.dumps(metal)[:1500])
    # figure
    cases = [c for c in CASES if G[G.case == c].group.nunique() > 1]  # ligands with chemical sub-groups only
    fig, axes = plt.subplots(1, len(cases), figsize=(3.3 * len(cases), 3.4))
    for ax, case in zip(np.atleast_1d(axes), cases):
        g = G[G.case == case]
        grps = [x for x in GROUP_ORDER if x in set(g.group)]
        r = case_row(case)
        for k, (side, col) in enumerate((("a", "#3b6fb6"), ("b", "#d0782a"))):
            gg = g[g.side == side].set_index("group").reindex(grps).fillna(0)
            y = np.arange(len(grps)) + (k - 0.5) * 0.38
            name = r.rep_gene_a if side == "a" else r.rep_gene_b
            ax.barh(y, gg.n_in_site, height=0.36, color=col, label=f"{name} in site")
            ax.barh(y, gg.n_contact_res - gg.n_in_site, left=gg.n_in_site, height=0.36, color=col, alpha=0.3,
                    label=f"{name} outside site")
        ax.set_yticks(range(len(grps))); ax.set_yticklabels(grps, fontsize=8); ax.invert_yaxis()
        ax.set_xlabel("contact residues (≤ 4.5 Å)", fontsize=8)
        ax.set_title(f"{r.rep_gene_a} vs {r.rep_gene_b}", fontsize=9); ax.legend(fontsize=6, frameon=False, loc="lower right")
    fig.tight_layout()
    fig.savefig(os.path.join(RES, "ligand_group_contacts.png"), dpi=150)


if __name__ == "__main__":
    main()
