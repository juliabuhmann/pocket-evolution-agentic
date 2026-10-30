"""A4 (c): pocket comparison for each deep-dive case.

Inputs: results/a4/<case>/ligand_evidence.json (chosen complexes), atlas site residues, AFDB v6 models.
1. Lining-residue chemistry of the two atlas sites (AFDB sequence) and of the ligand-contact residues in the complexes.
2. Ligand-atom-group contact map: for each chemical group of the ligand (e.g. PLP phosphate / N1 / O3 / C4'), the
   residues within CONTACT_CUTOFF Å on each side (closest atom, distance) -> residue-level correspondence by function.
3. Metal / heme-iron first shell: residues with a donor atom within METAL_SHELL Å of each metal ion (all copies of the
   ligand contacting the chain within the atlas site).
4. If both complexes carry ligands with shared atom names (same CCD, or heme b/c core), Kabsch superposition on those
   atoms; residue pairs whose closest-to-ligand atoms lie within PAIR_DIST Å after superposition are reported.
Outputs: results/a4/<case>/pocket_compare.json, ligand_group_contacts.tsv, superposition_pairs.tsv;
results/a4/pocket_chemistry.png. Status: first attempt, not independently verified.
"""
import gzip
import json
import os
import sys
import tempfile
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from Bio.PDB import MMCIFParser, NeighborSearch  # noqa: E402
from Bio.SVDSuperimposer import SVDSuperimposer  # noqa: E402

from common_a4 import (CASES, CONTACT_CUTOFF, RES, case_dir, case_row, pdb_path, sg_map, site_residues,  # noqa
                       uniprot_seq)

METAL_SHELL = 2.8   # Å donor–metal distance for first-shell ligands (typical Zn/Fe–N/O/S 1.9–2.4 Å + tolerance)
PAIR_DIST = 3.0     # Å between superposed closest-to-ligand atoms to call two residues positionally equivalent
HEMES = {"HEM", "HEC", "HEA", "HEB"}
# atoms used for ligand superposition (None = all shared names). FAD: isoalloxazine ring only, because FAD adopts
# different (extended vs bent) conformations between flavoprotein families; heme: Fe + porphyrin core.
SUPERPOSE_ATOMS = {"FAD": ["N1", "C2", "O2", "N3", "C4", "O4", "C4X", "N5", "C5X", "C6", "C7", "C7M", "C8", "C8M",
                           "C9", "C9A", "N10", "C10"],
                   "HEM": ["FE", "NA", "NB", "NC", "ND", "C1A", "C2A", "C3A", "C4A", "C1B", "C2B", "C3B", "C4B",
                           "C1C", "C2C", "C3C", "C4C", "C1D", "C2D", "C3D", "C4D", "CHA", "CHB", "CHC", "CHD"]}
SUPERPOSE_ATOMS["FDA"] = SUPERPOSE_ATOMS["FAD"]
for _h in ("HEC", "HEA", "HEB"):
    SUPERPOSE_ATOMS[_h] = SUPERPOSE_ATOMS["HEM"]
METALS = {"ZN", "FE", "FE2", "MN", "MG", "CO", "NI", "CU"}
# residue chemistry classes (standard biochemical grouping)
CHEM = {"hydrophobic": "AVLIMC", "aromatic": "FWY", "polar": "STNQ", "positive": "KR", "negative": "DE", "His": "H",
        "Gly/Pro": "GP"}
AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H",
       "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
       "TYR": "Y", "VAL": "V", "MSE": "M"}


def group_of(ccd, atom):
    """Chemical group of a ligand atom (CCD atom names from the wwPDB Chemical Component Dictionary)."""
    if ccd in ("PLP", "PMP", "LLP"):
        if atom in ("P", "O1P", "O2P", "O3P", "O4P"):
            return "phosphate"
        return {"N1": "N1 (pyridine)", "O3": "O3 (phenolate)", "C4A": "C4' (Schiff base C)",
                "O4A": "C4' (Schiff base C)", "N4A": "C4' (Schiff base C)"}.get(atom, "ring/methyl")
    if ccd in ("FAD", "FDA"):
        if "'" in atom:
            return "ribityl"
        if atom in ("P", "O1P", "O2P", "O3P", "PA", "O1A", "O2A", "O5B"):
            return "diphosphate"
        if atom in ("N1", "C2", "O2", "N3", "C4", "O4", "C4X", "N5", "C5X", "C6", "C7", "C7M", "C8", "C8M", "C9",
                    "C9A", "N10", "C10"):
            return "isoalloxazine"
        return "adenosine"
    if ccd in ("HEM", "HEC", "HEA", "HEB"):
        if atom == "FE":
            return "Fe"
        if atom in ("CAA", "CBA", "CGA", "O1A", "O2A", "CAD", "CBD", "CGD", "O1D", "O2D"):
            return "propionates"
        return "porphyrin"
    return "ligand"


def load(pdb_id):
    with gzip.open(pdb_path(pdb_id), "rt") as fh:
        t = tempfile.NamedTemporaryFile("w", suffix=".cif", delete=False); t.write(fh.read()); t.close()
    s = MMCIFParser(QUIET=True).get_structure(pdb_id, t.name); os.unlink(t.name)
    return next(iter(s))


def chem_frac(seq_letters):
    n = max(1, len(seq_letters))
    return {k: sum(c in v for c in seq_letters) / n for k, v in CHEM.items()}


def side_analysis(case, side, ev, cont):
    cx = ev.get("complex")
    acc, site = ev["acc"], ev["site"]
    seq = uniprot_seq(acc)
    sres = site_residues(site)
    out = dict(acc=acc, site=site, site_chem=chem_frac([seq[p - 1] for p in sres]),
               site_composition="".join(sorted(seq[p - 1] for p in sres)))
    c = cont[cont.side == side]
    out["contact_chem"] = chem_frac([a for a in c.uniprot_aa if a != "-"])
    out["n_contacts"] = len(c)
    if not cx:
        return out, None, [], None
    model = load(cx["pdb"])
    chain = model[cx["chain"]]
    lig = [r for r in model[cx["lig_chain"]] if r.get_resname() == cx["ccd"] and r.id[1] == cx["lig_resnum"]][0]
    atoms = [a for r in chain for a in r if a.element != "H" and r.id[0] == " "]
    ns = NeighborSearch(atoms)
    # PDB auth resnum -> UniProt position for the whole chain (semi-global alignment, as in step 02)
    pres = [r for r in chain if r.id[0] == " " or r.get_resname() == "MSE"]
    amap, _ = sg_map("".join(AA3.get(r.get_resname(), "X") for r in pres), seq)
    pos_of = {f"{r.id[1]}{r.id[2].strip()}": int(m) for r, m in zip(pres, amap)}
    rows = []
    for la in lig:
        if la.element == "H":
            continue
        for a in ns.search(la.coord, CONTACT_CUTOFF):
            r = a.get_parent(); key = f"{r.id[1]}{r.id[2].strip()}"
            rows.append(dict(side=side, group=group_of(cx["ccd"], la.get_id()), lig_atom=la.get_id(),
                             res=f"{AA3.get(r.get_resname(), 'X')}{pos_of.get(key, '?')}", prot_atom=a.get_id(),
                             dist=round(float(np.linalg.norm(a.coord - la.coord)), 2)))
    g = pd.DataFrame(rows)
    # first shell of metals (all metal ions in the model near the site's contact residues)
    shell = []
    heme = cx["ccd"] in HEMES
    if heme:
        centres = [(f"{cx['ccd']}{lig.id[1]}:FE", a) for a in lig if a.get_id() == "FE"]
    elif cx["ccd"] in METALS:
        centres = [(f"{r.get_resname()}{r.id[1]}", a) for ch in model for r in ch if r.get_resname() in METALS
                   for a in r]
    else:
        centres = []
    contact_pos = {int(p) for p in c.uniprot_pos}
    for name, at in centres:
        lg = []
        for a in ns.search(at.coord, METAL_SHELL):
            if a.element in ("N", "O", "S"):
                r = a.get_parent(); key = f"{r.id[1]}{r.id[2].strip()}"
                lg.append((AA3.get(r.get_resname(), "X"), pos_of.get(key, 0), a.get_id()))
        # keep centres whose ligands are in the atlas site or contact the chosen ligand copy
        if lg and any(p in contact_pos or p in set(sres.tolist()) for _, p, _ in lg):
            shell.append(dict(side=side, ion=name, ligands=[f"{aa}{p}:{an}" for aa, p, an in lg],
                              in_site=[bool(p in set(sres.tolist())) for _, p, _ in lg],
                              coord=at.coord.round(2).tolist()))
    lig_coords = {a.get_id(): a.coord for a in lig if a.element != "H"}
    closest = {}
    for _, x in g.sort_values("dist").iterrows():
        closest.setdefault(x.res, (x.prot_atom, x.dist))
    res_xyz = {}
    for r in chain:
        key = f"{r.id[1]}{r.id[2].strip()}"
        name = f"{AA3.get(r.get_resname(), 'X')}{pos_of.get(key, '?')}"
        if name in closest and closest[name][0] in r:
            res_xyz[name] = r[closest[name][0]].coord
    return out, g, shell, (lig_coords, res_xyz)


def superpose(geo_a, geo_b, atoms=None):
    la, lb = geo_a[0], geo_b[0]
    common = sorted((set(la) & set(lb)) if atoms is None else (set(la) & set(lb) & set(atoms)))
    if len(common) < 4:
        return None, []
    sup = SVDSuperimposer()
    sup.set(np.array([la[k] for k in common]), np.array([lb[k] for k in common])); sup.run()
    rot, tran = sup.get_rotran()
    pairs = []
    xb = {k: v @ rot + tran for k, v in geo_b[1].items()}
    for ra, va in geo_a[1].items():
        best = min(((float(np.linalg.norm(va - vb)), rb) for rb, vb in xb.items()), default=(None, None))
        if best[0] is not None and best[0] <= PAIR_DIST:
            pairs.append(dict(res_a=ra, res_b=best[1], dist=round(best[0], 2)))
    return dict(n_common_atoms=len(common), rmsd=round(float(sup.get_rms()), 2)), pairs


def main(cases):
    summary = {}
    for case in cases:
        d = case_dir(case)
        ev = json.load(open(os.path.join(d, "ligand_evidence.json")))
        cont = pd.read_csv(os.path.join(d, "contacts.tsv"), sep="\t", dtype={"pdb_resnum": str})
        out, groups, shells, geos = dict(case=case), [], [], {}
        for side in "ab":
            o, g, sh, geo = side_analysis(case, side, ev[f"side_{side}"], cont)
            out[f"side_{side}"] = o; shells += sh; geos[side] = geo
            if g is not None and len(g):
                groups.append(g)
        out["metal_first_shell"] = shells
        if groups:
            G = pd.concat(groups)
            tab = (G.sort_values("dist").drop_duplicates(["side", "group", "res"])
                   .groupby(["group", "side"]).apply(lambda x: " ".join(f"{r}({a},{dd})" for r, a, dd in
                                                                        zip(x.res, x.prot_atom, x.dist)))
                   .unstack("side"))
            tab.to_csv(os.path.join(d, "ligand_group_contacts.tsv"), sep="\t")
        ca, cb = (ev[f"side_{x}"].get("complex", {}).get("ccd") for x in "ab")
        same_lig = ca == cb or (ca in HEMES and cb in HEMES)  # superpose only chemically identical ligand cores
        if geos["a"] and geos["b"] and same_lig:
            core = SUPERPOSE_ATOMS.get(ca)
            sp, pairs = superpose(geos["a"], geos["b"], core)
            if sp:
                sp["atoms_used"] = "all shared atom names" if core is None else f"{ca} core subset"
            out["ligand_superposition"] = sp
            pd.DataFrame(pairs).to_csv(os.path.join(d, "superposition_pairs.tsv"), sep="\t", index=False)
            out["superposition_pairs"] = pairs
        json.dump(out, open(os.path.join(d, "pocket_compare.json"), "w"), indent=1, default=str)
        summary[case] = out
        print(case, "shell", [(s["side"], s["ligands"]) for s in shells], "sup", out.get("ligand_superposition"),
              "pairs", out.get("superposition_pairs"))
    # figure: residue chemistry of site lining vs ligand contacts, both sides, per case
    fig, axes = plt.subplots(1, len(summary), figsize=(3.2 * len(summary), 3.6), sharey=True)
    axes = np.atleast_1d(axes)
    cols = plt.get_cmap("tab10").colors
    for ax, (case, o) in zip(axes, summary.items()):
        bars = [("site A", o["side_a"]["site_chem"]), ("site B", o["side_b"]["site_chem"]),
                ("contacts A", o["side_a"]["contact_chem"]), ("contacts B", o["side_b"]["contact_chem"])]
        bottom = np.zeros(len(bars))
        for i, k in enumerate(CHEM):
            v = np.array([b[1][k] for b in bars])
            ax.bar(range(len(bars)), v, bottom=bottom, color=cols[i], label=k if ax is axes[0] else None)
            bottom += v
        ax.set_xticks(range(len(bars))); ax.set_xticklabels([b[0] for b in bars], rotation=45, ha="right", fontsize=8)
        r = case_row(case)
        ax.set_title(f"{r.rep_gene_a} vs {r.rep_gene_b}\n({r.ligand_class})", fontsize=9)
    axes[0].set_ylabel("fraction of residues")
    fig.legend(loc="lower center", ncol=len(CHEM), fontsize=8, frameon=False)
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    fig.savefig(os.path.join(RES, "pocket_chemistry.png"), dpi=150)


if __name__ == "__main__":
    main(sys.argv[1:] or list(CASES))
