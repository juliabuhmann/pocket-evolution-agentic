"""A3X step 3 (EXPLORATORY, post-hoc refinement of the A3 catalogue; NOT pre-registered): ligand-moiety concordance
of the two sites of each small-molecule experimental catalogue site pair.

RULE (fixed before any concordance number was computed):
  contacted set C_side = ligand heavy-atom names contacted by the site's lining residues (02_contacts.py, 4.5 A).
  Primary (same CCD): if a CCD code has a complex with the site on both sides, use the common CCD with the largest
    min(site residues in contact) over the two sides; universe U = atom names modelled in both instances;
    J = |Ca & Cb| / |Ca | Cb| on U.  CONCORDANT iff J >= JACCARD_MIN (0.5).  J = 0 if the ligand is not contacted
    by the site on one side ("ligand not in site").
  Secondary (cross CCD, no common code): same J over the shared atom-name vocabulary, only if that vocabulary covers
    >= CROSS_MIN_SHARED of each ligand's heavy atoms (close analogs with standard naming, e.g. HEM/HEC, FAD/FMN,
    ATP/ADP, NAD/NAP, SAM/SAH); otherwise "not comparable".
  Metal-ion / metal-cluster classes (metal:*): whole ligand = one moiety, concordant iff both sides contact it
    (reported separately as "trivial").
Event = A3 PREREG unit; lineage-merged = A3 conservative unit (01_events.py). An event is concordant if >= 1 of its
assessable site pairs is concordant (IO-tier: the same pair must also be io_both).
Outputs: results/a3x/site_pair_concordance.tsv, results/a3x/events_concordance.tsv, results/a3x/A3X_summary.md
Status: first attempt, not verified.
"""
import importlib.util
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
P = lambda *a: os.path.join(ROOT, *a)  # noqa: E731
LARGE, RES = P("data", "large", "a3x"), P("results", "a3x")
os.makedirs(RES, exist_ok=True)
JACCARD_MIN = 0.5        # task rule, fixed before computing
CROSS_MIN_SHARED = 0.5   # cross-CCD comparability threshold (named choice, secondary analysis only)
TOP_N = 10
JACCARD_SENS = 0.7       # sensitivity threshold (added after seeing CKX7/dauA at J = 0.52; reported alongside, not primary)
# AMENDMENT (made after the first run, post hoc): cross-CCD comparison only within classes whose CCD atom names follow
# shared nucleotide / porphyrin / flavin nomenclature. In the first run, lipid and carbohydrate cross-CCD pairs matched on
# generic names (C1, O1, ...) that do not denote equivalent atoms; these are now "not comparable".
CROSS_CCD_CLASSES = {"heme", "FAD/FMN", "NAD(P)", "adenine_nucleotide", "other_nucleotide", "SAM/SAH", "PLP", "CoA"}

# chemical-group annotation of contacted atoms (A4 definition, scripts/a4/03_pocket_compare.group_of) - display only
_src = open(P("scripts", "a4", "03_pocket_compare.py")).read()
_ns = {}
exec(_src[_src.index("def group_of"):_src.index("def load(")], _ns)  # noqa: S102 - reuse the A4 function verbatim
group_of = _ns["group_of"]


def best_instance(d):
    d = d.assign(_r=-d.resolution.fillna(np.inf))
    return d.sort_values(["n_site_res_contact", "n_atoms_contacted", "_r"], ascending=False).iloc[0]


def jac(ia, ib, universe):
    ca, cb = set(ia.atoms_contacted) & universe, set(ib.atoms_contacted) & universe
    u = ca | cb
    return (len(ca & cb) / len(u)) if u else 0.0, len(ca), len(cb), len(universe)


def groups(ccd, atoms, universe):
    """'group n_contacted/n_atoms' per A4 chemical group (only for CCDs that group_of splits)."""
    tot = pd.Series([group_of(ccd, a) for a in sorted(universe)]).value_counts()
    if list(tot.index) == ["ligand"]:
        return ""
    hit = pd.Series([group_of(ccd, a) for a in atoms], dtype=object).value_counts()
    return " ".join(f"{g.split(' ')[0]} {int(hit.get(g, 0))}/{n}" for g, n in tot.items())


def compare(ka, kb, cls, inst):
    A, B = inst.get(ka), inst.get(kb)
    if A is None or B is None:
        return dict(status="no_complex_" + ("both" if A is None and B is None else ("a" if A is None else "b")))
    common = set(A) & set(B)
    if cls.startswith("metal:"):
        ccd = max(common, key=lambda c: min(A[c].n_site_res_contact, B[c].n_site_res_contact)) if common else None
        ia = A[ccd] if ccd else max(A.values(), key=lambda r: r.n_site_res_contact)
        ib = B[ccd] if ccd else max(B.values(), key=lambda r: r.n_site_res_contact)
        ok = ia.n_site_res_contact > 0 and ib.n_site_res_contact > 0
        return dict(status="trivial_metal", ccd_a=ia.ccd, ccd_b=ib.ccd, jaccard=float(ok), concordant=bool(ok),
                    pdb_a=ia.pdb, pdb_b=ib.pdb)
    if common:
        ccd = max(common, key=lambda c: (min(A[c].n_site_res_contact, B[c].n_site_res_contact), c))
        ia, ib = A[ccd], B[ccd]
        U = set(ia.atoms_all) & set(ib.atoms_all)
        status = "same_ccd"
    else:
        best = None
        for ca, ia in A.items():
            for cb, ib in B.items():
                U = set(ia.atoms_all) & set(ib.atoms_all)
                cov = min(len(U) / max(1, len(ia.atoms_all)), len(U) / max(1, len(ib.atoms_all)))
                key = (cov >= CROSS_MIN_SHARED, min(ia.n_site_res_contact, ib.n_site_res_contact), cov)
                if best is None or key > best[0]:
                    best = (key, ia, ib, U)
        _, ia, ib, U = best
        status = "cross_ccd" if best[0][0] and cls in CROSS_CCD_CLASSES else "cross_ccd_not_comparable"
    j, na, nb, nu = jac(ia, ib, U)
    out = dict(status=status, ccd_a=ia.ccd, ccd_b=ib.ccd, pdb_a=f"{ia.pdb}_{ia.chain}", pdb_b=f"{ib.pdb}_{ib.chain}",
               n_atoms_universe=nu, n_contacted_a=na, n_contacted_b=nb, n_site_res_contact_a=ia.n_site_res_contact,
               n_site_res_contact_b=ib.n_site_res_contact,
               groups_a=groups(ia.ccd, set(ia.atoms_contacted) & U, U), groups_b=groups(ib.ccd, set(ib.atoms_contacted) & U, U))
    if status != "cross_ccd_not_comparable":
        out.update(jaccard=round(j, 3), concordant=bool(j >= JACCARD_MIN))
    return out


def main():
    pairs = pd.read_parquet(f"{LARGE}/pairs.parquet")
    sc = pd.read_parquet(f"{LARGE}/side_contacts.parquet")
    ok = sc[sc.status == "ok"]
    inst = {}
    for (s, c, ccd), g in ok.groupby(["site_id", "ligand_class", "ccd"]):
        inst.setdefault((s, c), {})[ccd] = best_instance(g)
    rows = [compare((r.site_a, r.ligand_class), (r.site_b, r.ligand_class), r.ligand_class, inst)
            for r in pairs.itertuples()]
    keep = ["ligand_class", "cos", "site_a", "site_b", "acc_a", "acc_b", "gene_a", "gene_b", "species_a", "species_b",
            "event", "event_conservative", "io_both"]
    d = pd.concat([pairs[keep].reset_index(drop=True), pd.DataFrame(rows)], axis=1)
    d["assessable"] = d.concordant.notna()
    d["concordant"] = d.concordant.fillna(False).astype(bool)
    d["concordant_sens"] = d.assessable & (d.jaccard >= JACCARD_SENS)
    d["primary_assessable"] = d.status == "same_ccd"
    d.sort_values("cos", ascending=False).to_csv(f"{RES}/site_pair_concordance.tsv", sep="\t", index=False)

    def ev_table(col):
        g = d.groupby(col)
        e = g.agg(ligand_class=("ligand_class", "first"), n_pairs=("cos", "size"), max_cos=("cos", "max"),
                  io_any=("io_both", "any")).reset_index()
        for tag, m in (("primary", d.primary_assessable), ("any", d.assessable)):
            x = d[m]
            e[f"assessable_{tag}"] = e[col].isin(x[col])
            e[f"concordant_{tag}"] = e[col].isin(x.loc[x.concordant.astype(bool), col])
            e[f"io_concordant_{tag}"] = e[col].isin(x.loc[x.concordant.astype(bool) & x.io_both, col])
        x = d[d.concordant_sens]
        e["concordant_sens_J07"] = e[col].isin(x[col])
        e["io_concordant_sens_J07"] = e[col].isin(x.loc[x.io_both, col])
        e["unit"] = "PREREG_event" if col == "event" else "lineage_merged"
        return e.rename(columns={col: "event_id"})

    ev = pd.concat([ev_table("event"), ev_table("event_conservative")], ignore_index=True)
    ev.to_csv(f"{RES}/events_concordance.tsv", sep="\t", index=False)
    write_summary(d, ev, sc)


def frac(a, b):
    return f"{a}/{b} ({a / b:.0%})" if b else "0/0"


def write_summary(d, ev, sc):
    L = ["# A3X — ligand-moiety concordance of the small-molecule catalogue (EXPLORATORY, post hoc)", "",
         "Not pre-registered; added after A4 found that CKX7/dauA pair different FAD sub-sites. Scripts: "
         "`scripts/a3x/01_events.py` → `02_contacts.py` → `03_concordance.py` (this file is generated). Status: first "
         "run, not independently verified.", "",
         f"**Rule (fixed before computing):** contacted atoms = ligand heavy atoms ≤ 4.5 Å from a heavy atom of the "
         f"atlas site's lining residues, in a PDB complex of the *same* UniProt accession (BioLiP rows; CCD class = "
         f"catalogue class; ≤ 4 best-resolution entries per CCD; instance with most site residues in contact). "
         f"Primary: same CCD on both sides, Jaccard over atom names (modelled in both) ≥ {JACCARD_MIN} ⇒ concordant; "
         f"ligand not contacted by the site on a side ⇒ J = 0. Secondary: cross-CCD analogs (HEM/HEC, FAD/FMN, ATP/ADP…) "
         f"over the shared atom-name vocabulary if it covers ≥ {CROSS_MIN_SHARED} of each ligand. metal:* classes are "
         f"one moiety (trivially concordant if both sites contact the ion/cluster) and are tabulated separately.", "",
         "## Coverage"]
    L.append(f"Site pairs {len(d)}; status: " + ", ".join(f"{k} {v}" for k, v in d.status.value_counts().items()) + ". "
             f"Structures tried {len(sc)}; status: " + ", ".join(f"{k} {v}" for k, v in sc.status.value_counts().items()) + ".")
    L += ["", "## Site pairs and events by ligand class (assessable = primary same-CCD or secondary cross-CCD)", "",
          "| class | site pairs conc./assessable | of which same-CCD conc./assess. | events conc./assess. | lineage-merged conc./assess. | median J |",
          "|---|---|---|---|---|---|"]
    evp, evc = ev[ev.unit == "PREREG_event"], ev[ev.unit == "lineage_merged"]
    order = d.groupby("ligand_class").size().sort_values(ascending=False).index
    for c in order:
        x = d[(d.ligand_class == c) & d.assessable]; xp = x[x.primary_assessable]
        ep, ec = evp[evp.ligand_class == c], evc[evc.ligand_class == c]
        L.append(f"| {c} | {frac(int(x.concordant.astype(bool).sum()), len(x))} | {frac(int(xp.concordant.astype(bool).sum()), len(xp))} | "
                 f"{frac(int(ep.concordant_any.sum()), int(ep.assessable_any.sum()))} | "
                 f"{frac(int(ec.concordant_any.sum()), int(ec.assessable_any.sum()))} | "
                 f"{x.jaccard.median():.2f} |" if len(x) else f"| {c} | 0/0 | | | | |")
    nm = ~d.ligand_class.str.startswith("metal:")
    L += ["", "## Totals (non-metal = moiety question is non-trivial)", "",
          "| subset | unit | total | assessable | concordant | IO-tier concordant (same pair io_both) |", "|---|---|---|---|---|---|"]
    for lab, mask_fn in (("all small-molecule", lambda e: np.ones(len(e), bool)),
                         ("non-metal", lambda e: ~e.ligand_class.str.startswith("metal:").to_numpy())):
        for unit, e in (("site pairs", None), ("PREREG events", evp), ("lineage-merged events", evc)):
            for tag in ("any", "primary"):
                if lab != "non-metal" and tag == "primary":
                    continue  # metal classes are never same-CCD-assessed, so 'primary' equals the non-metal row
                if unit == "site pairs":
                    x = d[nm] if lab == "non-metal" else d
                    a = x.assessable if tag == "any" else x.primary_assessable
                    L.append(f"| {lab} ({tag}) | {unit} | {len(x)} | {int(a.sum())} | {int(x.concordant[a].astype(bool).sum())} | "
                             f"{int((x.concordant[a].astype(bool) & x.io_both[a]).sum())} |")
                else:
                    y = e[mask_fn(e)]
                    L.append(f"| {lab} ({tag}) | {unit} | {len(y)} (IO {int(y.io_any.sum())}) | {int(y[f'assessable_{tag}'].sum())} | "
                             f"{int(y[f'concordant_{tag}'].sum())} | {int(y[f'io_concordant_{tag}'].sum())} |")
    L += ["", f"**Sensitivity J ≥ {JACCARD_SENS}** (post hoc): lineage-merged events concordant "
          f"{int(evc.concordant_sens_J07.sum())}/{int(evc.assessable_any.sum())} (IO {int(evc.io_concordant_sens_J07.sum())}); "
          f"non-metal {int(evc[~evc.ligand_class.str.startswith('metal:')].concordant_sens_J07.sum())}/"
          f"{int(evc[~evc.ligand_class.str.startswith('metal:')].assessable_any.sum())}. Non-metal assessable pairs with "
          f"0.5 ≤ J < {JACCARD_SENS}: {int((nm & d.assessable & d.jaccard.between(0.5, JACCARD_SENS, inclusive='left')).sum())}.",
          f"AMENDMENT (post hoc, after first run): cross-CCD comparison limited to {', '.join(sorted(CROSS_CCD_CLASSES))}; "
          "lipid/carbohydrate cross-CCD pairs had matched on generic atom names and are now 'not comparable'.", "",
          "**A4 check** (representative pairs; groups = contacted/modelled atoms per A4 chemical group):", ""]
    for ga, gb in (("BCAT2", "cysM"), ("CKX7", "dauA"), ("ccpA", "HBB"), ("PLEKHA8", "SPHK1")):
        y = d[((d.gene_a == ga) & (d.gene_b == gb)) | ((d.gene_a == gb) & (d.gene_b == ga))].head(1)
        for r in y.itertuples():
            L.append(f"- {ga}/{gb}: {r.status}, J = {r.jaccard if pd.notna(r.jaccard) else 'n/a'}; "
                     f"{r.groups_a if isinstance(r.groups_a, str) and r.groups_a else '-'} | "
                     f"{r.groups_b if isinstance(r.groups_b, str) and r.groups_b else '-'}")
    L += ["", "**Caveat (interpretation):** with '≥ 1 site-residue atom within 4.5 Å' a few lining residues already contact "
          "most atoms of a small ligand (PLP, nucleotides), so J is permissive; it discriminates mainly for extended ligands "
          "(FAD/NAD). A4 (residue-level) called BCAT2/cysM partly offset and CKX7/dauA non-equivalent; here both pass J ≥ 0.5 "
          "(CKX7/dauA only marginally; fails J ≥ 0.7). The instance picker (max site contacts over ≤ 4 structures/CCD) also "
          "favours concordance. Treat 'concordant' as 'not excluded', not as 'same moiety confirmed'."]
    t = d[nm & (d.concordant == True)].sort_values("cos", ascending=False).drop_duplicates("event_conservative")  # noqa: E712
    L += ["", f"## Top concordant lineage-merged events (non-metal; best pair per event by cosine; top {TOP_N})", "",
          "| class | cos | A (gene, species) | B (gene, species) | CCD A/B | J | contacted groups A / B | IO |", "|---|---|---|---|---|---|---|---|"]
    for r in t.head(TOP_N).itertuples():
        L.append(f"| {r.ligand_class} | {r.cos:.3f} | {r.gene_a} {r.acc_a} ({r.species_a}) | {r.gene_b} {r.acc_b} ({r.species_b}) | "
                 f"{r.ccd_a}/{r.ccd_b} | {r.jaccard:.2f} | {r.groups_a or '-'} / {r.groups_b or '-'} | {'Y' if r.io_both else ''} |")
    open(f"{RES}/A3X_summary.md", "w").write("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
