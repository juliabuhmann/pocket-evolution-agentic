"""A4 (b): ligand evidence for each side of each deep-dive case.

1. UniProt binding / active-site / cofactor features with ECO evidence (data/derived/uniprot_annot_atlas.parquet).
2. Atlas site labels (data/derived/site_ligands.parquet) for the representative sites.
3. PDB entries (SIFTS uniprot_pdb) and BioLiP complexes of the protein with a ligand of the case's class
   (CCD -> class via data/ligand_classes.tsv). If the protein itself has none, the closest BioLiP homolog with such a
   ligand is found with mmseqs (easy-search of the UniProt sequence against BioLiP receptor sequences).
4. For the chosen complex (best resolution; own protein preferred): ligand-contact residues (heavy atoms within
   CONTACT_CUTOFF Å) computed from the local PDB mirror, mapped to the query UniProt numbering by semi-global
   alignment of the chain sequence, flagged if they are lining residues of the atlas site.
Outputs: results/a4/<case>/ligand_evidence.json, contacts.tsv. Status: first attempt, not independently verified.
"""
import gzip
import json
import os
import re
import sys
import tempfile

import numpy as np
import pandas as pd
from Bio.PDB import MMCIFParser, NeighborSearch
from Bio.PDB.Polypeptide import three_to_index, index_to_one

from common_a4 import (CASES, CONTACT_CUTOFF, N_CPU, P, biolip, case_dir, case_row, pdb_path, run, sg_map,
                       site_residues, uniprot_seq)

MMSEQS = P("conda_envs", "ancestra", "bin", "mmseqs")
MIN_HOMOLOG_ID = 0.30   # minimum mmseqs identity for a "close homolog" complex (named choice)
MAX_PDB_TRY = 6         # complexes examined per side (best resolution first)
FEAT = re.compile(r"(BINDING|ACT_SITE) (\d+)(?:\.\.(\d+))?;([^;]*(?:;\s*/[^;]*)*)")


def ccd_class():
    lc = pd.read_csv(P("data", "ligand_classes.tsv"), sep="\t", dtype=str)
    return lc[lc.key_type == "ccd"].set_index("key").ligand_class.to_dict()


def uniprot_features(acc):
    u = pd.read_parquet(P("data", "derived", "uniprot_annot_atlas.parquet")).set_index("Entry")
    if acc not in u.index:
        return dict(features=[], cofactor=None, pdb=[])
    r = u.loc[acc]
    feats = []
    for col in ("Binding site", "Active site"):
        txt = r[col] if isinstance(r[col], str) else ""
        for part in re.split(r"(?=\b(?:BINDING|ACT_SITE) \d)", txt):
            m = re.match(r"(BINDING|ACT_SITE) (\d+)(?:\.\.(\d+))?;(.*)", part.strip(), re.S)
            if not m:
                continue
            lig = re.search(r'/ligand="([^"]+)"', m.group(4)); note = re.search(r'/note="([^"]+)"', m.group(4))
            ev = re.search(r'/evidence="([^"]+)"', m.group(4))
            feats.append(dict(type=m.group(1), start=int(m.group(2)), end=int(m.group(3) or m.group(2)),
                              ligand=lig.group(1) if lig else None, note=note.group(1) if note else None,
                              evidence=ev.group(1) if ev else None))
    pdb = [x for x in str(r["PDB"]).split(";") if x and x != "nan"]
    return dict(features=feats, cofactor=r["Cofactor"] if isinstance(r["Cofactor"], str) else None, pdb=pdb)


def sifts_pdbs(acc):
    with gzip.open(P("data", "raw", "sifts", "uniprot_pdb.tsv.gz"), "rt") as fh:
        for line in fh:
            if line.startswith(acc + "\t"):
                return line.rstrip().split("\t")[1].split(";")
    return []


def homolog_complexes(acc, ccds, tmp):
    """mmseqs search of acc against BioLiP receptor chains that bind a CCD in `ccds`."""
    fa = os.path.join(tmp, "biolip.fa"); seen = {}
    cols_needed = None
    with gzip.open(P("data", "raw", "biolip", "BioLiP.txt.gz"), "rt") as fh, open(fa, "w") as out:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) > 20 and f[4] in ccds:
                k = f"{f[0]}_{f[1]}"
                if k not in seen:
                    seen[k] = f
                    out.write(f">{k}\n{f[20]}\n")
    q = os.path.join(tmp, "q.fa"); open(q, "w").write(f">{acc}\n{uniprot_seq(acc)}\n")
    m8 = os.path.join(tmp, "h.m8")
    run([MMSEQS, "easy-search", q, fa, m8, os.path.join(tmp, "mm"), "--threads", str(N_CPU), "-e", "1e-5",
         "--format-output", "query,target,fident,alnlen,evalue,bits"])
    h = pd.read_csv(m8, sep="\t", header=None, names=["q", "t", "fident", "alnlen", "evalue", "bits"])
    h = h[h.fident >= MIN_HOMOLOG_ID].sort_values("bits", ascending=False)
    rows = []
    for t in h.t:
        f = seen[t]
        rows.append(dict(pdb=f[0], chain=f[1], resolution=float(f[2]), ccd=f[4], uniprot=f[17], seq=f[20],
                         fident=float(h.loc[h.t == t, "fident"].iloc[0])))
    return rows


def chain_seq(chain):
    res = [r for r in chain if r.id[0] == " " or r.get_resname() in ("MSE",)]
    seq = "".join(index_to_one(three_to_index(r.get_resname() if r.get_resname() != "MSE" else "MET"))
                  if r.get_resname() in _STD else "X" for r in res)
    return res, seq


_STD = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS", "MET", "PHE", "PRO",
        "SER", "THR", "TRP", "TYR", "VAL", "MSE"}


def contacts(pdb_id, chain_id, ccd, acc, site):
    """Contacts of each copy of `ccd` with chain `chain_id`; returns the copy with most contacts inside the atlas site."""
    path = pdb_path(pdb_id)
    if not path:
        return None
    with gzip.open(path, "rt") as fh:
        tmpf = tempfile.NamedTemporaryFile("w", suffix=".cif", delete=False); tmpf.write(fh.read()); tmpf.close()
    s = MMCIFParser(QUIET=True).get_structure(pdb_id, tmpf.name); os.unlink(tmpf.name)
    model = next(iter(s))
    if chain_id not in model:
        return None
    ch = model[chain_id]
    res, seq = chain_seq(ch)
    amap, ident = sg_map(seq, uniprot_seq(acc))
    upos = {r.full_id[3]: int(amap[i]) for i, r in enumerate(res)}
    atoms = [a for r in res for a in r if a.element != "H"]
    ns = NeighborSearch(atoms)
    ligs = [r for c in model for r in c if r.get_resname() == ccd]
    best, sres = None, set(site_residues(site).tolist())
    score = lambda rows: (sum(v["uniprot_pos"] in sres for v in rows.values()), len(rows))  # noqa: E731
    for lig in ligs:
        rows = {}
        for la in lig:
            if la.element == "H":
                continue
            for a in ns.search(la.coord, CONTACT_CUTOFF):
                r = a.get_parent(); d = float(np.linalg.norm(a.coord - la.coord))
                k = r.full_id[3]
                if k not in rows or d < rows[k]["dist"]:
                    rows[k] = dict(pdb_resnum=f"{k[1]}{k[2].strip()}", aa=r.get_resname(), uniprot_pos=upos[k],
                                   dist=round(d, 2), prot_atom=a.get_id(), lig_atom=la.get_id())
        if best is None or score(rows) > score(best[1]):  # copy overlapping the atlas site most
            best = (lig, rows)
    if best is None:
        return None
    tab = pd.DataFrame(sorted(best[1].values(), key=lambda x: x["uniprot_pos"]))
    if len(tab):
        tab["in_site"] = tab.uniprot_pos.isin(sres)
    lig = best[0]
    return dict(pdb=pdb_id, chain=chain_id, ccd=ccd, lig_chain=lig.get_parent().id, lig_resnum=lig.id[1],
                chain_to_uniprot_identity=round(ident, 3), n_contacts=len(tab),
                frac_contacts_in_site=float(tab.in_site.mean()) if len(tab) else None,
                frac_site_contacting=float(tab.in_site.sum() / len(sres)) if len(tab) else None), tab


def main(cases):
    cc = ccd_class()
    sl = pd.read_parquet(P("data", "derived", "site_ligands.parquet"))
    for case in cases:
        r = case_row(case)
        cls = r.ligand_class
        ccds = {k for k, v in cc.items() if v == cls}
        accs = {r.rep_acc_a, r.rep_acc_b}
        bl = biolip(accs)
        out, tabs = dict(case=case, ligand_class=cls), []
        for side in "ab":
            acc, site = r[f"rep_acc_{side}"], r[f"rep_site_{side}"]
            uf = uniprot_features(acc)
            sres = set(site_residues(site).tolist())
            for f in uf["features"]:
                f["n_in_site"] = sum(p in sres for p in range(f["start"], f["end"] + 1))
            d = dict(acc=acc, site=site, n_site_res=len(sres), site_residues=sorted(sres), uniprot=uf,
                     sifts_pdb=sifts_pdbs(acc),
                     site_ligand_labels=sl[sl.site_id == site].drop(columns=["site_id", "accession"]).to_dict("records"))
            own = bl[(bl.uniprot == acc) & bl.ccd.isin(ccds)].copy()
            own["resolution"] = pd.to_numeric(own.resolution, errors="coerce").replace(-1, 99)
            d["biolip_own_class_entries"] = own[["pdb", "chain", "ccd", "resolution"]].drop_duplicates() \
                .sort_values("resolution").to_dict("records")
            allown = bl[bl.uniprot == acc].drop_duplicates(["pdb", "ccd"])
            d["biolip_own_all_ligands"] = [dict(pdb=x.pdb, chain=x.chain, ccd=x.ccd, ligand_class=cc.get(x.ccd),
                                                n_res=len(x.res_renum.split())) for x in allown.itertuples()][:40]
            cand = [dict(pdb=x.pdb, chain=x.chain, ccd=x.ccd, resolution=x.resolution, source="own")
                    for x in own.sort_values("resolution").drop_duplicates(["pdb", "chain"]).itertuples()]
            if not cand:
                with tempfile.TemporaryDirectory(dir=case_dir(case)) as tmp:
                    hom = homolog_complexes(acc, ccds, tmp)
                d["homolog_hits"] = [{k: v for k, v in h.items() if k != "seq"} for h in hom[:10]]
                cand = [dict(pdb=h["pdb"], chain=h["chain"], ccd=h["ccd"], resolution=h["resolution"],
                             source=f"homolog {h['uniprot']} id={h['fident']:.2f}") for h in hom]
            chosen = None
            seq, skipped = uniprot_seq(acc), []
            for c in cand[:MAX_PDB_TRY]:
                res = contacts(c["pdb"], c["chain"], c["ccd"], acc, site)
                if not res or res[0]["n_contacts"] == 0:
                    continue
                mism = [f"{a}{p}" for a, p in zip(res[1].aa, res[1].uniprot_pos)
                        if a in _STD and (p < 1 or index_to_one(three_to_index(a.replace("MSE", "MET"))) != seq[p - 1])]
                if c["source"] == "own" and mism:  # own-protein complex with a mutated contact residue: skip
                    skipped.append(dict(pdb=c["pdb"], chain=c["chain"], mutated_contacts=mism)); continue
                chosen = (dict(c, **res[0]), res[1]); break
            d["skipped_mutant_complexes"] = skipped
            if chosen:
                d["complex"] = chosen[0]
                t = chosen[1].assign(side=side, acc=acc, pdb=chosen[0]["pdb"], ccd=chosen[0]["ccd"])
                aa = uniprot_seq(acc)
                t["uniprot_aa"] = [aa[p - 1] if p > 0 else "-" for p in t.uniprot_pos]
                tabs.append(t)
            out[f"side_{side}"] = d
            print(case, side, acc, "uniprot feats", len(uf["features"]), "sifts", len(d["sifts_pdb"]),
                  "complex", d.get("complex", {}).get("pdb"), d.get("complex", {}).get("source"),
                  "contacts", d.get("complex", {}).get("n_contacts"),
                  "frac in site", d.get("complex", {}).get("frac_contacts_in_site"))
        json.dump(out, open(os.path.join(case_dir(case), "ligand_evidence.json"), "w"), indent=1, default=str)
        if tabs:
            pd.concat(tabs).to_csv(os.path.join(case_dir(case), "contacts.tsv"), sep="\t", index=False)


if __name__ == "__main__":
    main(sys.argv[1:] or list(CASES))
