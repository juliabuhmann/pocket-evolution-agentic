#!/usr/bin/env python
"""Compare A4 AF3 top-model ligand poses with experimental PDB complexes of the same protein + ligand (if any).

Status: first attempt; a rough check, not a validated benchmark.

For each shared-ligand job in scripts/af3/a4_jobs.tsv:
  1. PDB entries with that UniProt accession + CCD ligand: PDBe graph API /uniprot/ligands/<acc> (first
     MAX_PDB entries by id).
  2. Download PDBe "updated" mmCIF (has per-atom SIFTS UniProt numbering), take the first model, non-H atoms.
  3. For each ligand instance with >= MIN_CONTACTS residues of <acc> within CONTACT_CUTOFF_A: experimental contact
     set (UniProt numbering, any chain of <acc>; PLP/BCAT sites can be at dimer interfaces, AF3 was run as monomer).
  4. Superpose AF3 CA atoms of the BURROW site residues onto the PDB chain with most contacts (Kabsch, same
     UniProt numbers), then ligand RMSD by matching CCD atom names (single-copy ligands) or, for ions, the distance
     from each experimental ion to the nearest AF3 ion.
  Report per (job, pdb, instance): Jaccard(AF3 contacts, PDB contacts), RMSD / ion distances.
Run in conda_envs/pocketcompare (gemmi). Output: results/a4/af3/af3_pdb_compare.tsv; downloads in data/large/pdb_a4/.
"""
import csv
import json
import os
import urllib.request

import gemmi
import numpy as np

WS = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.path.join(WS, "results/a4/af3")
AF3_OUT = os.path.join(WS, "data/large/af3_out/a4")
PDB_DIR = os.path.join(WS, "data/large/pdb_a4")
PDBE_LIG_API = "https://www.ebi.ac.uk/pdbe/graph-api/uniprot/ligands/{acc}"
PDBE_CIF = "https://www.ebi.ac.uk/pdbe/entry-files/download/{pdb}_updated.cif"
MAX_PDB = 3
CONTACT_CUTOFF_A = 4.5  # same as PREREG contact definition
MIN_CONTACTS = 3


def get(url):
    with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "a4_pdb_compare"}),
                                timeout=120) as r:
        return r.read()


def pdb_ids(acc, lig):
    d = json.loads(get(PDBE_LIG_API.format(acc=acc)))
    for e in d.get(acc, []):
        if lig in e:
            return sorted(e[lig]["pdbs"])[:MAX_PDB]
    return []


def read_pdb_atoms(pdb):
    os.makedirs(PDB_DIR, exist_ok=True)
    p = os.path.join(PDB_DIR, f"{pdb}_updated.cif")
    if not os.path.exists(p):
        open(p, "wb").write(get(PDBE_CIF.format(pdb=pdb)))
    b = gemmi.cif.read(p).sole_block()
    t = b.find("_atom_site.", ["group_PDB", "label_atom_id", "label_comp_id", "auth_asym_id", "auth_seq_id",
                               "type_symbol", "Cartn_x", "Cartn_y", "Cartn_z", "pdbx_PDB_model_num",
                               "?pdbx_sifts_xref_db_acc", "?pdbx_sifts_xref_db_num", "label_alt_id"])
    rows = []
    first_model = t[0][9]
    for r in t:
        if r[9] != first_model or r[5] in ("H", "D") or r[12] not in (".", "?", "A"):
            continue
        acc = r[10] if r.has(10) else "?"
        num = r[11] if r.has(11) else "?"
        rows.append((r[1].strip('"'), r[2], r[3], r[4], acc, int(num) if num not in ("?", ".") else None,
                     float(r[6]), float(r[7]), float(r[8])))
    return rows


def af3_atoms(cif):
    st = gemmi.read_structure(cif)
    out = []
    for ch in st[0]:
        for res in ch:
            for at in res:
                if at.element.name != "H":
                    out.append((at.name, res.name, ch.name, res.seqid.num, at.pos.x, at.pos.y, at.pos.z))
    return out


def kabsch(P, Q):
    """Return R, t so that P @ R.T + t ~ Q."""
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    return R, qc - pc @ R.T


def main():
    jobs = [r for r in csv.DictReader(open(os.path.join(WS, "scripts/af3/a4_jobs.tsv")), delimiter="\t")
            if r["role"] == "shared"]
    sites = json.load(open(os.path.join(RES, "site_residues.json")))
    af3res = {r["job"]: r for r in csv.DictReader(open(os.path.join(RES, "af3_results.tsv")), delimiter="\t")}
    out = []
    for j in jobs:
        acc, lig = j["acc"], j["ligand"]
        name = f"a4_{j['case'].lower()}_{acc.lower()}_shared_{lig.lower()}"
        cif = os.path.join(AF3_OUT, name, f"{name}_model.cif")
        ids = pdb_ids(acc, lig)
        if not ids or not os.path.exists(cif):
            out.append({"job": name, "pdb": "none" if not ids else "af3_missing"})
            continue
        A = af3_atoms(cif)
        af3_ca = {a[3]: np.array(a[4:]) for a in A if a[2] == "A" and a[0] == "CA"}
        af3_lig = [a for a in A if a[1] == lig]
        af3_contacts = set(int(x) for x in af3res[name]["contacts"].split(",") if x)
        site = sites[j["site_id"]]["residues"]
        for pdb in ids:
            P = read_pdb_atoms(pdb)
            prot = [a for a in P if a[4] == acc and a[5] is not None and a[1] != lig]
            pxyz = np.array([a[6:] for a in prot])
            ligs = {}
            for a in P:
                if a[1] == lig:
                    ligs.setdefault((a[2], a[3]), []).append(a)
            insts = []
            for key, atoms in ligs.items():
                L = np.array([a[6:] for a in atoms])
                dmin = np.linalg.norm(pxyz[:, None] - L[None], axis=-1).min(1)
                close = [prot[i] for i in np.where(dmin < CONTACT_CUTOFF_A)[0]]
                cres = {(a[2], a[5]) for a in close}
                if len({r for _, r in cres}) >= MIN_CONTACTS or lig in ("ZN", "MG", "CA", "MN"):
                    if cres:
                        insts.append((key, atoms, cres))
            if not insts:
                out.append({"job": name, "pdb": pdb, "note": "no ligand instance contacting " + acc})
                continue
            # chain for superposition: protein chain with most contacts over all instances
            chains = {}
            for _, _, cres in insts:
                for c, _ in cres:
                    chains[c] = chains.get(c, 0) + 1
            chain = max(chains, key=chains.get)
            pdb_ca = {a[5]: np.array(a[6:]) for a in prot if a[2] == chain and a[0] == "CA"}
            common = [r for r in site if r in pdb_ca and r in af3_ca]
            R, t = kabsch(np.array([af3_ca[r] for r in common]), np.array([pdb_ca[r] for r in common]))
            ca_rmsd = float(np.sqrt(((np.array([af3_ca[r] for r in common]) @ R.T + t
                                       - np.array([pdb_ca[r] for r in common])) ** 2).sum(1).mean()))
            af3_L = {a[0]: np.array(a[4:]) @ R.T + t for a in af3_lig}
            ion = len(af3_lig) == int(j["n_copies"]) and int(j["n_copies"]) >= 1 and lig in ("ZN", "MG", "CA")
            if ion:
                exp_ions = [np.array(atoms[0][6:]) for key, atoms, cres in insts if key[0] == chain or
                            any(c == chain for c, _ in cres)]
                af3_xyz = np.array([a[4:] for a in af3_lig]) @ R.T + t
                dists = [float(np.linalg.norm(af3_xyz - e, axis=1).min()) for e in exp_ions]
                pdb_cont = {r for _, _, cres in insts for c, r in cres if c == chain}
                jac = len(af3_contacts & pdb_cont) / len(af3_contacts | pdb_cont) if pdb_cont else 0
                out.append({"job": name, "pdb": pdb, "chain": chain, "instance": f"{len(exp_ions)} ions",
                            "site_ca_rmsd": round(ca_rmsd, 2), "n_site_ca": len(common),
                            "pdb_contacts": ",".join(map(str, sorted(pdb_cont))),
                            "jaccard_contacts": round(jac, 2), "lig_rmsd": "",
                            "ion_nearest_af3_dist": ";".join(f"{d:.1f}" for d in dists)})
                continue
            for key, atoms, cres in insts:
                pdb_cont = {r for c, r in cres}
                jac = len(af3_contacts & pdb_cont) / len(af3_contacts | pdb_cont)
                pairs = [(af3_L[a[0]], np.array(a[6:])) for a in atoms if a[0] in af3_L]
                rmsd = float(np.sqrt(np.mean([((x - y) ** 2).sum() for x, y in pairs]))) if pairs else None
                out.append({"job": name, "pdb": pdb, "chain": chain, "instance": f"{key[0]}:{key[1]}",
                            "site_ca_rmsd": round(ca_rmsd, 2), "n_site_ca": len(common),
                            "pdb_contacts": ",".join(map(str, sorted(pdb_cont))),
                            "pdb_contact_chains": ",".join(sorted({c for c, _ in cres})),
                            "jaccard_contacts": round(jac, 2),
                            "lig_rmsd": round(rmsd, 2) if rmsd is not None else "",
                            "n_matched_atoms": len(pairs)})
    keys = list(dict.fromkeys(k for r in out for k in r))
    with open(os.path.join(RES, "af3_pdb_compare.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t", restval="")
        w.writeheader()
        w.writerows(out)
    for r in out:
        print({k: r.get(k) for k in ("job", "pdb", "instance", "site_ca_rmsd", "jaccard_contacts", "lig_rmsd",
                                     "ion_nearest_af3_dist", "note") if r.get(k) not in (None, "")})


if __name__ == "__main__":
    main()
