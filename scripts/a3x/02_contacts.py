"""A3X step 2 (EXPLORATORY, post hoc): for every catalogue side (site, ligand class) find PDB complexes of the SAME
UniProt accession (BioLiP rows; CCD codes whose class in data/ligand_classes.tsv equals the catalogue class) and record
which ligand heavy atoms are contacted by the atlas (BURROW) site's lining residues.

Contact rule  : ligand heavy atom is "contacted" if >= 1 heavy atom of a site-lining residue (UniProt positions of the
                atlas site, chain residues mapped to UniProt by semi-global alignment, scripts/a4/common_a4.sg_map) lies
                within CONTACT_CUTOFF (4.5 A, same as PREREG AF3 / A4).
Instance pick : per (site, class, CCD) the top MAX_PDB_PER_CCD BioLiP (pdb, chain) entries by resolution (NMR /
                unknown last); within each structure every copy of the CCD is scored; the representative instance is the
                one with the most site residues in contact (ties: more contacted atoms, better resolution) - the A4 rule.
Output        : data/large/a3x/side_contacts.parquet (one row per site x class x CCD x structure tried)
CPU: N_PROC <= 8 worker processes. Status: first attempt, not verified.
"""
import gzip
import os
import sys
import tempfile
from multiprocessing import Pool

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "a4"))
sys.path.insert(0, os.path.join(HERE, "..", "a1"))
from common_a4 import CONTACT_CUTOFF, P, pdb_path, sg_map, sites  # noqa: E402

N_PROC = 8              # task CPU cap
MAX_PDB_PER_CCD = 4     # structures tried per (site, class, CCD): compute cap (named choice)
MIN_CHAIN_ID = 0.5      # chain-to-UniProt identity below this = mapping failure, entry skipped (named choice)
OUT = P("data", "large", "a3x")
STD = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS", "MET", "PHE", "PRO",
       "SER", "THR", "TRP", "TYR", "VAL", "MSE"}
BIOLIP_COLS = {0: "pdb", 1: "chain", 2: "resolution", 4: "ccd", 17: "uniprot"}


def ccd_class():
    lc = pd.read_csv(P("data", "ligand_classes.tsv"), sep="\t", dtype=str, keep_default_na=False)
    lc = lc[(lc.key_type == "ccd") & (lc.generic == "0")]
    return lc.set_index("key").ligand_class.to_dict()


def biolip_rows(accs):
    rows = []
    with gzip.open(P("data", "raw", "biolip", "BioLiP.txt.gz"), "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) > 17 and f[17] in accs:
                rows.append({v: f[k] for k, v in BIOLIP_COLS.items()})
    d = pd.DataFrame(rows)
    d["resolution"] = pd.to_numeric(d.resolution, errors="coerce")
    d.loc[~(d.resolution > 0), "resolution"] = np.inf
    return d


def one_pdb(task):
    """task = (pdb_id, [(chain, acc, seq, site_id, site_res(list), ccd, cls, resolution), ...])."""
    from Bio.PDB import MMCIFParser, NeighborSearch
    from Bio.PDB.Polypeptide import index_to_one, three_to_index
    pdb_id, jobs = task
    out = []
    path = pdb_path(pdb_id)
    if not path:
        return [dict(pdb=pdb_id, site_id=j[3], ligand_class=j[6], ccd=j[5], status="no_file") for j in jobs]
    try:
        with gzip.open(path, "rt") as fh:
            t = tempfile.NamedTemporaryFile("w", suffix=".cif", delete=False); t.write(fh.read()); t.close()
        model = next(iter(MMCIFParser(QUIET=True).get_structure(pdb_id, t.name)))
        os.unlink(t.name)
    except Exception as e:  # noqa: BLE001
        return [dict(pdb=pdb_id, site_id=j[3], ligand_class=j[6], ccd=j[5], status=f"parse_error:{e}"[:80])
                for j in jobs]
    for chain_id, acc, seq, site_id, sres, ccd, cls, resol in jobs:
        base = dict(pdb=pdb_id, chain=chain_id, acc=acc, site_id=site_id, ligand_class=cls, ccd=ccd,
                    resolution=resol)
        if chain_id not in model:
            out.append({**base, "status": "no_chain"}); continue
        res = [r for r in model[chain_id] if r.id[0] == " " or r.get_resname() == "MSE"]
        cseq = "".join(index_to_one(three_to_index("MET" if r.get_resname() == "MSE" else r.get_resname()))
                       if r.get_resname() in STD else "X" for r in res)
        if len(cseq) < 10:
            out.append({**base, "status": "short_chain"}); continue
        amap, ident = sg_map(cseq, seq)
        sset = set(sres)
        site_atoms = [a for i, r in enumerate(res) if int(amap[i]) in sset for a in r if a.element != "H"]
        if ident < MIN_CHAIN_ID or not site_atoms:
            out.append({**base, "status": "low_identity" if ident < MIN_CHAIN_ID else "site_not_resolved",
                        "chain_identity": ident}); continue
        ns = NeighborSearch(site_atoms)
        best = None
        for c in model:
            for lig in c:
                if lig.get_resname() != ccd:
                    continue
                heavy = [a for a in lig if a.element != "H"]
                hit, rset = [], set()
                for la in heavy:
                    near = ns.search(la.coord, CONTACT_CUTOFF)
                    if near:
                        hit.append(la.get_id())
                        rset.update(a.get_parent().full_id[3] for a in near)
                key = (len(rset), len(hit))
                if best is None or key > best[0]:
                    best = (key, lig, heavy, hit)
        if best is None:
            out.append({**base, "status": "ccd_absent", "chain_identity": ident}); continue
        (n_res, n_hit), lig, heavy, hit = best
        out.append({**base, "status": "ok", "chain_identity": round(ident, 3), "lig_chain": lig.get_parent().id,
                    "lig_resnum": int(lig.id[1]), "n_site_res_contact": n_res, "n_atoms_contacted": n_hit,
                    "atoms_all": sorted({a.get_id() for a in heavy}), "atoms_contacted": sorted(set(hit))})
    return out


def main():
    sys.path.insert(0, P("scripts", "a1"))
    from run_a1 import FASTA_DIR, read_fasta_dir
    pairs = pd.read_parquet(f"{OUT}/pairs.parquet")
    sides = pd.concat([pairs[[f"site_{s}", f"acc_{s}", "ligand_class"]].set_axis(["site_id", "acc", "ligand_class"],
                                                                                    axis=1) for s in "ab"])
    sides = sides.drop_duplicates().reset_index(drop=True)
    cc = ccd_class()
    bl = biolip_rows(set(sides.acc))
    bl["cls"] = bl.ccd.map(cc)
    seqs = read_fasta_dir(FASTA_DIR, set(sides.acc))
    st = sites()
    jobs = {}
    for r in sides.itertuples():
        b = bl[(bl.uniprot == r.acc) & (bl.cls == r.ligand_class)].drop_duplicates(["pdb", "chain", "ccd"])
        sres = sorted(np.unique(np.asarray(st.loc[r.site_id, "residues"], np.int64)).tolist())
        for ccd, g in b.groupby("ccd"):
            g = g.sort_values(["resolution", "pdb", "chain"]).drop_duplicates("pdb").head(MAX_PDB_PER_CCD)
            for e in g.itertuples():
                jobs.setdefault(e.pdb, []).append((e.chain, r.acc, seqs[r.acc], r.site_id, sres, ccd, r.ligand_class,
                                                   float(e.resolution)))
    print("sides", len(sides), "with BioLiP class CCD", sides.acc.isin(bl.loc[bl.cls.notna(), "uniprot"]).sum(),
          "pdb files", len(jobs), "jobs", sum(map(len, jobs.values())), flush=True)
    tasks = sorted(jobs.items(), key=lambda kv: -len(kv[1]))
    rows = []
    with Pool(N_PROC) as pool:
        for i, res in enumerate(pool.imap_unordered(one_pdb, tasks, chunksize=1)):
            rows.extend(res)
            if i % 200 == 0:
                print(i, len(tasks), flush=True)
    d = pd.DataFrame(rows)
    d.to_parquet(f"{OUT}/side_contacts.parquet", index=False)
    sides.to_parquet(f"{OUT}/sides.parquet", index=False)
    print(d.status.value_counts())


if __name__ == "__main__":
    main()
