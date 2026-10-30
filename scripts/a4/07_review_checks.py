"""Reviewer re-checks of the A4 deep dives (results/a4/REVIEW.md). Usage: .venv/bin/python scripts/a4/07_review_checks.py <project root>
First-pass reviewer script, not independently verified. PDB residues are mapped to UniProt numbering by global
alignment to the AFDB model sequence."""

import gzip, io, json, sys, os
import numpy as np
from Bio.PDB import MMCIFParser, NeighborSearch
from Bio.PDB.Polypeptide import three_to_index, index_to_one
from Bio import Align
from Bio.SVDSuperimposer import SVDSuperimposer

ROOT = sys.argv[1]
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # scripts/
from project_paths import env_path  # noqa: E402  (external data locations; see config/paths.example.env)
PDB = env_path("PDB_MIRROR")
MOD = f"{ROOT}/data/large/a4/models"
P = MMCIFParser(QUIET=True)


def load(pid):
    with gzip.open(f"{PDB}/{pid[1:3]}/{pid}.cif.gz", "rt") as fh:
        return P.get_structure(pid, io.StringIO(fh.read()))[0]


def one(r):
    try:
        return index_to_one(three_to_index(r.get_resname()))
    except Exception:
        return "M" if r.get_resname() == "MSE" else "X"


def unpmap(chain, acc):
    m = P.get_structure(acc, f"{MOD}/AF-{acc}-F1-model_v6.cif")[0]
    ref = "".join(one(r) for r in m.get_residues())
    res = [r for r in chain if r.id[0] == " " or r.get_resname() in ("MSE", "LLP")]
    s = "".join(one(r) for r in res)
    al = Align.PairwiseAligner(mode="global", open_gap_score=-10, extend_gap_score=-0.5,
                               end_gap_score=0, substitution_matrix=Align.substitution_matrices.load("BLOSUM62"))
    a = al.align(s, ref)[0]
    mp = {}
    for (qs, qe), (rs, re) in zip(*a.aligned):
        for k in range(qe - qs):
            mp[res[qs + k].id[1]] = (rs + k + 1, ref[rs + k])
    return mp


def contacts(pid, ch, acc, ccd, cut=4.5, inst=None):
    m = load(pid); c = m[ch]; mp = unpmap(c, acc)
    ligs = [r for r in m.get_residues() if r.get_resname() == ccd]
    if inst is not None:
        ligs = [ligs[inst]]
    ns = NeighborSearch([a for a in c.get_atoms() if a.get_parent().id[0] == " "])
    out = {}
    for L in ligs:
        for la in L:
            for pa in ns.search(la.coord, cut):
                r = pa.get_parent(); u = mp.get(r.id[1], (None, "?"))
                d = float(np.linalg.norm(pa.coord - la.coord))
                k = (u[0], r.get_resname(), r.id[1])
                if k not in out or d < out[k][0]:
                    out[k] = (round(d, 2), pa.get_id(), la.get_id(), L.get_parent().id + str(L.id[1]))
    return m, mp, ligs, out


def shell(m, ch, acc, mp, ccd, cut=2.8):
    c = m[ch]
    ns = NeighborSearch([a for a in c.get_atoms() if a.element in ("N", "O", "S")])
    for L in [r for r in m.get_residues() if r.get_resname() == ccd]:
        for la in L:
            hits = [(mp.get(a.get_parent().id[1], (None,))[0], a.get_parent().get_resname(), a.get_id(),
                     round(float(np.linalg.norm(a.coord - la.coord)), 2)) for a in ns.search(la.coord, cut)
                    if a.get_parent().id[0] == " "]
            if hits:
                print(f"  {ccd} {L.get_parent().id}{L.id[1]}:{la.get_id()}", sorted(hits))
    return


site = {}
for case in os.listdir(f"{ROOT}/results/a4"):
    f = f"{ROOT}/results/a4/{case}/ligand_evidence.json"
    if os.path.exists(f):
        d = json.load(open(f))
        for s in ("side_a", "side_b"):
            site[d[s]["acc"]] = set(d[s]["site_residues"])


def report(tag, pid, ch, acc, ccd, **kw):
    m, mp, ligs, out = contacts(pid, ch, acc, ccd, **kw)
    S = site[acc]
    ks = sorted(out, key=lambda k: (k[0] or 0))
    ins = [k for k in ks if k[0] in S]
    print(f"== {tag} {pid}:{ch} {ccd} n_lig_instances={len(ligs)} contacts={len(ks)} in_site={len(ins)}")
    print("  ", " ".join(f"{k[1][:3]}{k[0]}(pdb{k[2]}){'*' if k[0] in S else ''}:{out[k][0]}" for k in ks))
    return m, mp, out


def usalign():
    """Full-chain US-align TM-scores (normalised by A / by B) of each case pair from the AFDB v6 models."""
    import subprocess
    for c in sorted(os.listdir(f"{ROOT}/results/a4")):
        f = f"{ROOT}/results/a4/{c}/ligand_evidence.json"
        if not os.path.exists(f):
            continue
        d = json.load(open(f)); a, b = d["side_a"]["acc"], d["side_b"]["acc"]
        o = subprocess.run([f"{ROOT}/conda_envs/usalign/bin/USalign", f"{MOD}/AF-{a}-F1-model_v6.cif",
                            f"{MOD}/AF-{b}-F1-model_v6.cif", "-outfmt", "2"], capture_output=True, text=True).stdout
        x = o.strip().split("\n")[-1].split("\t")
        print(f"== US-align {c} {a} {b} TM/A={x[2]} TM/B={x[3]}")


def plp_face():
    """Which face of the PLP ring the Schiff-base Lys approaches (after Kabsch fit on shared PLP atoms)."""
    ma=load('5mpr')
    mb=load('3dwg')
    pa=[r for r in ma['A'].get_parent().get_residues() if r.get_resname()=='PLP' and r.get_parent().id=='A'][0]
    pb=[r for r in mb.get_residues() if r.get_resname()=='PLP' and r.get_parent().id=='A'][0]
    names=[a.get_id() for a in pa if a.get_id() in pb]
    print('shared atoms',len(names))
    s=SVDSuperimposer(); s.set(np.array([pa[n].coord for n in names]),np.array([pb[n].coord for n in names])); s.run()
    rot,tran=s.get_rotran(); print('rmsd',round(s.get_rms(),2))
    ring=['N1','C2','C3','C4','C5','C6']
    c=np.mean([pa[n].coord for n in ring],0); nrm=np.cross(pa['C2'].coord-pa['N1'].coord,pa['C6'].coord-pa['N1'].coord); nrm/=np.linalg.norm(nrm)
    side=lambda p: round(float(np.dot(p-c,nrm)),2)
    ka=ma['A'][202]; kb=mb['A'][51]
    print('BCAT2 K229', ka.get_resname(), {a:side(ka[a].coord) for a in ('NZ','CE','CD','CB','CA')})
    x=lambda a: np.dot(a.coord,rot)+tran
    print('cysM K51', kb.get_resname(), {a:side(x(kb[a])) for a in ('NZ','CE','CD','CB','CA')})
    print('NZ-NZ',round(float(np.linalg.norm(ka['NZ'].coord-x(kb['NZ']))),2),'CA-CA',round(float(np.linalg.norm(ka['CA'].coord-x(kb['CA']))),2))


if __name__ == "__main__":
    usalign()
    plp_face()
    # PLP
    report("BCAT2", "5mpr", "A", "O15382", "PLP")
    report("cysM", "3dwg", "A", "P9WP53", "PLP")
    # Zn
    m, mp, _ = report("end", "5zhz", "A", "P9WQ13", "ZN"); shell(m, "A", "P9WQ13", mp, "ZN")
    zn = [r["ZN"].coord for r in m.get_residues() if r.get_resname() == "ZN"]
    print("  end Zn-Zn", [round(float(np.linalg.norm(zn[i] - zn[j])), 2) for i in range(len(zn)) for j in range(i + 1, len(zn))])
    for ch in ("A", "B"):
        m, mp, _ = report("HAGH", "1qh5", ch, "Q16775", "ZN"); shell(m, ch, "Q16775", mp, "ZN")
    # FAD
    report("CKX7", "2q4w", "A", "Q9FUJ1", "FAD")
    report("dauA", "3nyc", "A", "Q9HXE3", "FAD")
    # heme
    ma, mpa, _ = report("ccpA", "2vhd", "A", "P14532", "HEC"); shell(ma, "A", "P14532", mpa, "HEC", 2.6)
    mb, mpb, _ = report("HBB", "1ird", "B", "P68871", "HEM"); shell(mb, "B", "P68871", mpb, "HEM", 2.6)
    # heme superposition: C-terminal HEC of ccpA (the one contacting UniProt 224) onto HBB heme of chain B
    core = ["FE", "NA", "NB", "NC", "ND", "C1A", "C2A", "C3A", "C4A", "C1B", "C2B", "C3B", "C4B",
            "C1C", "C2C", "C3C", "C4C", "C1D", "C2D", "C3D", "C4D", "CHA", "CHB", "CHC", "CHD"]
    inv = {v[0]: k for k, v in mpa.items()}
    his224 = ma["A"][inv[224]]
    hecs = [r for r in ma.get_residues() if r.get_resname() == "HEC"]
    hec = min(hecs, key=lambda r: np.linalg.norm(r["FE"].coord - his224["NE2"].coord))
    hem = [r for r in mb["B"].get_parent().get_residues() if r.get_resname() == "HEM" and r.get_parent().id == "B"][0]
    sup = SVDSuperimposer(); sup.set(np.array([hem[a].coord for a in core]), np.array([hec[a].coord for a in core]))
    sup.run(); rot, tran = sup.get_rotran(); print("  heme core RMSD", round(sup.get_rms(), 3))
    invb = {v[0]: k for k, v in mpb.items()}
    x = lambda a: np.dot(a.coord, rot) + tran
    met = ma["A"][inv[298]]; print("  ccpA 298 resname", met.get_resname(), "224", his224.get_resname())
    h93 = mb["B"][invb[93]]; h64 = mb["B"][invb[64]]; print("  HBB 93", h93.get_resname(), "64", h64.get_resname())
    print("  d(ccpA M298 SD', HBB H93 NE2) =", round(float(np.linalg.norm(x(met["SD"]) - h93["NE2"].coord)), 2))
    print("  d(ccpA H224 NE2', HBB H93 NE2) =", round(float(np.linalg.norm(x(his224["NE2"]) - h93["NE2"].coord)), 2))
    print("  d(ccpA H224 NE2', HBB H64 NE2) =", round(float(np.linalg.norm(x(his224["NE2"]) - h64["NE2"].coord)), 2))
    print("  d(HBB Fe, H93 NE2)", round(float(np.linalg.norm(hem["FE"].coord - h93["NE2"].coord)), 2),
          "d(Fe,H64 NE2)", round(float(np.linalg.norm(hem["FE"].coord - h64["NE2"].coord)), 2))
    # face check via normal: signed side of Met SD and His93 NE2 relative to heme plane (NA,NB,NC)
    n = np.cross(hem["NB"].coord - hem["NA"].coord, hem["NC"].coord - hem["NA"].coord)
    side = lambda p: float(np.dot(p - hem["FE"].coord, n) / np.linalg.norm(n))
    print("  signed offsets: HBB H93", round(side(h93["NE2"].coord), 2), "H64", round(side(h64["NE2"].coord), 2),
          "| ccpA M298'", round(side(x(met["SD"])), 2), "H224'", round(side(x(his224["NE2"])), 2))
    # lipid
    report("PLEKHA8 own 5kdi", "5kdi", "A", "Q96JA3", "6S8")
    report("SPHK1", "3vzb", "A", "Q9NYA1", "SQS")
