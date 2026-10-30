#!/usr/bin/env python
"""List protein residues within --cutoff Å of a ligand in an AF3 output mmCIF.

Status: first attempt; used for the CDK2+ATP smoke test in docs/AF3.md and the A4 deep dives
(scripts/af3/a4_evaluate.py imports `ligand_contacts`). Uses the alphafold3 package's own mmCIF reader so it runs
in conda_envs/af3 without extra dependencies. Distances are between heavy atoms (H atoms, if present, are dropped).

  conda_envs/af3/bin/python scripts/af3/ligand_contacts.py <model.cif> --ligand ATP [--cutoff 4.0]
"""
import argparse

import numpy as np
from alphafold3 import structure


def ligand_contacts(cif_path, ligand, cutoff):
    """Return (hits, lig_plddt) for all residues named `ligand` (all copies/chains together).

    hits: sorted list of (chain, res_id, res_name) of protein residues with any heavy atom < cutoff Å from any
    ligand heavy atom; lig_plddt: mean B-factor (= AF3 atom pLDDT) over the ligand heavy atoms.
    """
    with open(cif_path) as fh:
        s = structure.from_mmcif(fh.read())
    heavy = s.atom_element != "H"
    coords, res_name, res_id, chain = s.coords, s.res_name, s.res_id, s.chain_id
    lig = (res_name == ligand.upper()) & heavy
    if not lig.any():
        raise SystemExit(f"ligand {ligand} not found in {cif_path}")
    prot = np.isin(s.chain_type, ["polypeptide(L)"]) & heavy
    d = np.linalg.norm(coords[prot][:, None, :] - coords[lig][None, :, :], axis=-1)
    close = d.min(axis=1) < cutoff
    hits = sorted({(chain[prot][i], int(res_id[prot][i]), res_name[prot][i]) for i in np.where(close)[0]},
                  key=lambda t: (t[0], t[1]))
    return hits, float(np.mean(s.atom_b_factor[lig]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cif")
    ap.add_argument("--ligand", required=True, help="CCD code of the ligand residue")
    ap.add_argument("--cutoff", type=float, default=4.0, help="heavy-atom distance cutoff in Å (default 4.0)")
    a = ap.parse_args()
    hits, plddt = ligand_contacts(a.cif, a.ligand, a.cutoff)
    print(f"{len(hits)} residues within {a.cutoff} Å of {a.ligand} (ligand pLDDT {plddt:.1f}): "
          + " ".join(f"{n}{r}" for _, r, n in hits))


if __name__ == "__main__":
    main()
