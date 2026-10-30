"""A4 (a): evidence of (un)relatedness for each deep-dive case.

For the representative site pair of each case (results/a3/deep_dive_shortlist.tsv): full-chain and pocket-domain US-align
TM-scores (AFDB v6 models; pocket domain = TED domain of the site, data/derived/site_domains.parquet +
data/raw/ted/ted_atlas_subset.tsv.gz), Foldseek E-value (exhaustive, both directions), annotation labels (CATH/Gene3D,
ECOD, Pfam/clan, PANTHER, SUPFAM, AFDB cluster: data/derived/homology_labels.parquet; pocket CATH: site_domains),
Ancestra root family / root HOG (data/derived/hog_table.parquet).
Output: results/a4/<case>/unrelatedness.json. Status: first attempt, not independently verified.
"""
import gzip
import json
import os
import re
import sys
import tempfile

import pandas as pd
from Bio.PDB import MMCIFParser, PDBIO, Select

from common_a4 import CASES, FOLDSEEK, N_CPU, P, STRUCT_BIN, afdb_model, case_dir, case_row, run

LABEL_COLS = ["panther", "pfam", "pfam_clan", "supfam", "gene3d", "ecod_h_good", "ecod_t_good", "afdb_cluster",
              "eggnog_cog"]


def ted_ranges(domain_id: str) -> list[tuple[int, int]]:
    with gzip.open(P("data", "raw", "ted", "ted_atlas_subset.tsv.gz"), "rt") as fh:
        for line in fh:
            if line.startswith(domain_id + "\t"):
                chop = line.split("\t")[3]
                return [tuple(map(int, seg.split("-"))) for seg in chop.split("_")]
    return []


class InRanges(Select):
    def __init__(self, ranges):
        self.r = ranges

    def accept_residue(self, res):
        n = res.id[1]
        return any(a <= n <= b for a, b in self.r)


def write_pdb(cif, out, ranges=None):
    s = MMCIFParser(QUIET=True).get_structure("m", cif)
    io = PDBIO()
    io.set_structure(s)
    io.save(out, InRanges(ranges) if ranges else Select())


def usalign(a, b):
    out = run([os.path.join(STRUCT_BIN, "USalign"), a, b, "-outfmt", "2"])
    f = [x for x in out.splitlines() if not x.startswith("#")][0].split("\t")
    # outfmt 2: PDBchain1 PDBchain2 TM1 TM2 RMSD ID1 ID2 IDali L1 L2 Lali
    return dict(tm_norm_a=float(f[2]), tm_norm_b=float(f[3]), rmsd=float(f[4]), seqid_ali=float(f[7]),
                len_a=int(f[8]), len_b=int(f[9]), len_ali=int(f[10]))


def foldseek_pair(a, b, tmp):
    out = os.path.join(tmp, "fs.m8")
    run([FOLDSEEK, "easy-search", a, b, out, os.path.join(tmp, "fstmp"), "--exhaustive-search", "1", "-e", "10",
         "--format-output", "query,target,evalue,bits,alntmscore,qtmscore,ttmscore,prob", "--threads", str(N_CPU)])
    rows = [l.split("\t") for l in open(out).read().splitlines()]
    return [dict(q=r[0], t=r[1], evalue=float(r[2]), bits=float(r[3]), alntm=float(r[4]), qtm=float(r[5]),
                 ttm=float(r[6]), prob=float(r[7])) for r in rows]


def labels(acc, site):
    hl = pd.read_parquet(P("data", "derived", "homology_labels.parquet")).set_index("accession")
    sd = pd.read_parquet(P("data", "derived", "site_domains.parquet")).set_index("site_id")
    hog = pd.read_parquet(P("data", "derived", "hog_table.parquet"),
                          columns=["accession", "root_family", "root_family_size", "root_hog"]).set_index("accession")
    d = {c: sorted(map(str, hl.loc[acc, c])) if acc in hl.index else None for c in LABEL_COLS}
    d.update({k: (None if pd.isna(v) else v) for k, v in sd.loc[site, ["pocket_domain", "pocket_domain_frac",
                                                                     "pocket_cath", "pocket_cath_level"]].items()})
    d["pocket_domain_frac"] = None if d["pocket_domain_frac"] is None else float(d["pocket_domain_frac"])
    if acc in hog.index:
        d.update(root_family=int(hog.loc[acc, "root_family"]), root_family_size=int(hog.loc[acc, "root_family_size"]),
                 root_hog=str(hog.loc[acc, "root_hog"]))
    return d


def main(cases):
    for case in cases:
        r = case_row(case)
        out = dict(case=case, event=r.event)
        with tempfile.TemporaryDirectory(dir=case_dir(case)) as tmp:
            pdbs, doms = {}, {}
            for side in "ab":
                acc, site = r[f"rep_acc_{side}"], r[f"rep_site_{side}"]
                cif = afdb_model(acc)
                pdbs[side] = os.path.join(tmp, f"{acc}.pdb"); write_pdb(cif, pdbs[side])
                lab = labels(acc, site)
                rng = ted_ranges(lab["pocket_domain"]) if lab.get("pocket_domain") else []
                lab["pocket_domain_ranges"] = rng
                if rng:
                    doms[side] = os.path.join(tmp, f"{acc}_dom.pdb"); write_pdb(cif, doms[side], rng)
                out[f"side_{side}"] = dict(acc=acc, site=site, gene=r[f"rep_gene_{side}"], **lab)
            out["usalign_full"] = usalign(pdbs["a"], pdbs["b"])
            if len(doms) == 2:
                out["usalign_pocket_domain"] = usalign(doms["a"], doms["b"])
            out["foldseek_full"] = foldseek_pair(pdbs["a"], pdbs["b"], tmp) + foldseek_pair(pdbs["b"], pdbs["a"], tmp)
            if len(doms) == 2:
                out["foldseek_pocket_domain"] = (foldseek_pair(doms["a"], doms["b"], tmp)
                                                 + foldseek_pair(doms["b"], doms["a"], tmp))
        sa, sb = out["side_a"], out["side_b"]
        out["shared_labels"] = {c: sorted(set(sa[c] or []) & set(sb[c] or [])) for c in LABEL_COLS}
        out["same_root_family"] = sa.get("root_family") == sb.get("root_family")
        json.dump(out, open(os.path.join(case_dir(case), "unrelatedness.json"), "w"), indent=1, default=str)
        fs = [h["evalue"] for h in out["foldseek_full"]]
        print(case, "TM", out["usalign_full"], "dom", out.get("usalign_pocket_domain"), "fsE", min(fs) if fs else None,
              "shared", {k: v for k, v in out["shared_labels"].items() if v}, "same_root", out["same_root_family"])


if __name__ == "__main__":
    main(sys.argv[1:] or list(CASES))
