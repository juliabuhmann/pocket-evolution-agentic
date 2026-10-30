"""Verifier: hand-check 20 random catalogue pairs (seed 0) against raw BioLiP / UniProt rows."""
import os, gzip, re
import numpy as np, pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))  # project root
OUT = f"{ROOT}/data/large/a3_verification"  # large intermediates (gitignored)
os.makedirs(OUT, exist_ok=True)
os.chdir(ROOT)
H = pd.read_csv(f"{OUT}/hand10sm.tsv", sep="\t")
accs = set(H.acc_a) | set(H.acc_b)
lc = pd.read_csv("data/ligand_classes.tsv", sep="\t", keep_default_na=False)
ccd = dict(zip(lc[lc.key_type == "ccd"].key, lc[lc.key_type == "ccd"].ligand_class))
ov = pd.read_csv("data/ligand_class_ccd_overrides.tsv", sep="\t", comment="#")
ccd.update(dict(zip(ov.ccd, ov.ligand_class)))
chebi = dict(zip(lc[lc.key_type == "chebi"].key, lc[lc.key_type == "chebi"].ligand_class))
rows = []
with gzip.open("data/raw/biolip/BioLiP.txt.gz", "rt") as f:
    for line in f:
        c = line.rstrip("\n").split("\t")
        if len(c) > 17 and c[17] in accs:
            rows.append((c[17], c[0], c[4], c[7]))
B = pd.DataFrame(rows, columns=["acc", "pdb", "lig", "res"])
sites = pd.read_parquet("data/derived/sites.parquet", columns=["site_id", "residues"]).set_index("site_id")
ann = pd.read_parquet("data/derived/uniprot_annot_atlas.parquet", columns=["Entry", "Binding site", "Protein names", "Organism (ID)"]).set_index("Entry")


def side(site, acc, cls):
    res = set(int(x) for x in sites.residues[site])
    b = B[(B.acc == acc) & (B.lig.map(lambda x: ccd.get(x)) == cls)]
    best, npdb = 0.0, b.pdb.nunique()
    for r in b.itertuples():
        bres = {int(re.sub(r"\D", "", t) or -1) for t in r.res.split()}
        best = max(best, len(res & bres) / max(1, len(res)))
    up = 0
    bs = ann["Binding site"].get(acc)
    if isinstance(bs, str):
        for e in bs.split("; BINDING ")[0:]:
            m = re.match(r"(?:BINDING )?(\d+)(?:\.\.(\d+))?", e); cid = re.search(r"CHEBI:(\d+)", e)
            if m and cid and chebi.get(cid.group(1)) == cls and re.search(r"ECO:0000269|ECO:0007744", e):
                lo, hi = int(m.group(1)), int(m.group(2) or m.group(1))
                if res & set(range(lo, hi + 1)):
                    up += 1
    return npdb, round(best, 2), up


out = []
for r in H.itertuples():
    na, fa, ua = side(r.site_a, r.acc_a, r.ligand_class)
    nb, fb, ub = side(r.site_b, r.acc_b, r.ligand_class)
    out.append(dict(cls=r.ligand_class, a=r.acc_a, b=r.acc_b, cos=round(r.cos, 3),
                    name_a=str(ann["Protein names"].get(r.acc_a))[:28], name_b=str(ann["Protein names"].get(r.acc_b))[:28],
                    pdb_a=na, ov_a=fa, up_a=ua, pdb_b=nb, ov_b=fb, up_b=ub, E=r.foldseek_evalue, tm=r.tm_max))
o = pd.DataFrame(out)
pd.set_option("display.width", 250)
print(o.to_string())
supp = lambda n, f, u: (n > 0 and f > 0) or u > 0  # noqa
print("sides supported by raw row overlapping site:", sum(supp(x.pdb_a, x.ov_a, x.up_a) for x in o.itertuples()) +
      sum(supp(x.pdb_b, x.ov_b, x.up_b) for x in o.itertuples()), "/ 20")
o.to_csv(f"{OUT}/hand10sm_checked.tsv", sep="\t", index=False)
