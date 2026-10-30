"""Independent label check of spot_pairs.tsv (written by verify_a2.py) from the raw annotation tables only
(hog_table, ortholog_pairs, homology_labels, site_domains, atlas_db_accessions) — no classify.py.
Rule re-derived from the classify.py docstring / PREREG A.6, A.14, A.16; first match wins."""
import os
import re

import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
D = lambda f: os.path.join(ROOT, "data/derived", f)  # noqa: E731
sp = pd.read_csv(os.path.join(os.path.dirname(__file__), "spot_pairs.tsv"), sep="\t")
sites = pd.read_parquet(D("sites.parquet"), columns=["site_id", "accession"])
sd = pd.read_parquet(D("site_domains.parquet"), columns=["site_id", "pocket_cath"])
sites = sites.merge(sd, on="site_id", how="left")
ht = pd.read_parquet(D("hog_table.parquet"), columns=["accession", "species", "root_family"]).set_index("accession")
hl = pd.read_parquet(D("homology_labels.parquet")).set_index("accession")
op = pd.read_parquet(D("ortholog_pairs.parquet"), columns=["acc_a", "acc_b"])
orth = set(zip(op.acc_a.astype(str), op.acc_b.astype(str)))
fsdb = set(l.strip() for l in open(os.path.join(ROOT, "data/foldseek/atlas_db_accessions.txt")) if l.strip())
LAYERS = ["panther", "eggnog_cog", "pfam_clan_or_fam", "supfam", "gene3d", "ecod_h_good", "afdb_cluster"]
SF = re.compile(r"^\d+\.\d+\.\d+\.\d+$"); TOP = re.compile(r"^\d+\.\d+\.\d+")
acc_cath = sites.dropna(subset=["pocket_cath"])
acc_cath = set(acc_cath.accession[acc_cath.pocket_cath.astype(str).str.match(TOP)])


def L(acc, c):
    v = hl.loc[acc, c] if acc in hl.index else None
    return set() if v is None or (not hasattr(v, "__len__")) else set(map(str, v))


def label(sa, sb):
    A, B = sites.iloc[sa], sites.iloc[sb]
    a, b = A.accession, B.accession
    if a == b:
        return "same_protein", ""
    if a not in ht.index or b not in ht.index:
        return "undetermined", "not in Ancestra"
    if (a, b) in orth or (b, a) in orth:
        return "ortholog", ""
    if ht.loc[a, "root_family"] == ht.loc[b, "root_family"]:
        return ("paralog_same_species" if ht.loc[a, "species"] == ht.loc[b, "species"] else "paralog_between_species"), ""
    shared = [c for c in LAYERS if L(a, c) & L(b, c)]
    ca, cb = str(A.pocket_cath), str(B.pocket_cath)
    if shared or (SF.match(ca) and ca == cb):
        return "remote_homolog", ",".join(shared) or "site CATH SF " + ca
    if TOP.match(ca) and TOP.match(cb) and ".".join(ca.split(".")[:3]) == ".".join(cb.split(".")[:3]):
        return "same_fold_unclear", "topology " + ca
    ok = lambda x: (bool(hl.loc[x, "has_uniprot_annot"]) if x in hl.index else False) and \
        (bool(L(x, "pfam_clan_or_fam")) or bool(L(x, "gene3d")) or x in acc_cath) and x in fsdb  # noqa: E731
    return ("unrelated", "") if ok(a) and ok(b) else ("undetermined", "eligibility")


out = [label(r.site_a, r.site_b) for r in sp.itertuples()]
sp["mine"] = [o[0] for o in out]; sp["why"] = [o[1] for o in out]
sp["agree"] = sp.mine == sp.clf_class
print(sp.groupby("clf_class").agree.agg(["sum", "count"]))
print("total agree", int(sp.agree.sum()), "/", len(sp))
print(sp[~sp.agree].to_string())
