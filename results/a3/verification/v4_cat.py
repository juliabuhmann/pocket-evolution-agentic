"""Verifier: catalogue integrity + UniProt evidence codes of the experimental tier."""
import os, sys, re
import numpy as np, pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))  # project root
OUT = f"{ROOT}/data/large/a3_verification"  # large intermediates (gitignored)
os.makedirs(OUT, exist_ok=True)
os.chdir(ROOT)
sys.path.insert(0, f"{ROOT}/scripts/orthology")
from classify import CLASS_NAMES  # noqa
EXP_ECO = {"ECO:0000269", "ECO:0007744", "ECO:0000314", "ECO:0007829"}  # experimental / PDB-derived evidence codes

cat = pd.read_csv("results/a3/catalogue_pairs_experimental.tsv", sep="\t")
print("catalogue rows", len(cat), "unique (site_a,site_b,class)", len(cat.drop_duplicates(["site_a", "site_b", "ligand_class"])))
k = pd.Series([tuple(sorted(x)) for x in zip(cat.site_a, cat.site_b)])
print("unordered site pairs", k.nunique(), "rows whose reverse also exists",
      int(pd.Series(list(zip(cat.site_a, cat.site_b))).isin(set(zip(cat.site_b, cat.site_a))).sum()))
print("same accession rows", int((cat.acc_a == cat.acc_b).sum()))
print("ligand classes", cat.ligand_class.value_counts().to_dict())
print("'other' in catalogue", int((cat.ligand_class == "other").sum()), "generic classes",
      int(cat.ligand_class.isin(["generic_ion", "metal:K", "metal:Na", "metal:unknown"]).sum()))
# my classification + my label sets
P = np.load(f"{OUT}/pairs.npz"); S = pd.read_pickle(f"{OUT}/sites.pkl")
pos = pd.Series(np.arange(len(S)), index=S.site_id)
a = pos.reindex(cat.site_a).to_numpy(); b = pos.reindex(cat.site_b).to_numpy()
print("catalogue sites not in my exp set", int(np.isnan(a.astype(float)).sum() + np.isnan(b.astype(float)).sum()))
lo, hi = np.minimum(a, b), np.maximum(a, b)
n = len(S)
key_all = P["iu"].astype(np.int64) * n + P["ju"]
srt = np.argsort(key_all)
loc = srt[np.searchsorted(key_all[srt], lo.astype(np.int64) * n + hi)]
print("my class of catalogue pairs", pd.Series(P["cls"][loc]).map(lambda c: CLASS_NAMES[c]).value_counts().to_dict())
print("cos mismatch max", float(np.abs(P["cos"][loc] - cat.cos).max()), "min cos", cat.cos.min())
ok = [c in S.classes.iat[x] and c in S.classes.iat[y] for c, x, y in zip(cat.ligand_class, a, b)]
print("class present on both sides per my sets", sum(ok), "/", len(ok))
# same Ancestra family / any shared Pfam/PANTHER among catalogue protein pairs (independent of classifier)
from orthology import OrthologyIndex  # noqa
O = OrthologyIndex.load()
fa = O.family[O.index_of(cat.acc_a)]; fb = O.family[O.index_of(cat.acc_b)]
print("same Ancestra root family", int((fa == fb).sum()))
H = pd.read_parquet("data/derived/homology_labels.parquet").set_index("accession")
def shared(col):
    A = H[col].reindex(cat.acc_a).to_numpy(); B = H[col].reindex(cat.acc_b).to_numpy()
    return np.array([len(set(x if x is not None else []) & set(y if y is not None else [])) > 0 for x, y in zip(A, B)])
for col in ["panther", "pfam", "pfam_clan_or_fam", "supfam", "gene3d", "ecod_h_good", "eggnog_cog"]:
    print("shared", col, int(shared(col).sum()))
print("Foldseek E<1e-3", int((cat.foldseek_evalue < 1e-3).sum()), "tm_max>=0.5", int((cat.tm_max >= 0.5).sum()),
      "foldseek_checked false", int((~cat.foldseek_checked.astype(bool)).sum()))

# UniProt evidence of experimental-tier uniprot labels
lig = pd.read_parquet("data/derived/site_ligands.parquet")
ue = lig[(lig.source == "uniprot") & (lig.tier == "experimental") & (lig.generic == 0)]
ann = pd.read_parquet("data/derived/uniprot_annot_atlas.parquet", columns=["Entry", "Binding site"]).set_index("Entry")
cnt = {"exp_eco": 0, "only_inferred_eco": 0, "not_found": 0}
bad = []
for r in ue.itertuples():
    bs = ann["Binding site"].get(r.accession)
    if not isinstance(bs, str):
        cnt["not_found"] += 1; continue
    ents = [e for e in bs.split("; BINDING ") if f"CHEBI:{r.ligand_key}\"" in e]
    ecos = set(re.findall(r"ECO:\d{7}", " ".join(ents)))
    if not ents:
        cnt["not_found"] += 1
    elif ecos & EXP_ECO:
        cnt["exp_eco"] += 1
    else:
        cnt["only_inferred_eco"] += 1; bad.append((r.site_id, r.ligand_name, sorted(ecos)))
print("uniprot experimental-tier rows evidence:", cnt, bad[:5])
# catalogue sides whose class support is UniProt-only with non-experimental evidence
badsites = {s for s, _, _ in bad}
print("catalogue rows touching such sites", int(cat.site_a.isin(badsites).sum() + cat.site_b.isin(badsites).sum()))
cat.sample(20, random_state=0).to_csv(f"{OUT}/hand20.tsv", sep="\t", index=False)
