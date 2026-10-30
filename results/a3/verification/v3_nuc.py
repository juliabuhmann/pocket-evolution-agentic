"""Verifier: who drives the nucleic_acid signal; stratum-definition sensitivity; cluster bootstrap (light)."""
import os, sys, json
import numpy as np, pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))  # project root
OUT = f"{ROOT}/data/large/a3_verification"  # large intermediates (gitignored)
os.makedirs(OUT, exist_ok=True)
os.chdir(ROOT)
sys.path.insert(0, f"{ROOT}/scripts/orthology"); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from classify import C  # noqa
from orthology import OrthologyIndex  # noqa
TAU = json.load(open("results/a2/tau.json"))["tau_cosine"]["primary"]
RIBO_PATTERN = r"ribosom"  # protein-name pattern used to flag ribosomal proteins

P = np.load(f"{OUT}/pairs.npz"); S = pd.read_pickle(f"{OUT}/sites.pkl")
u = P["cls"] == C["unrelated"]
iu, ju, cos = P["iu"][u], P["ju"][u], P["cos"][u]
ann = pd.read_parquet("data/derived/uniprot_annot_atlas.parquet", columns=["Entry", "Protein names", "Organism (ID)"])
ann = ann.set_index("Entry")
S["pname"] = ann["Protein names"].reindex(S.accession).fillna("").to_numpy()
S["ribo"] = S.pname.str.contains(RIBO_PATTERN, case=False).to_numpy()
O = OrthologyIndex.load()
S["fam"] = O.family[np.maximum(O.index_of(S.accession), 0)]
nuc = np.array(["nucleic_acid" in v for v in S.classes])
hi = cos >= TAU
hn = hi & nuc[iu] & nuc[ju]
a, b = iu[hn], ju[hn]
prots = pd.Series(np.r_[S.accession.to_numpy()[a], S.accession.to_numpy()[b]])
fams = pd.Series(np.r_[S.fam.to_numpy()[a], S.fam.to_numpy()[b]])
rib = S.ribo.to_numpy()
print("nuc-shared high pairs", hn.sum(), "distinct proteins", prots.nunique(), "distinct Ancestra families",
      fams.nunique(), "distinct family pairs", len({tuple(sorted(x)) for x in zip(S.fam.to_numpy()[a], S.fam.to_numpy()[b])}))
print("both ribosomal", int((rib[a] & rib[b]).sum()), "one ribosomal", int((rib[a] ^ rib[b]).sum()))
pc = prots.value_counts(normalize=True); fc = fams.value_counts(normalize=True)
print("eff. number (inverse Simpson) proteins", 1 / (pc ** 2).sum(), "families", 1 / (fc ** 2).sum())
fp = pd.Series([tuple(sorted(x)) for x in zip(S.fam.to_numpy()[a], S.fam.to_numpy()[b])]).value_counts(normalize=True)
print("eff. number family pairs", 1 / (fp ** 2).sum())
print("top proteins", pd.Series(S.pname.to_numpy()[np.r_[a, b]]).str[:40].value_counts().head(8).to_dict())
tax = ann["Organism (ID)"].reindex(prots).to_numpy()
print("taxa of nuc proteins", pd.Series(tax).value_counts().head(6).to_dict())
# source of nucleic_acid exp labels
lig = pd.read_parquet("data/derived/site_ligands.parquet")
nl = lig[(lig.tier == "experimental") & (lig.ligand_class == "nucleic_acid")]
inv = set(prots)
print("nuc exp label sources (sites in high pairs):", nl[nl.accession.isin(inv)].groupby(["source", "ligand_key"]).size().sort_values().tail(6).to_dict())

# OR excluding ribosomal proteins entirely
from vlib import mh, pair_cell, strata, share  # noqa
classes = sorted({c for v in S.classes for c in v}); cidx = {c: k for k, c in enumerate(classes)}
Bm = np.zeros((len(S), len(classes)), bool)
for r, v in enumerate(S.classes):
    Bm[r, [cidx[c] for c in v]] = True
vq, bt = strata(S); cell = pair_cell(vq, bt, iu, ju); same = share(Bm, iu, ju)
nr = ~rib[iu] & ~rib[ju]
print("excl. ribosomal proteins:", mh(hi[nr], same[nr], cell[nr]))
nonuc = [c != "nucleic_acid" for c in classes]
print("outcome excl. nucleic_acid only:", mh(hi, share(Bm[:, nonuc], iu, ju), cell))
print("nucleic_acid outcome, excl ribosomal:", mh(hi[nr], (Bm[iu, cidx['nucleic_acid']] & Bm[ju, cidx['nucleic_acid']])[nr], cell[nr]))
# stratum definitions: quintiles over all atlas sites (value cut points) instead of exp sites
allS = pd.read_parquet("data/derived/sites.parquet", columns=["site_volume_A3", "rep_burrow_score"])
qv = np.quantile(allS.site_volume_A3, [.2, .4, .6, .8]); qb = np.quantile(allS.rep_burrow_score, [1/3, 2/3])
vq2 = np.searchsorted(qv, S.site_volume_A3.to_numpy(), side="right"); bt2 = np.searchsorted(qb, S.rep_burrow_score.to_numpy(), side="right")
print("strata from all-atlas quantiles:", mh(hi, same, pair_cell(vq2, bt2, iu, ju)))
qv = np.quantile(S.site_volume_A3, [.2, .4, .6, .8]); qb = np.quantile(S.rep_burrow_score, [1/3, 2/3])
vq3 = np.searchsorted(qv, S.site_volume_A3.to_numpy(), side="right"); bt3 = np.searchsorted(qb, S.rep_burrow_score.to_numpy(), side="right")
print("strata from exp-site value quantiles:", mh(hi, same, pair_cell(vq3, bt3, iu, ju)))
# light cluster bootstrap (cluster = pocket CATH SF else Ancestra root family), 200 reps, seed 0
dom = pd.read_parquet("data/derived/site_domains.parquet", columns=["site_id", "pocket_cath"]).set_index("site_id")
pcs = dom.pocket_cath.reindex(S.site_id).astype(str)
clu = np.where(pcs.str.match(r"^\d+\.\d+\.\d+\.\d+$"), "C" + pcs, "F" + S.fam.astype(str))
cid, _ = pd.factorize(clu); K = cid.max() + 1
print("clusters", K)
rng = np.random.default_rng(0); ors = []
ca, cb = cid[iu], cid[ju]
for r in range(200):
    w = np.bincount(rng.integers(0, K, K), minlength=K).astype(float)
    ww = w[ca] * w[cb]
    ors.append(mh(hi, same, cell, ww)["MH"])
print("bootstrap 95% CI (200 reps)", np.nanpercentile(ors, [2.5, 97.5]))
