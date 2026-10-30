"""Independent re-implementation (verifier) of A3 E3 pair universe. Does not import scripts/a3.
Builds: exp-label site set, all cross-protein unordered pairs, cosine, relationship class (fallback + recheck)."""
import os, sys, json, time
import numpy as np, pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))  # project root
OUT = f"{ROOT}/data/large/a3_verification"  # large intermediates (gitignored)
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, f"{ROOT}/scripts/orthology")
os.chdir(ROOT)
from classify import Classifier, C, CLASS_NAMES  # noqa

TAU = json.load(open("results/a2/tau.json"))["tau_cosine"]
t0 = time.time()
log = lambda *a: print(f"{time.time()-t0:7.1f}s", *a, flush=True)  # noqa

# --- experimental non-generic label sets, derived from site_ligands (not from site_labels)
lig = pd.read_parquet("data/derived/site_ligands.parquet")
ex = lig[(lig.tier == "experimental") & (lig.generic == 0)]
gen_classes = set(pd.read_csv("data/ligand_classes.tsv", sep="\t").query("generic==1").ligand_class)
log("generic classes in tsv", gen_classes)
ex = ex[~ex.ligand_class.isin(gen_classes)]
sets = ex.groupby("site_id").ligand_class.apply(lambda s: tuple(sorted(set(s))))
lab = pd.read_parquet("data/derived/site_labels.parquet", columns=["site_id", "lig_classes_exp"])
lab = lab[lab.lig_classes_exp.map(len) > 0].set_index("site_id").lig_classes_exp.map(lambda v: tuple(sorted(v)))
log("exp sites mine", len(sets), "site_labels", len(lab), "identical sets",
    int((sets.reindex(lab.index) == lab).sum()))

sites = pd.read_parquet("data/derived/sites.parquet",
                        columns=["site_id", "accession", "rep_row", "rep_burrow_score", "site_volume_A3"])
sid = sets.index.to_numpy()
S = sites.set_index("site_id").loc[sid].reset_index()
fp = np.load("data/large/fp16.npy", mmap_mode="r")
X = np.asarray(fp[np.sort(S.rep_row.to_numpy())], np.float32)
X = X[np.argsort(np.argsort(S.rep_row.to_numpy()))]
X /= np.linalg.norm(X, axis=1, keepdims=True)
n = len(S)
iu, ju = np.triu_indices(n, 1)
acc = S.accession.to_numpy()
keep = acc[iu] != acc[ju]
iu, ju = iu[keep].astype(np.int32), ju[keep].astype(np.int32)
log("pairs", len(iu), "same-protein removed", int((~keep).sum()))
cos = np.empty(len(iu), np.float32)
for k in range(0, len(iu), 5_000_000):
    a, b = iu[k:k+5_000_000], ju[k:k+5_000_000]
    cos[k:k+5_000_000] = np.einsum("ij,ij->i", X[a], X[b])

# --- classifier (fallback): set_sites on the exp site rows (with pocket domains)
clf = Classifier.load()
dom = pd.read_parquet("data/derived/site_domains.parquet").drop(columns=["accession"])
clf.set_sites(S[["site_id", "accession"]].merge(dom, on="site_id", how="left"))
cls0 = clf.classify_sites(iu, ju, foldseek_checked=np.ones(len(iu), bool))
log("annotation classes", {CLASS_NAMES[c]: int((cls0 == c).sum()) for c in range(8)})

# --- A.6 recheck: pairwise Foldseek results (data product) for annotation-unrelated pairs with cos >= tau_99
rc = pd.read_parquet("data/large/a3/foldseek_recheck.parquet")
rc["k"] = [tuple(sorted(x)) for x in zip(rc.acc_a, rc.acc_b)]
rcg = rc.groupby("k").agg(ev=("evalue", "min"), tm=("tm_max", "max"))
need = (cls0 == C["unrelated"]) & (cos >= TAU["sens_99"])
keys = pd.Series([tuple(sorted(x)) for x in zip(acc[iu[need]], acc[ju[need]])])
ev = np.full(len(iu), np.nan); tm = np.full(len(iu), np.nan)
m = rcg.reindex(keys)
ev[need] = m.ev.to_numpy(); tm[need] = m.tm.to_numpy()
hi = need & (cos >= TAU["primary"])
log("annot-unrelated pairs cos>=tau", int(hi.sum()), "missing recheck row", int(np.isnan(ev[hi]).sum()),
    "protein pairs", len(set(keys[(cos[need] >= TAU["primary"])])))
cls = clf.classify_sites(iu, ju, foldseek_evalue=ev, tm_pocket=tm, foldseek_checked=np.ones(len(iu), bool))
log("rechecked classes", {CLASS_NAMES[c]: int((cls == c).sum()) for c in range(8)})
log("reclassified among high", pd.Series(cls[hi]).map(lambda c: CLASS_NAMES[c]).value_counts().to_dict())
np.savez(f"{OUT}/pairs.npz", iu=iu, ju=ju, cos=cos, cls=cls, cls0=cls0)
S.assign(classes=[sets[s] for s in S.site_id]).to_pickle(f"{OUT}/sites.pkl")
log("done")
