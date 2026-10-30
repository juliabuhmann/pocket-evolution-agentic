"""A2X (EXPLORATORY, not pre-registered): stratified class composition of A2 NN-view neighbours.
Reuses data/large/a2/fallback/nn_pairs.npz (A2 top-1/top-10 pairs + classes + cosines; not modified).
Shares are raw (unweighted, per query site / per pair), no CIs. First attempt, not independently verified."""
import json, os, sys
import numpy as np, pandas as pd
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
P = lambda *a: os.path.join(ROOT, *a)
OUT = P("results", "a2x"); os.makedirs(OUT, exist_ok=True)
CLASS_NAMES = ["same_protein", "ortholog", "paralog_same_species", "paralog_between_species", "remote_homolog",
               "same_fold_unclear", "unrelated", "undetermined"]
CL = CLASS_NAMES[1:]
tau = json.load(open(P("results", "a2", "tau.json")))["tau_cosine"]["primary"]
BINS = [-1, 0.7, 0.75, tau, 0.85, 0.9, 1.01]
BIN_LAB = ["<0.7", "0.7-0.75", f"0.75-{tau:.3f}", f"{tau:.3f}-0.85", "0.85-0.9", ">=0.9"]
NPZ = P("data", "large", "a2", "fallback", "nn_pairs.npz")

# ---- taxonomy
nodes = pd.read_csv(P("data/raw/ncbi_taxdump/nodes.dmp"), sep=r"\t\|\t?", engine="python", header=None, usecols=[0, 1, 2],
                    names=["t", "p", "r"]).astype({"t": int, "p": int})
par = dict(zip(nodes.t, nodes.p)); rank = dict(zip(nodes.t, nodes.r.str.strip()))
names = {}
for l in open(P("data/raw/ncbi_taxdump/names.dmp")):
    f = [x.strip() for x in l.split("|")]
    if f[3] == "scientific name": names[int(f[0])] = f[1]
# merged.dmp maps retired taxids (e.g. Paracoccidioides 502779) to current ones; unresolved ids fell outside every lineage
# (found by the independent verifier, results/a2x/VERIFICATION.txt)
MERGED = {}
for l in open(P("data/raw/ncbi_taxdump/merged.dmp")):
    f = [x.strip() for x in l.split("|")]
    MERGED[int(f[0])] = int(f[1])
def lineage(t):
    t = MERGED.get(t, t)
    L = []
    while t in par and t != 1:
        L.append(t); t = par[t]
        if t in L: break
    return L
DOM = {"superkingdom", "domain"}
def dom_king(t):
    L = lineage(t); d = k = None
    for x in L:
        if rank[x] in DOM and d is None: d = x
        if rank[x] == "kingdom" and k is None: k = x
    return d, k
sites = pd.read_parquet(P("data/derived/sites.parquet"),
                        columns=["site_id", "taxid", "rep_burrow_score", "site_volume_A3", "plddt_mean"])
lab = pd.read_parquet(P("data/derived/site_labels.parquet"), columns=["site_id", "lig_classes_exp"])
assert (lab.site_id.values == sites.site_id.values).all()
sites["exp_lig"] = lab.lig_classes_exp.map(lambda x: len(x) > 0).values
tx = {t: dom_king(t) for t in sites.taxid.unique()}
sites["dom"] = sites.taxid.map(lambda t: tx[t][0]); sites["king"] = sites.taxid.map(lambda t: tx[t][1])
# kingdom missing (e.g. some protists/bacteria with no kingdom rank): fall back to the domain id so they group
sites["king"] = sites["king"].fillna(sites["dom"]).astype("Int64")
pd.DataFrame([(t, names.get(t), names.get(tx[t][0]), names.get(tx[t][1])) for t in tx],
             columns=["taxid", "name", "domain", "kingdom"]).sort_values("domain").to_csv(
    os.path.join(OUT, "species_taxonomy.tsv"), sep="\t", index=False)
tax = sites.taxid.values; dom = sites.dom.astype("Int64").fillna(-1).to_numpy(np.int64); king = sites.king.fillna(-1).to_numpy(np.int64)

d = np.load(NPZ); q1, b1, c1, cos1 = d["q1"], d["b1"], d["c1"], d["cos1"]
q10, b10, c10, cos10 = d["q10"], d["b10"], d["c10"], d["cos10"]
n = len(sites); assert len(q10) == 10 * n and (q10.reshape(n, 10)[:, 0] == np.arange(n)).all()
assert (b10.reshape(n, 10)[:, 0] == b1).all() and (b10 >= 0).all()

def comp(mask_or_groups, cls, label_name):
    """rows: group -> n + share of each class"""
    df = pd.DataFrame({"g": mask_or_groups, "c": cls})
    df = df[df.g.notna()]
    ct = pd.crosstab(df.g, df.c).reindex(columns=range(1, 8), fill_value=0)
    ct.columns = CL; tot = ct.sum(1)
    sh = ct.div(tot, axis=0); sh.insert(0, "n", tot)
    sh["homologous"] = sh[["ortholog", "paralog_same_species", "paralog_between_species", "remote_homolog",
                           "same_fold_unclear"]].sum(1)
    sh["strict_hom"] = sh[["ortholog", "paralog_same_species", "paralog_between_species", "remote_homolog"]].sum(1)
    sh.index.name = label_name
    return sh
res = {}
# ---- 1 cosine bins
b = pd.cut(cos1, BINS, labels=BIN_LAB, right=False)
res["1_cosine"] = comp(pd.Series(b).astype(object).values, c1, "cos_bin").reindex(BIN_LAB)
# ---- 2 taxonomic relation of partner (top-1)
def relation(a, bb):
    r = np.full(len(a), "cross-kingdom (same domain)", object)
    r[king[a] == king[bb]] = "same kingdom, other species"
    r[tax[a] == tax[bb]] = "same species"
    r[dom[a] != dom[bb]] = "cross-domain"
    return r
res["2_taxon_top1"] = comp(relation(q1, b1), c1, "relation")
# domain pair type for cross-domain
isb = lambda x: np.array([names.get(t) == "Bacteria" for t in x])
# other-species-only: first top-10 partner with a different taxid
Q = q10.reshape(n, 10); B = b10.reshape(n, 10); C = c10.reshape(n, 10); K = cos10.reshape(n, 10)
diff = tax[B] != tax[Q]
first = diff.argmax(1); has = diff.any(1)
ar = np.arange(n)
cos_os, c_os, b_os = K[ar, first], C[ar, first], B[ar, first]
res["2_other_species_first"] = comp(np.where(has, "first other-species partner in top-10", None), c_os, "set")
res["2_top1_vs_other_species_same_queries"] = comp(np.where(has, "top-1 (same queries)", None), c1, "set")
rel_os = relation(ar[has], b_os[has])
res["2_other_species_by_relation"] = comp(rel_os, c_os[has], "relation")
bos = pd.cut(cos_os[has], BINS, labels=BIN_LAB, right=False)
res["2_other_species_by_cos"] = comp(pd.Series(bos).astype(object).values, c_os[has], "cos_bin").reindex(BIN_LAB)
# top1 cos bin x taxon relation (homologous share only)
rel1 = relation(q1, b1)
x = pd.DataFrame({"bin": pd.Series(b).astype(object), "rel": rel1,
                  "hom": np.isin(c1, [1, 2, 3, 4])})
res["2_cosbin_x_relation_strict_hom"] = x.pivot_table(index="bin", columns="rel", values="hom", aggfunc="mean").reindex(BIN_LAB)
res["2_cosbin_x_relation_n"] = x.pivot_table(index="bin", columns="rel", values="hom", aggfunc="size").reindex(BIN_LAB)
# ---- 3 by proteome
sp = pd.Series(tax).map(lambda t: f"{names.get(t, t)} ({t})").values
r3 = comp(sp, c1, "query_species")
r3.insert(1, "domain", [names.get(tx[int(s.rsplit('(', 1)[1][:-1])][0]) for s in r3.index])
r3.insert(2, "kingdom", [names.get(tx[int(s.rsplit('(', 1)[1][:-1])][1]) for s in r3.index])
# same-species partner share
ss = pd.Series(tax[q1] == tax[b1]).groupby(sp).mean()
r3["frac_partner_same_species"] = ss.reindex(r3.index)
r3["z_strict_hom"] = (r3.strict_hom - r3.strict_hom.mean()) / r3.strict_hom.std()
r3["outlier"] = np.abs(r3.z_strict_hom) > 2
res["3_species"] = r3.sort_values("strict_hom", ascending=False)
# ---- 4 site properties
def tert(v): return pd.qcut(v, 3, labels=["T1(low)", "T2", "T3(high)"]).astype(object)
res["4_burrow"] = comp(tert(sites.rep_burrow_score.values), c1, "burrow_tertile")
res["4_volume"] = comp(pd.qcut(sites.site_volume_A3.values, 5, labels=[f"Q{i}" for i in range(1, 6)]).astype(object), c1, "volume_quintile")
res["4_plddt"] = comp(tert(sites.plddt_mean.values), c1, "plddt_tertile")
res["4_ligand_exp"] = comp(np.where(sites.exp_lig.values, "exp. ligand label", "no exp. label"), c1, "label")
# mean cosine per property for confounding context
ctx = {}
for k, g in [("burrow", tert(sites.rep_burrow_score.values)), ("volume", pd.qcut(sites.site_volume_A3.values, 5, labels=False).astype(object)),
             ("plddt", tert(sites.plddt_mean.values)), ("ligand", np.where(sites.exp_lig.values, "exp", "none"))]:
    ctx[k] = pd.Series(cos1).groupby(g).mean().round(3).to_dict()
res["4_mean_top1_cos"] = pd.DataFrame(ctx)
# property strata within cosine-matched (>=tau) too
hi = cos1 >= tau
for k, g in [("4_burrow_cos_ge_tau", tert(sites.rep_burrow_score.values)), ("4_ligand_exp_cos_ge_tau", np.where(sites.exp_lig.values, "exp. ligand label", "no exp. label"))]:
    res[k] = comp(np.asarray(g, object)[hi], c1[hi], k)
with open(os.path.join(OUT, "a2x_tables.json"), "w") as f:
    json.dump({"tau": tau, "n_sites": n, "n_with_other_species_in_top10": int(has.sum())}, f)
for k, v in res.items():
    v.to_csv(os.path.join(OUT, f"a2x_{k}.tsv"), sep="\t", float_format="%.4g")
    print("##", k); print(v.round(3).to_string()[:3000])
