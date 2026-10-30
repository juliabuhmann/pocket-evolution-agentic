"""Verifier: E3 MH OR, crude OR, expected counts, size-only, shuffled, small-molecule; independent of scripts/a3."""
import os, sys, json, time
import numpy as np, pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))  # project root
OUT = f"{ROOT}/data/large/a3_verification"  # large intermediates (gitignored)
os.makedirs(OUT, exist_ok=True)
os.chdir(ROOT)
sys.path.insert(0, f"{ROOT}/scripts/orthology")
from classify import C  # noqa
TAU = json.load(open("results/a2/tau.json"))["tau_cosine"]
SEED = 0
NONSMALL = {"nucleic_acid", "peptide", "other"}

P = np.load(f"{OUT}/pairs.npz"); S = pd.read_pickle(f"{OUT}/sites.pkl")
u = P["cls"] == C["unrelated"]
iu, ju, cos = P["iu"][u], P["ju"][u], P["cos"][u]
print("unrelated pairs", len(iu), "dup check (i<j strictly):", bool((iu < ju).all()))

classes = sorted({c for v in S.classes for c in v})
cidx = {c: k for k, c in enumerate(classes)}
B = np.zeros((len(S), len(classes)), bool)
for r, v in enumerate(S.classes):
    B[r, [cidx[c] for c in v]] = True


def strata(pop_mask=None):
    # quintile / tertile cut points over ALL atlas sites (matches A3 exactly; exp-site ranks gave MH 15.28)
    allS = pd.read_parquet("data/derived/sites.parquet", columns=["site_volume_A3", "rep_burrow_score"])
    qv = np.quantile(allS.site_volume_A3, [.2, .4, .6, .8]); qb = np.quantile(allS.rep_burrow_score, [1/3, 2/3])
    return (np.searchsorted(qv, S.site_volume_A3.to_numpy(), side="right"),
            np.searchsorted(qb, S.rep_burrow_score.to_numpy(), side="right"))


def pair_cell(vq, bt, a, b):
    lo, hi = np.minimum(vq[a], vq[b]), np.maximum(vq[a], vq[b])
    vcell = lo * 5 + hi
    lo2, hi2 = np.minimum(bt[a], bt[b]), np.maximum(bt[a], bt[b])
    return vcell * 9 + lo2 * 3 + hi2


def share(Bm, a, b, chunk=4_000_000):
    out = np.empty(len(a), bool)
    for k in range(0, len(a), chunk):
        out[k:k+chunk] = (Bm[a[k:k+chunk]] & Bm[b[k:k+chunk]]).any(1)
    return out


def mh(expo, outc, cell, w=None):
    ncell = cell.max() + 1
    w = np.ones(len(expo)) if w is None else w
    A = np.bincount(cell, w * (expo & outc), ncell); Bc = np.bincount(cell, w * (expo & ~outc), ncell)
    Cc = np.bincount(cell, w * (~expo & outc), ncell); D = np.bincount(cell, w * (~expo & ~outc), ncell)
    N = A + Bc + Cc + D; ok = N > 0
    num = (A * D / np.where(ok, N, 1)).sum(); den = (Bc * Cc / np.where(ok, N, 1)).sum()
    crude = (A.sum() * D.sum()) / (Bc.sum() * Cc.sum())
    exp_strat = ((A + Bc) * (A + Cc) / np.where(ok, N, 1)).sum()
    exp_crude = (A.sum() + Bc.sum()) * (A.sum() + Cc.sum()) / N.sum()
    return dict(MH=num / den, crude=crude, pairs=int(N.sum()), exposed=int((A + Bc).sum()),
                exp_same=int(A.sum()), expected_strat=exp_strat, expected_crude=exp_crude)


vq, bt = strata()
cell = pair_cell(vq, bt, iu, ju)
print("n cells", len(np.unique(cell)))
same = share(B, iu, ju)
res = {}
for name, t in TAU.items():
    res[f"tau_{name}"] = mh(cos >= t, same, cell)
spec = np.array([c != "other" for c in classes])
res["outcome_specific"] = mh(cos >= TAU["primary"], share(B[:, spec], iu, ju), cell)
sm = np.array([c not in NONSMALL for c in classes])
same_sm = share(B[:, sm], iu, ju)
res["outcome_small_molecule"] = mh(cos >= TAU["primary"], same_sm, cell)
hasm = B[:, sm].any(1)
U = hasm[iu] & hasm[ju]
res["small_molecule_universe"] = mh(cos[U] >= TAU["primary"], same_sm[U], cell[U])
for name in ["sens_99", "sens_99.99"]:
    res[f"small_molecule_universe_tau_{name}"] = mh(cos[U] >= TAU[name], same_sm[U], cell[U])

# size-only
lv = np.log(S.site_volume_A3.to_numpy())
dl = np.abs(lv[iu] - lv[ju])
res["size_only_dlogV_eq_0"] = mh(dl <= 0, same, cell)
rng = np.random.default_rng(SEED)
nexp = int((cos >= TAU["primary"]).sum())
order = np.lexsort((rng.random(len(dl)), dl))
e = np.zeros(len(dl), bool); e[order[:nexp]] = True
res["size_only_count_matched"] = mh(e, same, cell)
nexp_sm = int((cos[U] >= TAU["primary"]).sum()); dlU = dl[U]
order = np.lexsort((rng.random(len(dlU)), dlU)); e = np.zeros(len(dlU), bool); e[order[:nexp_sm]] = True
res["small_molecule_universe_size_only_count_matched"] = mh(e, same_sm[U], cell[U])

# shuffled labels: permute label rows among sites (global, 5 seeds) and within volume x burrow site strata
for s in range(5):
    r = np.random.default_rng(s)
    res[f"shuffled_global_seed{s}"] = mh(cos >= TAU["primary"], share(B[r.permutation(len(B))], iu, ju), cell)
sc = vq * 3 + bt
perm = np.arange(len(B)); r = np.random.default_rng(0)
for g in np.unique(sc):
    idx = np.where(sc == g)[0]; perm[idx] = r.permutation(idx)
res["shuffled_within_site_stratum_seed0"] = mh(cos >= TAU["primary"], share(B[perm], iu, ju), cell)

# composition of shared-ligand high pairs
hi = cos >= TAU["primary"]
comp = {c: int((B[iu[hi], k] & B[ju[hi], k]).sum()) for c, k in cidx.items()}
res["high_shared_class_counts"] = comp
res["high_same_only_nucleic"] = int((same[hi] & ~share(B[:, [c != 'nucleic_acid' for c in classes]], iu[hi], ju[hi])).sum())
json.dump(res, open(f"{OUT}/e3_res.json", "w"), indent=1, default=float)
for k, v in res.items():
    print(k, {a: (round(b, 3) if isinstance(b, float) else b) for a, b in v.items()} if isinstance(v, dict) else v)
np.save(f"{OUT}/hi_idx.npy", np.where(P["cls"] == C["unrelated"])[0][hi])
