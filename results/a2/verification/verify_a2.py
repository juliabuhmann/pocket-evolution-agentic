"""Independent re-implementation of A2 headline numbers (tau, NN view, E1 ortholog/unrelated rates, E2 rough).

Does NOT import scripts/a2. Uses the shared classifier scripts/orthology/classify.py (fallback mode: no all-vs-all
Foldseek hits file present; 'in Foldseek' = membership in data/foldseek/atlas_db_accessions.txt).
Run: CUDA_VISIBLE_DEVICES=3 .venv/bin/python results/a2/verification/verify_a2.py > results/a2/verification/verify.log
Status: verifier's first pass; numbers are what this script printed, not independently re-verified.
"""
import json
import os
import sys
import time

import numpy as np
import pandas as pd
import torch

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "scripts", "orthology"))
from classify import CLASS_NAMES, Classifier  # noqa: E402

OUT = os.path.dirname(os.path.abspath(__file__))
N_RANDOM = int(os.environ.get("N_RANDOM", 10_000_000))   # per seed; task asks >= 5 M
N_FAMILY = int(os.environ.get("N_FAMILY", 5_000_000))    # same-root-family site pairs (Ancestra classes)
N_BRUTE = 20_000                                         # queries for brute-force top-1 check of the kNN list
PCTS = {"primary": 99.9, "sens_99": 99.0, "sens_99.99": 99.99}  # PREREG TAU_PRIMARY / TAU_SENSITIVITY
DEV = torch.device("cuda:0")  # CUDA_VISIBLE_DEVICES=3
t0 = time.time()
log = lambda *a: print(f"[{time.time()-t0:7.1f}s]", *a, flush=True)  # noqa: E731

# ------------------------------------------------------------------ data
sites = pd.read_parquet(os.path.join(ROOT, "data/derived/sites.parquet"),
                        columns=["site_id", "accession", "member_rows", "rep_row"])
S = len(sites)
acc_code, acc_uni = pd.factorize(sites.accession)
acc_code = acc_code.astype(np.int64)
rep_row = sites.rep_row.to_numpy(np.int64)
ex = sites[["member_rows"]].explode("member_rows")
row2site = np.full(int(ex.member_rows.max()) + 1, -1, np.int64)
row2site[ex.member_rows.to_numpy(np.int64)] = ex.index.to_numpy(np.int64)
assert (row2site >= 0).all() and (row2site[rep_row] == np.arange(S)).all()
s_per_prot = np.bincount(acc_code)
N_total = (S * S - (s_per_prot.astype(np.float64) ** 2).sum()) / 2
log("sites", S, "N_total cross-protein unordered site pairs", f"{N_total:.0f}")

X = torch.from_numpy(np.load(os.path.join(ROOT, "data/large/fp16.npy"))).to(DEV)  # fp16, ~1.4 GB
Xn = None  # normalise per chunk in fp32


def cos_pairs(a, b, chunk=400_000):
    out = np.empty(len(a), np.float32)
    for s in range(0, len(a), chunk):
        ia = torch.from_numpy(rep_row[a[s:s + chunk]]).to(DEV)
        ib = torch.from_numpy(rep_row[b[s:s + chunk]]).to(DEV)
        va, vb = X[ia].float(), X[ib].float()
        c = (va * vb).sum(1) / (va.norm(dim=1) * vb.norm(dim=1))
        out[s:s + chunk] = c.cpu().numpy()
    return out


clf = Classifier.load()
assert clf.hx is None or clf.hx.foldseek_keys is None, "all-vs-all hits loaded -> not fallback mode"
log("classifier loaded; in_foldseek share", clf.in_foldseek.mean())


def classify(a, b, chunk=5_000_000):
    return np.concatenate([clf.classify_sites(a[s:s + chunk], b[s:s + chunk]) for s in range(0, len(a), chunk)])


def random_cross(seed, n):
    rng = np.random.default_rng(seed)
    a = rng.integers(0, S, int(n * 1.01) + 1000)
    b = rng.integers(0, S, len(a))
    m = acc_code[a] != acc_code[b]
    return a[m][:n], b[m][:n]


res = {}
samples = {}
for seed in (0, 1):
    a, b = random_cross(seed, N_RANDOM)
    c = cos_pairs(a, b)
    k = classify(a, b)
    samples[seed] = (a, b, c, k)
    cnt = {CLASS_NAMES[i]: int((k == i).sum()) for i in range(len(CLASS_NAMES))}
    log(f"seed{seed} random", N_RANDOM, cnt)
    res[f"seed{seed}_counts"] = cnt

c0, k0 = samples[0][2], samples[0][3]
U = CLASS_NAMES.index("unrelated")
tau = {k: float(np.percentile(c0[k0 == U].astype(np.float64), p)) for k, p in PCTS.items()}
log("tau", tau)
res["tau"] = tau
# fp16-precision check: tau from fp16 products
a0, b0 = samples[0][0][:2_000_000], samples[0][1][:2_000_000]
m0 = k0[:2_000_000] == U
c16 = (X[torch.from_numpy(rep_row[a0[m0]]).to(DEV)] * X[torch.from_numpy(rep_row[b0[m0]]).to(DEV)]).sum(1)
res["fp16_max_abs_diff_2M"] = float(np.abs(c16.float().cpu().numpy() - c0[:2_000_000][m0]).max())
log("fp16 vs fp32 max abs diff (2M unrelated pairs)", res["fp16_max_abs_diff_2M"])
del c16

# ------------------------------------------------------------------ same-root-family sampler (Ancestra classes)
fam_of_acc = clf.O.family[clf.O.index_of(acc_uni.astype(str))]
fam_site = fam_of_acc[acc_code]
order = np.argsort(fam_site, kind="stable")
fs_sorted = fam_site[order]
fstart = np.searchsorted(fs_sorted, fam_site, "left")
fend = np.searchsorted(fs_sorted, fam_site, "right")
fam_n = (fend - fstart).astype(np.float64)
w = fam_n - s_per_prot[acc_code]  # ordered same-family cross-protein partners of each site
W = w.sum()
rng = np.random.default_rng(0)
a = rng.choice(S, size=int(N_FAMILY * 1.6), p=w / W)
pos = fstart[a] + (rng.random(len(a)) * fam_n[a]).astype(np.int64)
b = order[pos]
m = acc_code[a] != acc_code[b]
af, bf = a[m][:N_FAMILY], b[m][:N_FAMILY]
cf = cos_pairs(af, bf)
kf = classify(af, bf)
famcnt = {CLASS_NAMES[i]: int((kf == i).sum()) for i in range(len(CLASS_NAMES))}
log("family sampler", famcnt, "W/2 =", W / 2)
res["family_sample_counts"] = famcnt
res["N_samefamily_unordered"] = W / 2

# ------------------------------------------------------------------ E1 / E2
pu = {k: float((samples[1][2][samples[1][3] == U] >= t).mean()) for k, t in tau.items()}
cls_names = ["ortholog", "paralog_same_species", "paralog_between_species", "remote_homolog",
             "same_fold_unclear", "undetermined"]
pooled_k = np.concatenate([samples[0][3], samples[1][3]])
pooled_c = np.concatenate([samples[0][2], samples[1][2]])
Nc, pc = {}, {}
for cn in cls_names + ["unrelated"]:
    i = CLASS_NAMES.index(cn)
    if cn in ("ortholog", "paralog_same_species", "paralog_between_species"):
        Nc[cn] = W / 2 * (kf == i).mean()
        pc[cn] = {k: float((cf[kf == i] >= t).mean()) for k, t in tau.items()}
    else:
        Nc[cn] = N_total * (pooled_k == i).mean()
        pc[cn] = {k: float((pooled_c[pooled_k == i] >= t).mean()) for k, t in tau.items()}
pc["unrelated"] = pu
# paralog pooled (both species kinds)
ip = [CLASS_NAMES.index("paralog_same_species"), CLASS_NAMES.index("paralog_between_species")]
mp = np.isin(kf, ip)
pc["paralog"] = {k: float((cf[mp] >= t).mean()) for k, t in tau.items()}
e1 = {cn: {k: {"p": pc[cn][k], "RR": pc[cn][k] / pu[k]} for k in tau} for cn in pc}
log("E1", json.dumps(e1, indent=1))
res["N_c"] = Nc
res["E1"] = e1
res["random_ortholog_share_vs_exact"] = {"N_c_from_random": N_total * (pooled_k == 1).mean(), "N_c_family": Nc["ortholog"]}

e2 = {}
for k in tau:
    terms = {cn: Nc[cn] * (pc[cn][k] - pu[k]) for cn in cls_names}
    N_high = sum(Nc[cn] * pc[cn][k] for cn in cls_names) + Nc["unrelated"] * pu[k]
    # PREREG A.2: B = N_total p_u / N_high; ensure identity uses the same N_total = sum N_c
    Nsum = sum(Nc.values())
    B = Nsum * pu[k] / N_high
    A_desc = sum(terms[c] for c in ["ortholog", "paralog_same_species", "paralog_between_species", "remote_homolog"]) / N_high
    A_unc = sum(terms[c] for c in ["same_fold_unclear", "undetermined"]) / N_high
    e2[k] = {"A_desc": A_desc, "A_unclear": A_unc, "B": B, "sum": A_desc + A_unc + B, "N_high": N_high,
             "Nsum_vs_Ntotal": Nsum / N_total, "terms_over_Nhigh": {c: terms[c] / N_high for c in terms}}
log("E2", json.dumps(e2, indent=1))
res["E2"] = e2

# ------------------------------------------------------------------ NN view
knn_idx = np.load(os.path.join(ROOT, "data/large/knn_idx.npy"), mmap_mode="r")
knn_sim = np.load(os.path.join(ROOT, "data/large/knn_sim.npy"), mmap_mode="r")
nn = np.full(S, -1, np.int64)
nn_sim = np.full(S, np.nan, np.float32)
n_self_in_list = 0
unsorted = 0
for s in range(0, S, 200_000):
    q = np.arange(s, min(S, s + 200_000))
    I = np.asarray(knn_idx[rep_row[q]], np.int64)
    V = np.asarray(knn_sim[rep_row[q]], np.float32)
    unsorted += int((np.diff(V, axis=1) > 1e-3).any(1).sum())
    n_self_in_list += int((I == rep_row[q][:, None]).any(1).sum())
    valid = I >= 0
    ns = np.where(valid, row2site[np.maximum(I, 0)], -1)
    ok = valid & (acc_code[np.maximum(ns, 0)] != acc_code[q][:, None])
    has = ok.any(1)
    j = ok.argmax(1)
    nn[q[has]] = ns[has, j[has]]
    nn_sim[q[has]] = V[has, j[has]]
has = nn >= 0
log("NN: with neighbour", int(has.sum()), "self row in list", n_self_in_list, "rows w/ unsorted sims", unsorted)
qa = np.nonzero(has)[0]
assert (acc_code[qa] != acc_code[nn[qa]]).all()
kn = classify(qa, nn[qa])
comp = {CLASS_NAMES[i]: float((kn == i).mean()) for i in range(len(CLASS_NAMES))}
log("NN top1 composition", comp)
cn_ = cos_pairs(qa, nn[qa])
res["nn"] = {"n_with": int(has.sum()), "self_in_list": n_self_in_list, "composition": comp,
             "share_cos_ge_tau": float((cn_ >= tau["primary"]).mean()),
             "max_abs_knnsim_minus_fp32cos": float(np.nanmax(np.abs(cn_ - nn_sim[qa])))}
mt = cn_ >= tau["primary"]
res["nn"]["composition_cos_ge_tau"] = {CLASS_NAMES[i]: float((kn[mt] == i).mean()) for i in range(len(CLASS_NAMES))}
log("NN extra", res["nn"])

# brute-force check: exact top-1 cross-protein site (over all pocket rows, mapped to sites) for N_BRUTE queries
rng = np.random.default_rng(0)
qb = np.sort(rng.choice(S, N_BRUTE, replace=False))
acc_row = torch.from_numpy(acc_code[row2site]).to(DEV)
best = np.empty(N_BRUTE, np.int64); bestv = np.empty(N_BRUTE, np.float32)
for s in range(0, N_BRUTE, 500):
    qq = qb[s:s + 500]
    Q = X[torch.from_numpy(rep_row[qq]).to(DEV)]
    bv = torch.full((len(qq),), -9.0, device=DEV); bi = torch.zeros(len(qq), dtype=torch.long, device=DEV)
    qacc = torch.from_numpy(acc_code[qq]).to(DEV)
    for r in range(0, X.shape[0], 400_000):
        sim = (Q @ X[r:r + 400_000].T).float()
        sim[qacc[:, None] == acc_row[r:r + 400_000][None, :]] = -9.0
        v, i = sim.max(1)
        upd = v > bv
        bv = torch.where(upd, v, bv); bi = torch.where(upd, i + r, bi)
    best[s:s + 500] = row2site[bi.cpu().numpy()]; bestv[s:s + 500] = bv.cpu().numpy()
agree = float((best == nn[qb]).mean())
kb = classify(qb, best)
res["brute"] = {"n": N_BRUTE, "top1_site_agreement_with_knn": agree,
                "class_agreement": float((kb == clf.classify_sites(qb, nn[qb])).mean()),
                "composition_brute": {CLASS_NAMES[i]: float((kb == i).mean()) for i in range(len(CLASS_NAMES))}}
log("brute", res["brute"])

# 50-pair spot-check sample (written out for the independent raw-table check in spotcheck_a2.py)
rng = np.random.default_rng(0)
rows = []
for i in range(len(CLASS_NAMES)):
    src = [(samples[0][0], samples[0][1], samples[0][3]), (af, bf, kf), (qa, nn[qa], kn)]
    pool = [(x, y) for A, B, K in src for x, y in zip(A[K == i][:2000], B[K == i][:2000])]
    if not pool:
        continue
    for t in rng.choice(len(pool), min(7, len(pool)), replace=False):
        rows.append((pool[t][0], pool[t][1], CLASS_NAMES[i]))
pd.DataFrame(rows, columns=["site_a", "site_b", "clf_class"]).head(50).to_csv(os.path.join(OUT, "spot_pairs.tsv"), sep="\t", index=False)
json.dump(res, open(os.path.join(OUT, "verify_a2.json"), "w"), indent=1, default=float)
log("done")
