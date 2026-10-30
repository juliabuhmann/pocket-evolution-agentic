"""A3 step 1: site-pair universes for E3 (PREREG E3, A.3) and the catalogue.

(a) EXPERIMENTAL: all unordered cross-protein pairs among sites with >= 1 experimental non-generic ligand class
    (data/derived/site_labels.parquet). Exact enumeration; fp32 cosine on GPU; relationship class (classify.py via
    scripts/a2/common_a2.classify, fallback mode PREREG A.6).
(b) INFERRED (sensitivity): sites with any non-generic label (experimental or inferred). All pairs is ~1.5e9, so:
    every pair with cos >= TAU_99 (GPU threshold scan, exact) + a uniform seed-0 random sample of N_SAMPLE_INF
    cross-protein pairs (weight = N_pairs / N_SAMPLE_INF) for the cos < tau cells.
Outputs: data/large/a3/pairs_exp.npz, pairs_inf_high.npz, pairs_inf_sample.npz, results/a3/pairs_summary.json
Status: first attempt.
"""
import numpy as np

from common_a3 import A2, LARGE, RES, SEED, Labels, L, burrow_tertiles, load_tau, log, torch_setup, write_json

N_SAMPLE_INF = 40_000_000  # random-pair sample size for the inferred-label sensitivity (low-cos cells)
BLOCK = 512                # GPU row block for the threshold scan (keeps GPU memory < 8 GB)


def describe(S, a, b):
    return dict(st=L.strata(S.vq, S.bt, a, b).astype(np.int16),
                dlogv=np.abs(S.logv[a] - S.logv[b]).astype(np.float32))


def main():
    torch = torch_setup()
    tau = load_tau()["tau_cosine"]
    clf = A2.load_classifier()
    S = A2.Sites(clf)
    S.bt = burrow_tertiles()
    G = A2.GPUFingerprints(S)
    Lb = Labels()
    summ = {"tau": tau}

    # (a) experimental
    E = np.flatnonzero(Lb.exp != 0)
    i, j = np.triu_indices(len(E), 1)
    a, b = E[i], E[j]
    del i, j
    ok = S.prot[a] != S.prot[b]
    a, b = a[ok], b[ok]
    log("exp sites", len(E), "cross-protein pairs", len(a))
    cos = G.cos(a, b)
    cls = A2.classify(clf, a, b)
    np.savez(f"{LARGE}/pairs_exp.npz", a=a.astype(np.int32), b=b.astype(np.int32), cos=cos, cls=cls,
             **describe(S, a, b))
    summ["exp"] = {"n_sites": int(len(E)), "n_pairs": int(len(a)),
                   "class_counts": dict(zip(A2.CLASS_NAMES, np.bincount(cls, minlength=8).tolist()))}
    log(summ["exp"])
    del a, b, cos, cls

    # (b) inferred union: threshold scan
    Uu = np.flatnonzero(Lb.any != 0)
    X = G.X[torch.as_tensor(Uu, device=G.X.device)].float()
    X = X / X.norm(dim=1, keepdim=True)
    pu = torch.as_tensor(S.prot[Uu], device=X.device)
    t99 = float(tau["sens_99"])
    A_, B_, C_ = [], [], []
    for s in range(0, len(Uu), BLOCK):
        e = min(len(Uu), s + BLOCK)
        Cm = X[s:e] @ X.T
        r = torch.arange(s, e, device=X.device)[:, None]
        c = torch.arange(len(Uu), device=X.device)[None, :]
        keep = (Cm >= t99) & (c > r) & (pu[s:e, None] != pu[None, :])
        ii, jj = torch.nonzero(keep, as_tuple=True)
        A_.append((ii + s).cpu().numpy()); B_.append(jj.cpu().numpy()); C_.append(Cm[ii, jj].cpu().numpy())
        del Cm, keep
    ha, hb = Uu[np.concatenate(A_)], Uu[np.concatenate(B_)]
    hcos_mm = np.concatenate(C_)
    hcos = G.cos(ha, hb)  # same fp32 cosine routine as everywhere else
    log("inf high pairs (cos >= tau_99)", len(ha), "max |matmul - cos|", float(np.abs(hcos - hcos_mm).max()))
    hcls = A2.classify(clf, ha, hb)
    np.savez(f"{LARGE}/pairs_inf_high.npz", a=ha.astype(np.int32), b=hb.astype(np.int32), cos=hcos, cls=hcls,
             **describe(S, ha, hb))
    # total cross-protein pairs in the union (exact)
    npu = np.bincount(S.prot[Uu])
    n_tot = (len(Uu) ** 2 - int((npu.astype(np.int64) ** 2).sum())) // 2
    rng = np.random.default_rng(SEED)
    sa, sb, got = [], [], 0
    while got < N_SAMPLE_INF:
        k = int((N_SAMPLE_INF - got) * 1.02) + 1000
        x = rng.integers(0, len(Uu), k); y = rng.integers(0, len(Uu), k)
        okk = S.prot[Uu[x]] != S.prot[Uu[y]]
        sa.append(Uu[x[okk]]); sb.append(Uu[y[okk]]); got += int(okk.sum())
    sa, sb = np.concatenate(sa)[:N_SAMPLE_INF], np.concatenate(sb)[:N_SAMPLE_INF]
    scos = G.cos(sa, sb)
    scls = A2.classify(clf, sa, sb)
    np.savez(f"{LARGE}/pairs_inf_sample.npz", a=sa.astype(np.int32), b=sb.astype(np.int32), cos=scos, cls=scls,
             w=np.float64(n_tot / N_SAMPLE_INF), **describe(S, sa, sb))
    summ["inf"] = {"n_sites": int(len(Uu)), "n_pairs_total": int(n_tot), "n_high_tau99": int(len(ha)),
                   "n_sample": int(N_SAMPLE_INF), "sample_weight": n_tot / N_SAMPLE_INF,
                   "high_class_counts": dict(zip(A2.CLASS_NAMES, np.bincount(hcls, minlength=8).tolist()))}
    log(summ["inf"])
    write_json(summ, f"{RES}/pairs_summary.json")


if __name__ == "__main__":
    main()
