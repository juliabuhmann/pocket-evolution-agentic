"""Toy tests for scripts/a3/a3lib.py (planted analogy, planted zero, stratum confounding, BH, expected counts).
Writes results/a3/toy_tests.json. Run: python scripts/a3/tests/test_a3lib.py
"""
import json
import os
import sys

import numpy as np
import torch

torch.set_num_threads(8)  # CPU budget: <= 8 processes/threads

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
import a3lib as L  # noqa: E402

ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
SEED = 0
N_SITES, N_CLASSES, N_CLUSTERS = 3000, 8, 150  # toy universe sizes (arbitrary, small)
TAU = 0.9
R_PERM, R_BOOT = 200, 200


def toy(planted_or, confound, seed=SEED):
    """Sites with one ligand class each (random), cluster ids, volume quintile / burrow tertile.
    Pairs: all cross-site pairs among a random subset. Exposure probability depends on stratum when `confound`
    (bigger sites more often exposed AND more often same-ligand), and on outcome via the planted OR."""
    rng = np.random.default_rng(seed)
    n = N_SITES
    vq = rng.integers(0, 5, n); bt = rng.integers(0, 3, n)
    clus = rng.integers(0, N_CLUSTERS, n)
    # ligand class: with confounding, large sites tend to share class 0
    lig = np.where(confound & (vq >= 3) & (rng.random(n) < 0.6), 0, rng.integers(0, N_CLASSES, n))
    mask = (1 << lig).astype(np.int64)
    m = 400_000
    a = rng.integers(0, n, m); b = rng.integers(0, n, m)
    ok = a != b; a, b = a[ok], b[ok]
    st = L.strata(vq, bt, a, b)
    same = (mask[a] & mask[b]) != 0
    big = (vq[a] >= 3) & (vq[b] >= 3)
    base = 0.01 + (0.05 if confound else 0) * big
    odds = base / (1 - base) * np.where(same, planted_or, 1.0)
    p = odds / (1 + odds)
    exposed = rng.random(len(a)) < p
    cos = np.where(exposed, rng.uniform(TAU, 1, len(a)), rng.uniform(0, TAU, len(a)))
    return dict(a=a, b=b, mask=mask, vq=vq, bt=bt, clus=clus, st=st, same=same, exposed=cos >= TAU, cos=cos)


def run(d, R=R_PERM):
    T = L.tables(d["st"], d["exposed"], d["same"])
    orr = float(L.mh_or(T))
    ag = L.Agg2x2(d["clus"][d["a"]], d["clus"][d["b"]], d["st"], d["exposed"], d["same"])
    assert np.allclose(ag.point(), T)
    bo = ag.boot_or(R_BOOT, SEED, K=N_CLUSTERS)
    lo, hi = L.percentile_ci(np.log(bo))
    cells = d["vq"] * 3 + d["bt"]
    pt = L.perm_test(d["a"], d["b"], d["mask"], cells, d["st"], d["exposed"], R, SEED, class_bits=[0, 1])
    return dict(mh_or=orr, crude_or=float(L.crude_or(T)), ci=[float(np.exp(lo)), float(np.exp(hi))],
                p=float(pt["p"][0]), perm_median=float(np.median(pt["or_perm"][:, 0])),
                class_or=[float(x) for x in pt["or_obs"][1:]], class_p=[float(x) for x in pt["p"][1:]])


def main():
    out = {}
    # 1. planted analogy: OR 3, no confounding -> MH OR ~ 3, CI excludes 1, p small
    r = run(toy(3.0, False))
    r["passed"] = bool(2.3 < r["mh_or"] < 3.9 and r["ci"][0] > 1 and r["p"] < 0.05)
    out["planted_analogy_or3"] = r
    # 2. planted zero: OR 1 -> CI covers 1, p not small, permutation median ~ 1
    r = run(toy(1.0, False))
    r["passed"] = bool(r["ci"][0] < 1 < r["ci"][1] and r["p"] > 0.05 and abs(np.log(r["perm_median"])) < 0.2)
    out["planted_zero"] = r
    # 3. confounding by size (OR 1 within strata, crude OR > 1): MH OR ~ 1, crude OR clearly > 1
    r = run(toy(1.0, True))
    r["passed"] = bool(r["crude_or"] > 1.3 and r["ci"][0] < 1 < r["ci"][1])
    out["confounded_zero"] = r
    # 4. MH OR on a hand table: two strata with OR 2 each -> 2
    T = np.array([[20, 10, 10, 10], [4, 2, 50, 50]], float)
    out["mh_hand"] = {"value": float(L.mh_or(T)), "passed": bool(abs(L.mh_or(T) - 2.0) < 1e-9)}
    # 5. BH against a hand-computed example (sorted p*n/rank = .04,.06,.0533,.2 -> running min from the top)
    q = L.bh(np.array([0.01, 0.04, 0.03, 0.2]))
    out["bh"] = {"q": q.tolist(), "passed": bool(np.allclose(q, [0.04, 0.16 / 3, 0.16 / 3, 0.2]))}
    # 6. expected counts: no association -> observed ~ expected_strat
    d = toy(1.0, True, seed=1)
    e = L.expected_same(d["st"], d["exposed"], d["same"])
    e["passed"] = bool(abs(e["observed"] - e["expected_strat"]) < 4 * np.sqrt(e["expected_strat"]) + 1)
    out["expected_counts_null"] = e
    # 7. pair_cell matches the A2 convention (scripts/a2/a2lib.cell_index) and is a bijection on unordered pairs
    qa, qb = np.meshgrid(np.arange(5), np.arange(5))
    c = L.pair_cell(qa.ravel(), qb.ravel(), 5)
    sys.path.insert(0, os.path.join(ROOT, "scripts", "a2"))
    from a2lib import cell_index
    out["pair_cell"] = {"passed": bool(len(np.unique(c)) == 15 and c.max() == 14 and
                                       np.array_equal(c, cell_index(qa.ravel(), qb.ravel())))}
    out["all_passed"] = all(v.get("passed", True) for v in out.values() if isinstance(v, dict))
    os.makedirs(os.path.join(ROOT, "results", "a3"), exist_ok=True)
    with open(os.path.join(ROOT, "results", "a3", "toy_tests.json"), "w") as fo:
        json.dump(out, fo, indent=2)
    print(json.dumps(out, indent=1))
    assert out["all_passed"]


if __name__ == "__main__":
    main()
