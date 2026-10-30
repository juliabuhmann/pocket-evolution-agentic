"""Toy tests for scripts/a2/a2lib.py (DESIGN §5: planted fractions, planted-zero, bootstrap coverage).

Run: python scripts/a2/tests/test_a2lib.py   (CPU only; writes results/a2/toy_tests.json)
All toy parameters are named constants below; seeds fixed.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from a2lib import (PairAggregate, cell_index, composition, e2_decompose, exceed_counts, family_weights,  # noqa: E402
                   multiplicities, percentile_ci, rate, size_adjusted_pu)

ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
OUT = os.path.join(ROOT, "results", "a2", "toy_tests.json")
results = {}


def check(name, cond, **info):
    results[name] = dict(passed=bool(cond), **{k: (float(v) if np.isscalar(v) else v) for k, v in info.items()})
    print(("PASS " if cond else "FAIL ") + name, info)


def test_exceed_counts():
    rng = np.random.default_rng(0)
    x = rng.random(1000); w = rng.random(1000); t = np.array([0.1, 0.5, 0.9, 1.1])
    brute = np.array([(w * (x >= ti)).sum() for ti in t])
    check("exceed_counts_vs_bruteforce", np.allclose(exceed_counts(x, w, t), brute))


# Planted universe: class sizes and Bernoulli exceedance rates (toy values chosen so A_desc is ~0.3)
TOY_N = {"ortholog": 20_000, "paralog_same_species": 10_000, "paralog_between_species": 30_000,
         "remote_homolog": 200_000, "same_fold_unclear": 100_000, "undetermined": 500_000, "unrelated": 3_000_000}
TOY_P = {"ortholog": 0.20, "paralog_same_species": 0.10, "paralog_between_species": 0.08, "remote_homolog": 0.02,
         "same_fold_unclear": 0.01, "undetermined": 0.004, "unrelated": 0.002}
TOY_SAMPLE = 200_000  # per-class sample size (classes smaller than this are enumerated)


def _truth(N, p):
    pu = p["unrelated"]
    N_high = sum(N[c] * p[c] for c in N)
    desc = sum(N[c] * (p[c] - pu) for c in ("ortholog", "paralog_same_species", "paralog_between_species",
                                            "remote_homolog")) / N_high
    unc = sum(N[c] * (p[c] - pu) for c in ("same_fold_unclear", "undetermined")) / N_high
    return desc, unc, sum(N.values()) * pu / N_high


def test_e2_planted(p_def=TOY_P, name="e2_planted_fractions", seed=1):
    rng = np.random.default_rng(seed)
    # realise the universe (each pair hits with its class rate), then estimate from samples
    real = {c: rng.random(n) < p_def[c] for c, n in TOY_N.items()}
    p_real = {c: v.mean() for c, v in real.items()}
    t_desc, t_unc, t_B = _truth(TOY_N, p_real)
    # check that the realised decomposition equals the definition on the realised hit counts
    N_high_direct = sum(v.sum() for v in real.values())
    est_p = {}
    for c, v in real.items():
        s = v if len(v) <= TOY_SAMPLE else v[rng.choice(len(v), TOY_SAMPLE, replace=False)]
        est_p[c] = rate(s.astype(float), None, [0.5])
    pu_seed1 = rate(real["unrelated"][rng.choice(len(real["unrelated"]), TOY_SAMPLE, replace=False)].astype(float),
                    None, [0.5])
    e = e2_decompose(TOY_N, est_p, pu_seed1)
    tol = 0.03
    check(name, abs(e["A_desc"][0] - t_desc) < tol and abs(e["B"][0] - t_B) < tol
          and abs(e["A_desc"][0] + e["A_unclear"][0] + e["B"][0] - 1) < 1e-9,
          A_desc_true=t_desc, A_desc_est=e["A_desc"][0], A_unclear_true=t_unc, A_unclear_est=e["A_unclear"][0],
          B_true=t_B, B_est=e["B"][0], N_high_direct=N_high_direct, N_high_formula=sum(TOY_N[c] * p_real[c] for c in TOY_N))


def test_e2_planted_zero(seed=2, n_boot=200):
    """All classes share the unrelated rate -> A_desc = A_unclear = 0; cluster-bootstrap CI must cover 0."""
    rng = np.random.default_rng(seed)
    K = 300
    pu = 0.01
    rows_ca, rows_cb, rows_g, rows_h = [], [], [], []
    classes = list(TOY_N)
    for gi, c in enumerate(classes):
        n = 50_000
        ca, cb = rng.integers(0, K, n), rng.integers(0, K, n)
        rows_ca.append(ca); rows_cb.append(cb); rows_g.append(np.full(n, gi)); rows_h.append(rng.random(n) < pu)
    ca, cb, g, h = map(np.concatenate, (rows_ca, rows_cb, rows_g, rows_h))
    agg = PairAggregate(ca, cb, g, None, h, len(classes))
    sw, sh = agg.point()
    p = {c: sh[i] / sw[i] for i, c in enumerate(classes)}
    e = e2_decompose(TOY_N, p, p["unrelated"])
    bs = []
    for M in multiplicities(K, n_boot, 0, batch=50):
        bw, bh = agg.boot(M)
        for r in range(M.shape[0]):
            pr = {c: bh[r, i] / bw[r, i] for i, c in enumerate(classes)}
            bs.append(e2_decompose(TOY_N, pr, pr["unrelated"])["A_desc"][0])
    lo, hi = percentile_ci(np.array(bs))
    check("e2_planted_zero_ci_covers_0", lo <= 0 <= hi, A_desc=e["A_desc"][0], lo=lo, hi=hi)


def test_size_adjusted():
    rng = np.random.default_rng(3)
    n = 100_000
    qa, qb = rng.integers(0, 5, n), rng.integers(0, 5, n)
    cells = cell_index(qa, qb)
    check("cell_index_range", cells.min() == 0 and cells.max() == 14 and len(np.unique(cells)) == 15)
    # hit rate depends on cell; a class with the same cell composition gets p_u_adj == p_u
    pcell = np.linspace(0.001, 0.05, 15)
    hits = rng.random(n) < pcell[cells]
    padj_same = size_adjusted_pu(cells, hits, cells, None, 15)
    # a class concentrated in the highest-rate cell gets that cell's rate
    padj_conc = size_adjusted_pu(cells, hits, np.full(1000, 14), None, 15)
    check("size_adjusted_pu", abs(padj_same - hits.mean()) < 1e-12 and abs(padj_conc - hits[cells == 14].mean()) < 1e-12,
          padj_same=padj_same, p_u=hits.mean(), padj_conc=padj_conc)


# NN composition with planted class fractions per family
NN_FAMILIES = {0: (5000, [0.6, 0.3, 0.1]), 1: (500, [0.1, 0.2, 0.7]), 2: (50, [0.0, 0.0, 1.0])}


def test_nn_composition(seed=4):
    rng = np.random.default_rng(seed)
    cls, fam = [], []
    for f, (n, frac) in NN_FAMILIES.items():
        counts = np.round(np.array(frac) * n).astype(int)
        cls.append(np.repeat(np.arange(3), counts)); fam.append(np.full(counts.sum(), f))
    cls, fam = np.concatenate(cls), np.concatenate(fam)
    names = ["descent", "unclear", "unrelated"]
    raw = composition(cls, names)
    fw = composition(cls, names, family_weights(fam))
    tot = sum(n for n, _ in NN_FAMILIES.values())
    raw_true = np.sum([n * np.array(f) for n, f in NN_FAMILIES.values()], 0) / tot
    fw_true = np.mean([np.array(f) for _, f in NN_FAMILIES.values()], 0)
    check("nn_composition_planted_raw", np.allclose([raw[k] for k in names], raw_true, atol=1e-3),
          est=[raw[k] for k in names], true=raw_true.tolist())
    check("nn_composition_planted_family_weighted", np.allclose([fw[k] for k in names], fw_true, atol=1e-3),
          est=[fw[k] for k in names], true=fw_true.tolist())
    # planted zero: no unrelated neighbours anywhere -> share exactly 0
    z = composition(np.zeros(100, int), names)
    check("nn_composition_planted_zero_unrelated", z["unrelated"] == 0.0)


# Bootstrap coverage under two-way cluster correlation
COV_K = 150  # clusters
COV_SIGMA = 0.8  # cluster random-effect sd on the logit scale
COV_MU = -3.0
COV_N = 20_000  # pairs per replicate
COV_REPS = 150
COV_BOOT = 200
COV_WITHIN = 0.3  # share of pairs whose two sites are in the same cluster


def test_bootstrap_coverage(seed=5):
    rng = np.random.default_rng(seed)
    # true p: expectation over cluster effects and random cluster pairs (large Monte Carlo)
    ua, ub = rng.normal(0, COV_SIGMA, 4_000_000), rng.normal(0, COV_SIGMA, 4_000_000)
    ws = rng.random(4_000_000) < COV_WITHIN
    ub[ws] = ua[ws]
    p_true = float((1 / (1 + np.exp(-(COV_MU + ua + ub)))).mean())
    cover = cover_naive = 0
    widths = []
    for r in range(COV_REPS):
        u = rng.normal(0, COV_SIGMA, COV_K)
        ca, cb = rng.integers(0, COV_K, COV_N), rng.integers(0, COV_K, COV_N)
        same = rng.random(COV_N) < COV_WITHIN  # within-cluster pairs (like orthologs sharing a family)
        cb[same] = ca[same]
        h = rng.random(COV_N) < 1 / (1 + np.exp(-(COV_MU + u[ca] + u[cb])))
        agg = PairAggregate(ca, cb, np.zeros(COV_N, int), None, h, 1)
        bs = []
        for M in multiplicities(COV_K, COV_BOOT, r, batch=100):
            bw, bh = agg.boot(M)
            bs.append(bh[:, 0, 0] / bw[:, 0])
        lo, hi = percentile_ci(np.concatenate(bs))
        cover += lo <= p_true <= hi
        widths.append(hi - lo)
        ph = h.mean(); se = np.sqrt(ph * (1 - ph) / COV_N)
        cover_naive += (ph - 1.96 * se) <= p_true <= (ph + 1.96 * se)
    cov = cover / COV_REPS
    # percentile two-way cluster bootstrap is known to be somewhat conservative; accept 0.88-0.995
    check("bootstrap_coverage_two_way_cluster", 0.88 <= cov <= 0.995, coverage=cov, within_cluster_share=COV_WITHIN,
          naive_iid_coverage=cover_naive / COV_REPS, p_true=p_true, mean_width=float(np.mean(widths)), reps=COV_REPS)


if __name__ == "__main__":
    test_exceed_counts()
    test_e2_planted()
    test_e2_planted_zero()
    test_size_adjusted()
    test_nn_composition()
    test_bootstrap_coverage()
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    json.dump(results, open(OUT, "w"), indent=2)
    n_fail = sum(not v["passed"] for v in results.values())
    print(f"{len(results) - n_fail}/{len(results)} passed")
    sys.exit(1 if n_fail else 0)
