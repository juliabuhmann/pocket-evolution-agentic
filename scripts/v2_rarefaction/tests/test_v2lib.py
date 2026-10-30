"""Toy tests for scripts/v2_rarefaction/v2lib.py (restriction logic of the V2 rarefaction).

Run: .venv/bin/python scripts/v2_rarefaction/tests/test_v2lib.py   (CPU only; writes results/v2_rarefaction/toy_tests.json)
Toy sizes are named constants; seed 0.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from v2lib import first_in_subset, loglinear_fit, sample_subsets  # noqa: E402

ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
OUT = os.path.join(ROOT, "results", "v2_rarefaction", "toy_tests.json")
TOY_SITES, TOY_K, TOY_PROTEOMES, TOY_SUBSET_K, TOY_REPS = 300, 12, 8, 3, 20
results = {}


def check(name, cond, **info):
    results[name] = dict(passed=bool(cond), **info)
    print(("PASS " if cond else "FAIL ") + name, info)


def brute_first(nbr, site_prot, in_subset):
    q, pos = [], []
    for i in range(len(nbr)):
        if not in_subset[site_prot[i]]:
            continue
        q.append(i); p = -1
        for j, b in enumerate(nbr[i]):
            if b >= 0 and in_subset[site_prot[b]]:
                p = j; break
        pos.append(p)
    return np.array(q), np.array(pos)


def test_first_in_subset():
    rng = np.random.default_rng(0)
    site_prot = rng.integers(0, TOY_PROTEOMES, TOY_SITES)
    nbr = rng.integers(0, TOY_SITES, (TOY_SITES, TOY_K))
    nbr[rng.random(nbr.shape) < 0.2] = -1  # padding
    ok_all = True
    n_missing = 0
    for _ in range(TOY_REPS):
        ins = np.zeros(TOY_PROTEOMES, bool); ins[rng.choice(TOY_PROTEOMES, TOY_SUBSET_K, replace=False)] = True
        q, pos, has = first_in_subset(nbr, site_prot, ins)
        qb, pb = brute_first(nbr, site_prot, ins)
        ok_all &= np.array_equal(q, qb) and np.array_equal(pos, pb) and np.array_equal(has, pb >= 0)
        n_missing += int((pb < 0).sum())
    check("first_in_subset_matches_bruteforce", ok_all, reps=TOY_REPS, n_missing_seen=n_missing)
    # planted: query 0 in proteome 0; neighbours in proteomes 1,2,0 -> subset {0,2} must pick column 1
    sp = np.array([0, 1, 2, 0]); nb = np.array([[1, 2, 3], [-1, -1, -1], [-1, -1, -1], [-1, -1, -1]])
    ins = np.array([True, False, True])
    q, pos, has = first_in_subset(nb, sp, ins)
    check("planted_first_in_subset", q.tolist() == [0, 2, 3] and pos.tolist() == [1, -1, -1],
          q=q.tolist(), pos=pos.tolist())
    ins_full = np.ones(3, bool)
    q, pos, _ = first_in_subset(nb, sp, ins_full)
    check("full_set_is_column0", pos[0] == 0)


def test_sample_subsets():
    rng = np.random.default_rng(0)
    dom = np.array([0] * 1 + [1] * 5 + [2] * 10)  # one domain with a single proteome (no requirement possible)
    subs = sample_subsets(len(dom), 4, 50, rng, prot_domain=dom, min_per_domain=2)
    ok = all(len(set(s)) == 4 and (dom[s] == 1).sum() >= 2 and (dom[s] == 2).sum() >= 2 for s in subs)
    check("constrained_subsets_respect_minimum", ok, n=len(subs))
    check("singleton_domain_not_forced", any((dom[s] == 0).sum() == 0 for s in subs))
    full = sample_subsets(len(dom), len(dom), 10, rng)
    check("full_k_single_set", len(full) == 1 and np.array_equal(full[0], np.arange(len(dom))))
    try:
        sample_subsets(len(dom), 3, 1, rng, prot_domain=dom, min_per_domain=2); raised = False
    except ValueError:
        raised = True
    check("infeasible_raises", raised)


def test_fit():
    k = np.array([5, 10, 20, 40]); a, b = 0.4, -0.05
    f = loglinear_fit(k, a + b * np.log(k))
    check("loglinear_planted", abs(f["a"] - a) < 1e-9 and abs(f["b"] - b) < 1e-9, a=f["a"], b=f["b"])


if __name__ == "__main__":
    test_first_in_subset(); test_sample_subsets(); test_fit()
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    json.dump(results, open(OUT, "w"), indent=2, default=str)
    assert all(r["passed"] for r in results.values())
