"""Toy tests for the V3 re-ranking logic (scripts/v3_rerank/rerank_core.py) with the frozen V1 S_sup.

Status: first attempt, not independently verified.
Tests: (1) argmax of S chosen, NaN never chosen, ties broken by fingerprint rank, all-NaN -> -1;
(2) end-to-end: a noisy rotated/permuted copy of a toy query pocket hidden at a random fingerprint rank among random
decoy pockets is re-ranked to S-top-1 (typed and untyped S_sup); (3) bootstrap helpers return shares summing to 1
and CIs bracketing the point estimate.
Run: .venv/bin/python scripts/v3_rerank/test_rerank.py  -> results/v3_rerank/toy_tests.txt
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(ROOT, "scripts", "v1_orthogonal"))
import pocketsim as ps  # noqa: E402
import rerank_core as rc  # noqa: E402
from test_pocketsim import noisy, toy_pocket, transform  # noqa: E402  (V1 toy generators)

SEED = 0
N_REP = 10
N_DECOYS = 30
TRUE_NOISE = 0.5  # Angstrom; noise on the hidden true match


def untyped(X):
    return {**X, "t": np.zeros_like(X["t"])}


def main():
    res = {}
    res["argmax"] = rc.rerank_top1([0.1, 0.5, 0.3], [1, 2, 3]) == 1
    res["nan never chosen"] = rc.rerank_top1([np.nan, 0.2, np.nan], [1, 2, 3]) == 1
    res["tie -> better fp rank"] = rc.rerank_top1([0.4, 0.4, 0.1], [5, 2, 1]) == 1
    res["all nan -> -1"] = rc.rerank_top1([np.nan, np.nan], [1, 2]) == -1
    rng = np.random.default_rng(SEED)
    hit_t = hit_u = 0
    for _ in range(N_REP):
        Q = toy_pocket(rng)
        cands = [toy_pocket(rng) for _ in range(N_DECOYS)]
        pos = int(rng.integers(0, N_DECOYS + 1))
        cands.insert(pos, transform(noisy(Q, TRUE_NOISE, rng), rng))
        fp_rank = np.arange(1, len(cands) + 1)
        st = [ps.s_sup(Q, c, SEED) for c in cands]
        su = [ps.s_sup(untyped(Q), untyped(c), SEED) for c in cands]
        hit_t += rc.rerank_top1(st, fp_rank) == pos
        hit_u += rc.rerank_top1(su, fp_rank) == pos
    res[f"hidden true match recovered (typed) {hit_t}/{N_REP}"] = hit_t == N_REP
    res[f"hidden true match recovered (untyped) {hit_u}/{N_REP}"] = hit_u == N_REP
    cls = rng.choice(["a", "b", "c"], 200); clu = rng.integers(0, 40, 200)
    tab, _, _ = rc.cluster_boot_shares(cls, clu, ["a", "b", "c"], 200, SEED)
    res["shares sum to 1"] = bool(np.isclose(tab.share.sum(), 1))
    res["CI brackets point"] = bool(((tab.lo <= tab.share) & (tab.share <= tab.hi)).all())
    m, lo, hi = rc.cluster_boot_mean(rng.random(200), clu, 200, SEED)
    res["mean CI brackets point"] = lo <= m <= hi
    lines = [f"V3 re-ranking toy tests (seed {SEED})"] + [f"  {'PASS' if v else 'FAIL'}  {k}" for k, v in res.items()]
    lines.append("ALL PASS" if all(res.values()) else "SOME TESTS FAILED")
    os.makedirs(os.path.join(ROOT, "results", "v3_rerank"), exist_ok=True)
    open(os.path.join(ROOT, "results", "v3_rerank", "toy_tests.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    return all(res.values())


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
