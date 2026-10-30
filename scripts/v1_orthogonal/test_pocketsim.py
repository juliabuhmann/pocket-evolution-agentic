"""Toy tests for scripts/v1_orthogonal/pocketsim.py (PREREG Addendum B: "tested on toy data first").

Status: first attempt, not independently verified.
Synthetic pockets: N_TOY_RES residues, CA uniform in a ball of radius TOY_RADIUS, side-chain centroid at SC_OFFSET from
CA in a random direction, uniform random coarse types. Seed TOY_SEED.
Tests: (1) identical -> S = 1; (2) rotated + translated + permuted copy -> same S as identical;
(3) independent random pocket -> low S; (4) mean S non-increasing with coordinate noise.
Run:  .venv/bin/python scripts/v1_orthogonal/test_pocketsim.py   (writes results/v1_orthogonal/toy_tests.tsv/.txt)
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
import pocketsim as ps  # noqa: E402

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
OUT = os.path.join(ROOT, "results", "v1_orthogonal")
TOY_SEED = 0
N_TOY_RES = 18        # typical lining-residue count order of magnitude (toy, not fitted)
TOY_RADIUS = 8.0      # Angstrom
SC_OFFSET = 2.5       # Angstrom
N_REP = 30            # replicate pockets per test
NOISE = [0.0, 0.25, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0]  # Angstrom (per-coordinate Gaussian sd)
RANDOM_MAX_MEDIAN = 0.5  # pass criterion for test 3 (a priori, loose)


def toy_pocket(rng, n=N_TOY_RES):
    v = rng.normal(size=(n, 3)); v /= np.linalg.norm(v, axis=1, keepdims=True)
    ca = v * TOY_RADIUS * rng.random(n)[:, None] ** (1 / 3)
    u = rng.normal(size=(n, 3)); u /= np.linalg.norm(u, axis=1, keepdims=True)
    return {"ca": ca, "sc": ca + SC_OFFSET * u, "t": rng.integers(0, ps.N_TYPES, n)}


def transform(P, rng):
    R = ps.random_rotation(rng); t = rng.normal(scale=20, size=3); perm = rng.permutation(len(P["t"]))
    return {"ca": P["ca"][perm] @ R.T + t, "sc": P["sc"][perm] @ R.T + t, "t": P["t"][perm]}


def noisy(P, sd, rng):
    return {"ca": P["ca"] + rng.normal(scale=sd, size=P["ca"].shape),
            "sc": P["sc"] + rng.normal(scale=sd, size=P["sc"].shape), "t": P["t"]}


def main():
    rng = np.random.default_rng(TOY_SEED)
    rows = []
    for r in range(N_REP):
        A = toy_pocket(rng)
        s_id = ps.all_scores(A, A)
        s_tr = ps.all_scores(A, transform(A, rng))
        s_rd = ps.all_scores(A, toy_pocket(rng))
        # PCA seeds only (no triplet seeds): rotated/permuted copy must still reach 1 (regression test for the
        # PCA-seed handedness bug found on real data)
        n_trip = ps.N_TRIPLET_SEEDS; ps.N_TRIPLET_SEEDS = 0
        rows.append(dict(test="pca_seeds_only_rot_perm", rep=r, score="S_sup", noise=0,
                         S=ps.s_sup(A, transform(A, rng))))
        ps.N_TRIPLET_SEEDS = n_trip
        for k in s_id:
            rows += [dict(test="identical", rep=r, score=k, noise=0, S=s_id[k]),
                     dict(test="rot_trans_perm", rep=r, score=k, noise=0, S=s_tr[k]),
                     dict(test="random", rep=r, score=k, noise=0, S=s_rd[k])]
        for sd in NOISE:
            s_n = ps.all_scores(A, transform(noisy(A, sd, rng), rng))
            for k in s_n:
                rows.append(dict(test="noise", rep=r, score=k, noise=sd, S=s_n[k]))
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, "toy_tests.tsv"), sep="\t", index=False, float_format="%.6f")
    lines, ok_all = [], True
    for k in ["S_sup", "S_pm"]:
        d = df[df.score == k]
        idt = d[d.test == "identical"].S; trp = d[d.test == "rot_trans_perm"].S; rnd = d[d.test == "random"].S
        mono = d[d.test == "noise"].groupby("noise").S.mean()
        checks = {
            "identical == 1": bool(np.allclose(idt, 1.0, atol=1e-6)),
            "rot/trans/perm == identical": bool(np.allclose(trp.to_numpy(), idt.to_numpy(), atol=1e-6)),
            f"random median < {RANDOM_MAX_MEDIAN}": bool(rnd.median() < RANDOM_MAX_MEDIAN),
            "noise: mean S non-increasing": bool((np.diff(mono.to_numpy()) <= 1e-9).all()),
        }
        if k == "S_sup":
            pca = d[d.test == "pca_seeds_only_rot_perm"].S
            checks["PCA seeds only: rot/perm copy == 1"] = bool(np.allclose(pca, 1.0, atol=1e-6))
        ok_all &= all(checks.values())
        lines.append(f"{k}: identical min {idt.min():.6f}; rot/trans/perm min {trp.min():.6f} "
                     f"(max |diff| {np.abs(trp.to_numpy() - idt.to_numpy()).max():.2e}); random median {rnd.median():.3f} "
                     f"[range {rnd.min():.3f}-{rnd.max():.3f}]")
        lines.append(f"{k}: mean S by noise sd (A): " + ", ".join(f"{n:g}:{v:.3f}" for n, v in mono.items()))
        lines += [f"  {'PASS' if v else 'FAIL'}  {c}" for c, v in checks.items()]
    lines.append("ALL PASS" if ok_all else "SOME TESTS FAILED")
    txt = "\n".join([f"V1 toy tests (seed {TOY_SEED}, {N_REP} replicates, {N_TOY_RES} residues/pocket)"] + lines)
    open(os.path.join(OUT, "toy_tests.txt"), "w").write(txt + "\n")
    print(txt)
    return ok_all


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
