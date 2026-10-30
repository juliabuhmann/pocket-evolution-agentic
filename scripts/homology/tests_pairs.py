"""Toy tests for pairs.py with hand-computed answers. Run: python scripts/homology/tests_pairs.py"""
import os
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
from pairs import HomologyIndex, shared_any, CSR  # noqa: E402


def toy():
    df = pd.DataFrame({
        "accession": ["P1", "P2", "P3", "P4", "P5"],
        "panther": [["PTHR1"], ["PTHR1", "PTHR2"], [], ["PTHR2"], ["PTHR9"]],
        "eggnog_cog": [["COG1"], [], ["COG1"], [], []],
        "pfam_clan_or_fam": [["CL1", "PF9"], ["PF9"], ["CL2"], [], ["CL1"]],
        "supfam": [[], [], [], [], []],
        "afdb_cluster": [["R1"], ["R7", "R1"], None, [], "R5"],
    })
    hx = HomologyIndex.from_frame(df, foldseek_accessions=["P1", "P2", "P3", "P5"])
    i = hx.encode(["P3", "P4"])
    hx.set_foldseek(i[:1], i[1:])  # one hit P3-P4 (stored symmetric)
    return hx


def test_flags():
    hx = toy()
    A = ["P1", "P1", "P2", "P3", "P1", "P4", "PX", "P1"]
    B = ["P2", "P3", "P4", "P4", "P5", "P3", "P1", "P1"]
    f = hx.pair_flags(A, B,
                      cath_sf_a=["3.40.50.300", None, "3.40.50.300", "1.10.10.10", "", None, None, None],
                      cath_sf_b=["3.40.50.300", "3.40.50.300", "3.40.50.720", "1.10.10.11", "", None, None, None],
                      chunk=3)
    exp = {
        "shared_panther":       [1, 0, 1, 0, 0, 0, 0, 1],
        "shared_cog":           [0, 1, 0, 0, 0, 0, 0, 1],
        "shared_pfam_clan":     [1, 0, 0, 0, 1, 0, 0, 1],
        "shared_supfam":        [0, 0, 0, 0, 0, 0, 0, 0],
        "same_afdb_cluster":    [1, 0, 0, 0, 0, 0, 0, 1],
        "foldseek_hit":         [0, 0, 0, 1, 0, 1, 0, 0],
        "both_pfam":            [1, 1, 0, 0, 1, 0, 0, 1],
        "both_in_foldseek":     [1, 1, 0, 0, 1, 0, 0, 1],
        "shared_cath_sf":       [1, 0, 0, 0, 0, 0, 0, 0],
        "shared_cath_topology": [1, 0, 1, 1, 0, 0, 0, 0],
    }
    for k, v in exp.items():
        got = f[k].astype(int).tolist()
        assert got == v, (k, got, v)
    print("test_flags OK")


def test_random_vs_bruteforce(n_prot=2000, n_pairs=200_000, seed=0):
    rng = np.random.default_rng(seed)
    lists = [list(rng.choice(50, size=rng.integers(0, 6), replace=False)) for _ in range(n_prot)]
    csr = CSR.from_lists(lists)
    a = rng.integers(0, n_prot, n_pairs)
    b = rng.integers(0, n_prot, n_pairs)
    got = shared_any(csr, a, b)
    sets = [set(x) for x in lists]
    exp = np.array([bool(sets[x] & sets[y]) for x, y in zip(a, b)])
    assert (got == exp).all()
    print(f"test_random_vs_bruteforce OK ({exp.mean():.3f} positive)")


def bench(n_prot=450_000, n_pairs=10_000_000, seed=0):
    rng = np.random.default_rng(seed)
    df = pd.DataFrame({"accession": [f"A{i}" for i in range(n_prot)]})
    for c in ["panther", "eggnog_cog", "pfam_clan_or_fam", "supfam", "gene3d", "ecod_h_good"]:
        df[c] = [list(map(str, rng.choice(20000, size=rng.integers(0, 4), replace=False))) for _ in range(n_prot)]
    df["afdb_cluster"] = [[str(x)] for x in rng.integers(0, 90000, n_prot)]
    hx = HomologyIndex.from_frame(df)
    hx.set_foldseek(rng.integers(0, n_prot, 5_000_000), rng.integers(0, n_prot, 5_000_000))
    a = rng.integers(0, n_prot, n_pairs)
    b = rng.integers(0, n_prot, n_pairs)
    t = time.time()
    hx.pair_flags(a, b)
    dt = time.time() - t
    print(f"bench: {n_pairs:.0e} pairs in {dt:.1f} s -> ~{dt * 10:.0f} s per 1e8 pairs (int-coded input)")


if __name__ == "__main__":
    test_flags()
    test_random_vs_bruteforce()
    if "--bench" in sys.argv:
        bench()
