#!/usr/bin/env python
"""Toy tests for build_orthology_tables.py + orthology.py on the Ancestra example (repos/ancestra-mvp-ai/example).

Run: .venv/bin/python scripts/orthology/tests/test_tables.py
Checks:
  1. the ortholog pairs written equal Ancestra's own pairs.tsv (QfO flattening);
  2. the HOG-at-LCA-level rule (OrthologyIndex.is_ortholog) over ALL protein pairs reproduces the same set;
  3. relation codes are a partition consistent with root families;
  4. the PREREG item-9 sampler: <= cap per family/class, exact class totals recovered by the weights,
     same output for the same seed, and n_class_in_family equals enumeration on families under the cap.
"""
import os
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from common import ANCESTRA_EXAMPLE, ROOT  # noqa: E402
from orthology import (REL_DIFF_FAMILY, REL_ORTH, REL_PARA_BETWEEN, REL_PARA_SAME, OrthologyIndex,  # noqa: E402
                       family_class_counts, sample_family_pairs)


def main():
    out = tempfile.mkdtemp(prefix="orth_test_")
    subprocess.run([sys.executable, os.path.join(os.path.dirname(HERE), "build_orthology_tables.py"),
                    "--run", ANCESTRA_EXAMPLE, "--out", out], check=True, capture_output=True)
    import json
    chk = json.load(open(os.path.join(out, "orthology_tables_checks.json")))
    assert chk["pair_set_equal_to_pairs_tsv"], chk
    print("[ok] 1 ortholog pairs == Ancestra pairs.tsv", chk["n_ortholog_pairs"])

    O = OrthologyIndex.load(out)
    n = len(O.acc)
    i, j = np.triu_indices(n, 1)
    orth = O.is_ortholog(i, j)
    ref = pd.read_csv(os.path.join(ANCESTRA_EXAMPLE, "pairs.tsv"), sep="\t", comment="#", names=["a", "b", "l"])
    ra, rb = O.index_of(ref.a), O.index_of(ref.b)
    refkey = set(zip(np.minimum(ra, rb).tolist(), np.maximum(ra, rb).tolist()))
    mine = set(zip(i[orth].tolist(), j[orth].tolist()))
    assert mine == refkey, (len(mine), len(refkey), len(mine - refkey), len(refkey - mine))
    print("[ok] 2 HOG-at-LCA-level rule reproduces pairs.tsv over all", len(i), "pairs")

    rel = O.relation(i, j)
    fam_same = O.family[i] == O.family[j]
    assert (fam_same[rel == REL_ORTH]).all(), "ortholog across root families"
    assert ((rel == REL_DIFF_FAMILY) == ~fam_same).all()
    assert (O.sp[i][rel == REL_PARA_SAME] == O.sp[j][rel == REL_PARA_SAME]).all()
    print("[ok] 3 relation partition:", {k: int((rel == v).sum()) for k, v in
                                          [("orth", REL_ORTH), ("para_same", REL_PARA_SAME),
                                           ("para_between", REL_PARA_BETWEEN), ("diff_fam", REL_DIFF_FAMILY)]})

    for cls, code in [("ortholog", REL_ORTH), ("paralog_same_species", REL_PARA_SAME),
                      ("paralog_between_species", REL_PARA_BETWEEN)]:
        cap = 5  # small cap so that capping is exercised on the toy data
        df = sample_family_pairs(O, cls, cap=cap, seed=0)
        df2 = sample_family_pairs(O, cls, cap=cap, seed=0)
        assert df.equals(df2), "sampler not deterministic"
        assert (df.groupby("family").size() <= cap).all()
        assert (O.relation(df.idx_a.to_numpy(), df.idx_b.to_numpy()) == code).all()
        total = int((rel == code).sum())
        est = df.groupby("family").weight.sum().sum()
        assert abs(est - total) < 1e-6, (cls, est, total)
        f0 = df.family.iloc[0]
        m = np.where(O.family == f0)[0]
        assert family_class_counts(O, m)[cls] == df[df.family == f0].n_class_in_family.iloc[0]
        print(f"[ok] 4 sampler {cls}: {len(df)} sampled, weights recover total {total}")
    # rejection-sampling branch (large families): force it by lowering the enumeration limit
    import orthology
    orthology.ENUMERATE_MAX_PAIRS = 3
    for cls, code in [("paralog_same_species", REL_PARA_SAME), ("paralog_between_species", REL_PARA_BETWEEN)]:
        df = sample_family_pairs(O, cls, cap=5, seed=0)
        assert (O.relation(df.idx_a.to_numpy(), df.idx_b.to_numpy()) == code).all()
        assert not df.duplicated(["idx_a", "idx_b"]).any() and (df.groupby("family").size() <= 5).all()
        if cls == "paralog_same_species":
            assert abs(df.groupby("family").weight.sum().sum() - int((rel == code).sum())) < 1e-6
        print(f"[ok] 5 rejection sampler {cls}: {len(df)} pairs, weighted total "
              f"{df.groupby('family').weight.sum().sum():.0f} vs exact {int((rel == code).sum())}")
    print("ALL TABLE TESTS PASSED")


if __name__ == "__main__":
    main()
