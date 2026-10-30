"""Toy tests with known answers: pocket merging, fragment offsets, pocket-domain assignment.
Run: .venv/bin/python -m pytest scripts/sites/tests/test_sites.py  (or python scripts/sites/tests/test_sites.py)"""
import numpy as np
import pandas as pd

from _load import load

bs = load("02_build_sites.py")
pdm = load("04_pocket_domains.py")
common = load("common.py")


def _meta(rows):
    m = pd.DataFrame(rows, columns=["pocket_id", "accession", "fragment", "burrow_score", "residues"])
    m["taxid"], m["volume_A3"], m["site_volume_A3"], m["plddt_mean"] = 1, 10.0, 100.0, 90.0
    m["row"] = np.arange(len(m)) + 1000
    return m


def test_jaccard_threshold_and_single_linkage():
    # p0-p1 J = 3/5 = 0.6 (merge); p1-p2 J = 3/5 (merge) -> chain p0-p1-p2 even though J(p0,p2) = 1/7 < 0.5
    # p3 disjoint -> own site; exact boundary J = 0.5 (p4,p5: 2/4) must merge (>=)
    m = _meta([("a0", "X", 1, 0.1, "A:1 A:2 A:3 A:4"),
               ("a1", "X", 1, 0.9, "A:2 A:3 A:4 A:5"),
               ("a2", "X", 1, 0.2, "A:3 A:4 A:5 A:6"),
               ("a3", "X", 1, 0.5, "A:50 A:51"),
               ("b0", "Y", 1, 0.3, "A:1 A:2 A:3"),
               ("b1", "Y", 1, 0.4, "A:2 A:3 A:4")])
    s = bs.build_sites(m, {}, 0.5).set_index("site_id")
    assert len(s) == 3, s
    x1 = s.loc["X_S1"]
    assert sorted(x1.member_rows) == [1000, 1001, 1002] and x1.rep_row == 1001 and x1.residues == [1, 2, 3, 4, 5, 6]
    assert s.loc["X_S2"].residues == [50, 51] and s.loc["X_S2"].n_members == 1
    assert sorted(s.loc["Y_S1"].member_rows) == [1004, 1005]   # J = 2/4 = 0.5 -> merged


def test_threshold_respected():
    m = _meta([("a0", "X", 1, 0.1, "A:1 A:2 A:3"), ("a1", "X", 1, 0.2, "A:3 A:4 A:5")])  # J = 1/5
    assert len(bs.build_sites(m, {}, 0.5)) == 2
    assert len(bs.build_sites(m, {}, 0.2)) == 1


def test_fragment_offsets_merge_across_fragments():
    # fragment 2 starts at UniProt 201 -> model residue 1 = UniProt 201 (offset 200). The same physical pocket seen in
    # F1 (UniProt 250-253) and F2 (model 50-53) must merge; an F2 pocket at model 300 maps to UniProt 500.
    m = _meta([("f1", "Z", 1, 0.5, "A:250 A:251 A:252 A:253"),
               ("f2a", "Z", 2, 0.6, "A:50 A:51 A:52 A:53"),
               ("f2b", "Z", 2, 0.1, "A:300 A:301")])
    s = bs.build_sites(m, {("Z", 1): 0, ("Z", 2): 200}, 0.5).set_index("site_id")
    assert len(s) == 2
    assert s.loc["Z_S1"].residues == [250, 251, 252, 253] and s.loc["Z_S1"].fragments == [1, 2]
    assert s.loc["Z_S2"].residues == [500, 501]


def test_missing_offset_raises():
    m = _meta([("f2", "Z", 2, 0.6, "A:5 A:6")])
    try:
        bs.build_sites(m, {}, 0.5)
    except KeyError:
        return
    raise AssertionError("missing fragment offset must raise")


def test_offset_of_struct_ref_seq():
    ref = {"db_align_beg": 401, "auth_align_beg": 1}  # AF-A0A087WUL8-F3: model 1 = UniProt 401
    assert common.offset_of(ref) == 400


def test_pocket_domain():
    doms = [("D1", [(1, 100)]), ("D2", [(101, 150), (180, 200)])]
    assert pdm.assign_domain([10, 20, 30, 120], doms, 0.5) == ("D1", 0.75)
    assert pdm.assign_domain([10, 120, 190, 300], doms, 0.5) == ("D2", 0.5)    # discontinuous domain, boundary 0.5
    assert pdm.assign_domain([10, 120, 300, 301], doms, 0.5)[0] is None        # 1/4 each -> multi/none
    assert pdm.assign_domain([5], [], 0.5)[0] is None
    assert pdm.domain_seq("ABCDEFGHIJ", "2-3_6-7") == "BCFG"


def test_prereg_params():
    p = common.prereg_params()
    assert p["SITE_MERGE_JACCARD"] == 0.5 and p["LIGAND_MIN_RESIDUES"] == 3 and p["POCKET_DOMAIN_MIN_FRAC"] == 0.5


if __name__ == "__main__":
    for k, f in list(globals().items()):
        if k.startswith("test_"):
            f()
            print("ok", k)
