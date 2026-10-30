#!/usr/bin/env python
"""Toy tests for classify.py with hand-built answers (no project data needed except Pfam-A.clans.tsv.gz for the
trap-pair builder).

Run: .venv/bin/python scripts/orthology/tests/test_classify.py

Toy world: species tree (('hs','mm')Mammalia,'dm')root. Protein roles are described next to each row below.
"""
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import classify  # noqa: E402
from classify import C, Classifier, names, trap_pairs, trap_qc  # noqa: E402
from common import P  # noqa: E402
from orthology import OrthologyIndex  # noqa: E402

# accession, species, family, HOG@root, HOG@Mammalia, role
PROT = [
    ("P1", "hs", 0, "H0", "H0.1", "query"),
    ("P2", "mm", 0, "H0", "H0.1", "1:1 ortholog of P1 (Mammalia)"),
    ("P3", "dm", 0, "H0", None, "ortholog of P1 at root"),
    ("P4", "hs", 0, "H9", None, "same-family, other root HOG: paralog of P1 (same species), of P2 (between)"),
    ("P5", "hs", 1, None, None, "shares PANTHER with P1 -> remote homolog"),
    ("P6", "dm", 2, None, None, "PLANTED DEEP HOMOLOG: no shared label, Foldseek E=1e-5 with P1"),
    ("P7", "dm", 3, None, None, "pocket domain same CATH topology as P1 (different superfamily) -> same fold"),
    ("P8", "mm", 4, None, None, "annotated, in Foldseek, nothing shared -> unrelated"),
    ("P9", "mm", 5, None, None, "no UniProt annotation row -> undetermined (item 16)"),
    ("P10", "dm", 6, None, None, "annotation row but no Pfam/CATH -> undetermined"),
    ("P11", "hs", 7, None, None, "not in Foldseek all-vs-all -> undetermined unless pair checked (item 6)"),
    ("P13", "mm", 8, None, None, "protein kinase (trap)"),
    ("P14", "dm", 9, None, None, "ATP-grasp (trap)"),
    ("P15", "dm", 10, None, None, "shares PANTHER with P5 only (trap: PANTHER-shared)"),
]
LABELS = {  # accession: (panther, pfam, pfam_clan_or_fam, gene3d)
    "P1": (["PTHR1"], ["PF00001"], ["CL9001"], []),
    "P2": (["PTHR1"], ["PF00001"], ["CL9001"], []),
    "P3": (["PTHR1"], ["PF00001"], ["CL9001"], []),
    "P4": (["PTHR1"], ["PF00001"], ["CL9001"], []),
    "P5": (["PTHR1", "PTHR5"], ["PF00005"], ["PF00005"], []),
    "P6": ([], ["PF00006"], ["PF00006"], []),
    "P7": ([], [], [], ["3.40.50.999"]),
    "P8": (["PTHR8"], ["PF00008"], ["PF00008"], []),
    "P10": ([], [], [], []),
    "P11": ([], ["PF00011"], ["PF00011"], []),
    "P13": ([], ["PF00069"], ["CL0016"], []),
    "P14": ([], ["PF02222"], ["CL0179"], []),
    "P15": (["PTHR5"], ["PF00015"], ["PF00015"], []),
}
NOT_IN_FOLDSEEK = {"P11"}
SITES = [  # site_id, accession, pocket-domain CATH superfamily
    (0, "P1", "3.40.50.300"), (1, "P1", None), (2, "P2", "3.40.50.300"), (3, "P3", None), (4, "P4", None),
    (5, "P5", None), (6, "P6", None), (7, "P7", "3.40.50.720"), (8, "P8", "1.10.10.10"), (9, "P9", None),
    (10, "P10", None), (11, "P11", None), (12, "P12_not_in_ancestra", None),
]


def toy_classifier():
    ht = pd.DataFrame([dict(accession=a, gid=i, species=s, taxid=i, root_family=f, root_family_size=0,
                            root_hog=r, **{"hog__root": r, "hog__Mammalia": m})
                       for i, (a, s, f, r, m, _) in enumerate(PROT)])
    lv = pd.DataFrame(dict(node=[0, 1, 2, 3, 4], name=["root", "Mammalia", "hs", "mm", "dm"],
                           is_leaf=[False, False, True, True, True],
                           hog_column=["hog__root", "hog__Mammalia", None, None, None]))
    spl = pd.DataFrame(dict(species_a=["dm", "dm", "hs"], species_b=["hs", "mm", "mm"], lca_node=[0, 0, 1]))
    O = OrthologyIndex.from_frames(ht, lv, spl)
    lab = pd.DataFrame([dict(accession=a, panther=v[0], pfam=v[1], pfam_clan_or_fam=v[2], gene3d=v[3],
                             has_uniprot_annot=True) for a, v in LABELS.items()])
    infs = [a for a, *_ in PROT if a not in NOT_IN_FOLDSEEK]
    sites = pd.DataFrame(SITES, columns=["site_id", "accession", "pocket_cath_sf"])
    return Classifier(O, lab, sites, in_foldseek=infs), lab


def main():
    clf, lab = toy_classifier()
    infs = [a for a, *_ in PROT if a not in NOT_IN_FOLDSEEK]
    sa = np.array([0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0])
    sb = np.array([1, 2, 3, 4, 4, 5, 6, 7, 8, 9, 10, 11, 12, 8])
    fe = np.full(len(sa), np.nan); fe[6] = 1e-5            # planted deep homolog P1-P6
    tm = np.full(len(sa), np.nan); tm[13] = 0.6            # item 14: pocket TM >= 0.5 for one P1-P8 pair
    expect = ["same_protein", "ortholog", "ortholog", "paralog_same_species", "paralog_between_species",
              "remote_homolog", "remote_homolog", "same_fold_unclear", "unrelated", "undetermined", "undetermined",
              "undetermined", "undetermined", "same_fold_unclear"]
    got = names(clf.classify_sites(sa, sb, foldseek_evalue=fe, tm_pocket=tm))
    for k, (g, e) in enumerate(zip(got, expect)):
        assert g == e, f"pair {k} sites {sa[k]}-{sb[k]}: got {g}, expected {e}"
    print("[ok] toy site pairs:", dict(zip([f"{sa[k]}-{sb[k]}" for k in range(len(sa))], got)))

    # planted deep homolog must NOT be unrelated, also when every label layer is hidden
    hide_all = tuple(classify.HOMOLOGY_LAYERS + classify.SCALAR_LAYERS)
    g = clf.classify_sites([0], [6], foldseek_evalue=[1e-5], hide_layers=hide_all)
    assert names(g)[0] == "remote_homolog"
    g = clf.classify_sites([0], [6], foldseek_evalue=[np.nan])
    assert names(g)[0] == "unrelated"  # control: without the Foldseek hit there is no evidence left
    g = clf.classify_sites([0], [6], foldseek_evalue=[2e-3])  # E above FOLDSEEK_EVALUE -> not a hit
    assert names(g)[0] == "unrelated"
    print("[ok] planted deep homolog -> remote_homolog (unrelated only when its Foldseek hit is removed)")

    # item 6 fallback: pair-level exhaustive Foldseek check makes P11 eligible
    g = clf.classify_sites([0, 0], [11, 11], foldseek_checked=[False, True])
    assert list(names(g)) == ["undetermined", "unrelated"]
    print("[ok] item 6: not-in-all-vs-all -> undetermined; pairwise-checked -> unrelated")

    # symmetry and order invariance
    g1 = clf.classify_sites(sa, sb, foldseek_evalue=fe, tm_pocket=tm)
    g2 = clf.classify_sites(sb, sa, foldseek_evalue=fe, tm_pocket=tm)
    assert (g1 == g2).all()
    perm = np.random.default_rng(0).permutation(len(sa))
    g3 = clf.classify_sites(sa[perm], sb[perm], foldseek_evalue=fe[perm], tm_pocket=tm[perm])
    assert (g3 == g1[perm]).all()
    print("[ok] symmetric and permutation invariant")

    # vectorised scale smoke test (1e6 random site pairs)
    rng = np.random.default_rng(0)
    big_a, big_b = rng.integers(0, len(SITES), 1_000_000), rng.integers(0, len(SITES), 1_000_000)
    gb = clf.classify_sites(big_a, big_b)
    ref = clf.classify_sites(np.repeat(np.arange(len(SITES)), len(SITES)), np.tile(np.arange(len(SITES)), len(SITES)))
    assert (gb == ref.reshape(len(SITES), len(SITES))[big_a, big_b]).all()
    print("[ok] 1e6-pair vectorised run consistent with the per-pair table")

    # item 5
    eq = clf.remote_site_equivalent([0, 0, 0], [2, 7, 8], mapped_jaccard=[np.nan, 0.1, 0.35])
    assert list(eq) == [True, False, True]
    print("[ok] item 5 remote site equivalence")

    # item 13 trap QC
    traps = trap_pairs(clf, lab, P("data", "raw", "pfam", "Pfam-A.clans.tsv.gz"), seed=0, max_pairs=10)
    assert set(traps.trap_set) == {"PKinase_vs_ATP-grasp", "panther_shared"}, traps.trap_set.unique()
    q = trap_qc(clf, traps).set_index(["trap_set", "condition"])
    print(q[["n", "frac_unrelated"]])
    assert q.loc[("panther_shared", "all_layers"), "frac_unrelated"] == 0.0
    assert q.loc[("panther_shared", "hide_panther"), "frac_unrelated"] == 1.0  # leak measured when hidden
    assert q.loc[("PKinase_vs_ATP-grasp", "all_layers"), "frac_unrelated"] == 1.0  # toy has no Foldseek evidence
    print("[ok] item 13 trap QC computes the leakage fraction")
    # site_domains.parquet style labels: T-level label matches topology only; placeholders never match
    sd = pd.DataFrame(dict(site_id=[0, 1, 2, 3], accession=["P1", "P7", "P8", "P13"],
                           pocket_cath=["3.40.50.300", "3.40.50", "multi/none", "multi/none"]))
    clf3 = Classifier(clf.O, lab, sd, in_foldseek=infs)
    g = names(clf3.classify_sites([0, 2], [1, 3]))
    assert list(g) == ["same_fold_unclear", "unrelated"], g
    print("[ok] pocket_cath T-level label -> same fold only; 'multi/none' never matches")
    # same answers when label sharing + Foldseek come from scripts/homology/pairs.HomologyIndex
    import importlib.util
    spec = importlib.util.spec_from_file_location("homology_pairs", P("scripts", "homology", "pairs.py"))
    hp = importlib.util.module_from_spec(spec)
    sys.modules["homology_pairs"] = hp
    spec.loader.exec_module(hp)
    hx = hp.HomologyIndex.from_frame(lab, foldseek_accessions=infs)
    hx.set_foldseek(hx.encode(["P1"]), hx.encode(["P6"]))  # planted deep homolog as an all-vs-all hit
    clf2 = Classifier(clf.O, lab, pd.DataFrame(SITES, columns=["site_id", "accession", "pocket_cath_sf"]), hx=hx)
    got2 = names(clf2.classify_sites(sa, sb, tm_pocket=tm))  # no pair-level E-values passed
    assert list(got2) == expect, list(zip(got2, expect))
    assert names(clf2.classify_sites([0], [6], hide_layers=("foldseek",)))[0] == "unrelated"
    print("[ok] HomologyIndex path gives identical classes; planted all-vs-all hit -> remote_homolog")
    print("ALL CLASSIFIER TESTS PASSED")


if __name__ == "__main__":
    main()
