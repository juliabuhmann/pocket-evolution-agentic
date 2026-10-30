"""Toy tests with known answers: UniProt binding-feature parsing, evidence tiers, site-ligand assignment,
ChEBI class rules on well-known entities (needs data/raw/chebi; ~1 min).
Run: .venv/bin/python scripts/sites/tests/test_ligands.py"""
from _load import load

sl = load("05_site_ligands.py")

FIELD = ('BINDING 10..12; /ligand="ATP"; /ligand_id="ChEBI:CHEBI:30616"; /evidence="ECO:0000269|PubMed:1, '
         'ECO:0007744|PDB:1ABC"; BINDING 40; /ligand="ATP"; /ligand_id="ChEBI:CHEBI:30616"; /evidence="ECO:0000255"; '
         'BINDING 50; /ligand="Zn(2+)"; /ligand_id="ChEBI:CHEBI:29105"; /ligand_label="1"; /evidence="ECO:0000250"; '
         'BINDING 52; /ligand="Zn(2+)"; /ligand_id="ChEBI:CHEBI:29105"; /ligand_label="1"; /evidence="ECO:0000250"; '
         'BINDING 60; /ligand="Zn(2+)"; /ligand_id="ChEBI:CHEBI:29105"; /ligand_label="2"; /evidence="ECO:0000250"; '
         'BINDING 55; /ligand="Zn(2+)"; /ligand_id="ChEBI:CHEBI:29105"; /ligand_label="1"; /note="in other chain"; '
         '/evidence="ECO:0000269"; BINDING 70..71; /ligand="substrate"; /evidence="ECO:0000255"; '
         'BINDING 80; /ligand="heme"; /ligand_id="ChEBI:CHEBI:30413"; /ligand_part="Fe"; '
         '/ligand_part_id="ChEBI:CHEBI:18248"; /evidence="ECO:0000269|PubMed:2"; BINDING ?; /ligand="Mg(2+)"; '
         '/ligand_id="ChEBI:CHEBI:18420"')


def test_parse_binding():
    f = sl.parse_binding(FIELD)
    assert [x["chebi"] for x in f] == ["30616", "30616", "29105", "29105", "29105", "29105", "30413", "18420"]
    assert f[0]["positions"] == [10, 11, 12] and f[0]["experimental"] and not f[1]["experimental"]
    assert f[5]["other_chain"] and f[5]["label"] == "1"
    assert f[6]["chebi"] == "30413"     # ligand, not ligand_part
    assert f[7]["positions"] == []      # uncertain position


def test_instances_and_assignment():
    inst = sl.uniprot_instances(sl.parse_binding(FIELD))
    assert inst[("30616", "")]["exp"] == {10, 11, 12} and inst[("30616", "")]["all"] == {10, 11, 12, 40}
    assert inst[("29105", "1")]["all"] == {50, 52}   # 'in other chain' residue 55 dropped
    hits = sl.assign({10, 11, 12, 40, 50, 52, 55, 60}, inst, 3)
    assert hits == {("30616", ""): ("experimental", 3)}      # Zn label 1 has only 2 residues, label 2 one
    hits = sl.assign({11, 12, 40}, inst, 3)
    assert hits == {("30616", ""): ("inferred", 3)}           # 2 experimental + 1 inferred -> inferred tier


def test_align_map():
    # dst has 3 residues inserted after position 4 and a substitution at src position 8 (H -> W)
    src, dst = "MKTAYIAHQRLE", "MKTAGGGYIAWQRLE"
    m = sl.align_map(src, dst)
    assert m[1] == 1 and m[4] == 4 and m[5] == 8 and m[12] == 15 and 8 not in m


def test_positions():
    assert sl.parse_positions("5..7") == [5, 6, 7] and sl.parse_positions("<1..5") == []


def test_chebi_classes():
    lc = load("03_ligand_classes.py")
    o = lc.ChebiOntology()
    r = lc.load_rules(o)
    expect = {30616: "adenine_nucleotide",   # ATP(4-)
              57540: "NAD(P)",               # NAD(+)
              29105: "metal:Zn", 18420: "metal:Mg",
              60344: "heme",                 # heme b
              17996: "generic_ion",          # chloride
              4167: "carbohydrate",          # D-glucopyranose
              57287: "CoA", 58210: "FAD/FMN", 59789: "SAM/SAH", 597326: "PLP", 58937: "ThDP",
              37565: "other_nucleotide"}     # GTP
    got = {k: lc.classify(o, r, k)[0] for k in expect}
    assert got == expect, {k: (v, expect[k]) for k, v in got.items() if v != expect[k]}
    assert lc.classify(o, r, 29101)[:2] == ("metal:Na", 1)  # Na+ flagged generic


if __name__ == "__main__":
    for k, f in list(globals().items()):
        if k.startswith("test_"):
            f()
            print("ok", k)
