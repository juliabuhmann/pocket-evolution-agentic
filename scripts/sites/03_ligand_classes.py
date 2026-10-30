#!/usr/bin/env python
"""Ligand class table from ChEBI ontology + curated anchor rules (DESIGN §2.3).

Status: first attempt; spot-checked on toy entities in tests/test_ligands.py (ATP(4-), NAD(+), Zn(2+), heme b,
chloride, glucose); the full table has not been reviewed by a curator.

Inputs: data/ligand_class_rules.tsv (curated rules; documentation in its header), ChEBI flat files in data/raw/chebi
(fetched by 00_fetch_ligand_refs.sh), UniProt 'Binding site' features of atlas proteins (ligand_id ChEBI ids) and
BioLiP2 ligand CCD codes (mapped to ChEBI via ChEBI's PDBeChem cross-references).

Output data/ligand_classes.tsv: key_type (chebi|ccd), key, name, chebi_id, ligand_class, generic, rule_anchor.
BioLiP pseudo-ligands without a CCD/ChEBI entry: 'dna'/'rna' -> nucleic_acid, 'peptide' -> peptide (own class).
"""
import gzip
import os
import re
import sys
from collections import defaultdict, deque

import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
from common import P, UNIPROT_ANNOT  # noqa: E402

CHEBI = P("data", "raw", "chebi")
RULES = P("data", "ligand_class_rules.tsv")
CCD_OVERRIDES = P("data", "ligand_class_ccd_overrides.tsv")
BIOLIP = P("data", "raw", "biolip", "BioLiP.txt.gz")
OUT = P("data", "ligand_classes.tsv")
REL_IS_A = "is_a"
REL_EQUIV = ("is_conjugate_acid_of", "is_conjugate_base_of", "is_tautomer_of")
PDBECHEM_SOURCE = "PDBeChem"
BIOLIP_PSEUDO = {"dna": "nucleic_acid", "rna": "nucleic_acid", "peptide": "peptide"}  # BioLiP readme, column 05
FALLBACK_CLASS = "other"


class ChebiOntology:
    def __init__(self, root=CHEBI):
        rd = lambda f, **k: pd.read_csv(f"{root}/{f}.tsv.gz", sep="\t", dtype=str, keep_default_na=False, **k)  # noqa
        comp = rd("compounds", usecols=["id", "ascii_name", "chebi_accession"])
        self.name = dict(zip(comp.id.astype(int), comp.ascii_name))
        self.by_name = defaultdict(list)
        for i, n in self.name.items():
            self.by_name[n].append(i)
        sec = rd("secondary_ids")
        self.primary = {int(s): int(c) for c, s in zip(sec.compound_id, sec.secondary_id)}
        rt = rd("relation_type")
        code = dict(zip(rt.id, rt.code))
        rel = rd("relation", usecols=["relation_type_id", "init_id", "final_id"])
        rel["code"] = rel.relation_type_id.map(code)
        self.up = defaultdict(set)     # is_a parents
        self.eq = defaultdict(set)     # conjugate / tautomer (symmetric)
        for c, a, b in zip(rel.code, rel.init_id.astype(int), rel.final_id.astype(int)):
            if c == REL_IS_A:
                self.up[a].add(b)
            elif c in REL_EQUIV:
                self.eq[a].add(b)
                self.eq[b].add(a)
        chem = rd("chemical_data", usecols=["compound_id", "formula"])
        self.formula = dict(zip(chem.compound_id.astype(int), chem.formula))
        src = rd("source", usecols=["id", "name"])
        pdbe = src.loc[src.name == PDBECHEM_SOURCE, "id"].tolist()
        da = rd("database_accession", usecols=["compound_id", "accession_number", "source_id"])
        da = da[da.source_id.isin(pdbe)]
        self.ccd = defaultdict(set)
        for c, acc in zip(da.compound_id.astype(int), da.accession_number):
            self.ccd[acc.upper()].add(self.canon(c))

    def canon(self, i: int) -> int:
        return self.primary.get(i, i)

    def equivalents(self, i: int) -> set:
        i = self.canon(i)
        seen, q = {i}, deque([i])
        while q:
            for j in self.eq[q.popleft()]:
                if j not in seen:
                    seen.add(j)
                    q.append(j)
        return seen

    def ancestors(self, i: int) -> set:
        """Reflexive is_a closure, expanded by conjugate/tautomer equivalence at every level."""
        seen, q = set(), deque(self.equivalents(i))
        seen |= set(q)
        while q:
            k = q.popleft()
            for j in self.up[k] | self.eq[k]:
                if j not in seen:
                    seen.add(j)
                    q.append(j)
        return seen

    def element(self, i: int) -> str | None:
        for j in self.equivalents(i):
            m = re.fullmatch(r"([A-Z][a-z]?)\d*", self.formula.get(j, "") or "")
            if m:
                return m.group(1)
        return None


def load_rules(onto: ChebiOntology, path=RULES) -> pd.DataFrame:
    r = pd.read_csv(path, sep="\t", comment="#")
    ids = []
    for n in r.anchor_ascii_name:
        hits = onto.by_name.get(n, [])
        if len(hits) != 1:
            raise ValueError(f"rule anchor {n!r} resolves to {hits}")
        ids.append(hits[0])
    r["anchor_id"] = ids
    return r.sort_values(["priority", "generic"], ascending=[True, False], kind="stable").reset_index(drop=True)


def classify(onto: ChebiOntology, rules: pd.DataFrame, chebi: int) -> tuple[str, int, str, int]:
    """-> (class, generic, anchor name, rule priority)."""
    anc, eqv = onto.ancestors(chebi), onto.equivalents(chebi)
    for pr, cls, mode, gen, aname, aid in zip(rules.priority, rules["class"], rules["mode"], rules.generic,
                                              rules.anchor_ascii_name, rules.anchor_id):
        if aid in (eqv if mode == "exact" else anc):
            if cls == "metal":
                cls = "metal:FeS" if aname == "iron-sulfur cluster" else f"metal:{onto.element(chebi) or 'unknown'}"
                gen = 1 if cls == "metal:unknown" else gen  # element-unspecific metal: cannot support "same ligand"
            return cls, int(gen), aname, int(pr)
    return FALLBACK_CLASS, 0, "", 99


def uniprot_chebi_ids() -> dict:
    a = pd.read_parquet(UNIPROT_ANNOT, columns=["Binding site"])["Binding site"].dropna()
    out = {}
    for s in a:
        for m in re.finditer(r'/ligand="([^"]*)"; /ligand_id="ChEBI:CHEBI:(\d+)"', s):
            out[int(m.group(2))] = m.group(1)
    return out


def biolip_codes() -> set:
    codes = set()
    with gzip.open(BIOLIP, "rt") as fh:
        for line in fh:
            codes.add(line.split("\t", 5)[4])
    return codes


def main():
    onto = ChebiOntology()
    rules = load_rules(onto)
    rows = []
    for cid, nm in sorted(uniprot_chebi_ids().items()):
        cls, gen, anc, _ = classify(onto, rules, cid)
        rows.append(("chebi", str(cid), nm, onto.canon(cid), cls, gen, anc))
    ovr = pd.read_csv(CCD_OVERRIDES, sep="\t", comment="#").set_index("ccd")
    for code in sorted(biolip_codes()):
        if code in ovr.index:
            o = ovr.loc[code]
            rows.append(("ccd", code, o.ccd_name, -1, o.ligand_class, int(o.generic), "CCD override file"))
            continue
        if code in BIOLIP_PSEUDO:
            rows.append(("ccd", code, code, -1, BIOLIP_PSEUDO[code], 0, "BioLiP pseudo-ligand"))
            continue
        cands = [(classify(onto, rules, c), c) for c in onto.ccd.get(code.upper(), ())]
        if not cands:
            rows.append(("ccd", code, "", -1, FALLBACK_CLASS, 0, "no ChEBI xref"))
            continue
        (cls, gen, anc, _), c = min(cands, key=lambda x: (x[0][3], x[1]))  # best-priority mapping
        rows.append(("ccd", code, onto.name.get(c, ""), c, cls, gen, anc))
    df = pd.DataFrame(rows, columns=["key_type", "key", "name", "chebi_id", "ligand_class", "generic", "rule_anchor"])
    df.to_csv(OUT, sep="\t", index=False)
    print(df.groupby(["key_type", "ligand_class"]).size().unstack(0).fillna(0).astype(int).to_string())


if __name__ == "__main__":
    main()
