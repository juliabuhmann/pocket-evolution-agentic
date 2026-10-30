#!/usr/bin/env python
"""Ligand labels and catalytic-residue flags per site (DESIGN §2.3).

Status: first attempt; parsing and assignment logic tested on toy inputs (tests/test_ligands.py); not otherwise
validated.

Sources (all positions brought to UniProt numbering of the AFDB v6 sequence, which equals the Ancestra FASTA):
 1. UniProt 'Binding site' features with a ChEBI ligand_id (data/derived/uniprot_annot_atlas.parquet). A ligand
    instance = (ChEBI id, ligand_label). Features with /note="in other chain" are dropped (monomer models).
    Evidence tier per residue: experimental if any ECO code in EXPERIMENTAL_ECO, else inferred.
    UniProt feature positions refer to the current UniProt sequence (release in data/raw/uniprot/RELEASE.txt); where
    that differs from the AFDB v6 sequence, positions are transferred by global alignment and kept only if the
    aligned residues are identical (align_map).
 2. BioLiP2 binding sites (experimental by construction), receptor residues in PDB author numbering mapped to UniProt
    by SIFTS pdb_chain_uniprot segments (integer, equal-length segments only); residues whose one-letter code differs
    from the v6 sequence are dropped. Ligands in BioLiP's own artifact list (data/raw/biolip/ligand_list_artifacts.tsv)
    are excluded.
 3. M-CSA catalytic residues (entries.json residue_sequences, UniProt numbering) and UniProt 'Active site' positions:
    flags only.
A site carries ligand L at tier T if >= LIGAND_MIN_RESIDUES (PREREG.md) of its lining residues are annotated for one
instance of L with tier-T evidence (experimental residues also count towards inferred).

Outputs:
  data/derived/site_ligands.parquet  long: site_id, accession, source, ligand_key, ligand_name, ligand_class, generic,
                                     tier, n_res_in_site, n_instances
  data/derived/site_labels.parquet   per site: site_id, accession, uniprot_seq_ok, lig_classes_exp, lig_classes_inf
                                     (non-generic classes, sorted lists), has_generic_only, n_mcsa_res, has_mcsa,
                                     n_act_site_res, has_act_site
  data/derived/ligand_mapping_audit.tsv  counters (BioLiP residues mapped / letter mismatches, etc.)
"""
import gzip
import json
import os
import re
import sys
from collections import Counter, defaultdict

import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
from common import (DERIVED, P, UNIPROT_ANNOT, UNIPROT_FASTA_GLOB, V6_FASTA_GLOB, prereg_params,  # noqa: E402
                    read_fasta_glob)

LIGAND_MIN_RESIDUES = prereg_params()["LIGAND_MIN_RESIDUES"]
# ECO codes treated as experimental (DESIGN §2.3): ECO:0000269 experimental evidence used in manual assertion,
# ECO:0007744 combinatorial computational and experimental evidence (UniProt: PDB-derived binding sites).
EXPERIMENTAL_ECO = {"ECO:0000269", "ECO:0007744"}
OTHER_CHAIN_NOTE = "in other chain"
# Gap penalties for re-aligning sequence versions (common BLAST-style defaults for BLOSUM62: open 11, extend 1)
ALIGN_GAP_OPEN, ALIGN_GAP_EXTEND = 11, 1
BIOLIP = P("data", "raw", "biolip", "BioLiP.txt.gz")
BIOLIP_ARTIFACTS = P("data", "raw", "biolip", "ligand_list_artifacts.tsv")
SIFTS = P("data", "raw", "sifts", "pdb_chain_uniprot.tsv.gz")
MCSA = P("data", "raw", "mcsa", "entries.json")
LIGAND_CLASSES = P("data", "ligand_classes.tsv")
AA3 = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H",
       "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
       "Tyr": "Y", "Val": "V"}  # IUPAC-IUB three-letter codes (standard 20)

_FEAT = re.compile(r"BINDING\s+([^;]+);(.*?)(?=;\s*BINDING\s|$)", re.S)
_Q = lambda k, s: (re.search(rf'/{k}="([^"]*)"', s) or [None, None])[1]  # noqa: E731


def parse_positions(loc: str) -> list[int]:
    """'90..94' -> [90..94]; '102' -> [102]; uncertain ('?', '<', '>') -> []."""
    loc = loc.strip()
    if any(c in loc for c in "?<>:"):
        return []
    if ".." in loc:
        a, b = loc.split("..")
        return list(range(int(a), int(b) + 1))
    return [int(loc)]


def parse_binding(field: str) -> list[dict]:
    """UniProt 'Binding site' column -> one dict per feature with a ChEBI ligand id."""
    out = []
    for m in _FEAT.finditer(field):
        quals = m.group(2)
        lid = _Q("ligand_id", quals)
        if not lid or not lid.startswith("ChEBI:CHEBI:"):
            continue
        note = _Q("note", quals) or ""
        eco = set(re.findall(r"ECO:\d{7}", _Q("evidence", quals) or ""))
        out.append({"positions": parse_positions(m.group(1)), "chebi": lid.split(":")[-1],
                    "ligand": _Q("ligand", quals), "label": _Q("ligand_label", quals) or "",
                    "experimental": bool(eco & EXPERIMENTAL_ECO), "other_chain": OTHER_CHAIN_NOTE in note})
    return out


def uniprot_instances(feats: list[dict]) -> dict:
    """-> {(chebi, label): {'name', 'exp': set(pos), 'all': set(pos)}}"""
    inst = {}
    for f in feats:
        if f["other_chain"]:
            continue
        d = inst.setdefault((f["chebi"], f["label"]), {"name": f["ligand"], "exp": set(), "all": set()})
        d["all"].update(f["positions"])
        if f["experimental"]:
            d["exp"].update(f["positions"])
    return inst


def assign(site_res: set, inst_res: dict, min_res: int) -> dict:
    """inst_res: {instance_key: {'exp': set, 'all': set}} -> {instance_key: (tier, n_res_in_site)} for hits."""
    hits = {}
    for k, d in inst_res.items():
        ne, na = len(site_res & d["exp"]), len(site_res & d["all"])
        if ne >= min_res:
            hits[k] = ("experimental", ne)
        elif na >= min_res:
            hits[k] = ("inferred", na)
    return hits


def align_map(src: str, dst: str) -> dict:
    """Global alignment (parasail NW, BLOSUM62, gap open/extend ALIGN_GAP_OPEN/ALIGN_GAP_EXTEND) of two versions of
    one protein sequence -> {src position: dst position} for aligned positions with identical residues (1-based)."""
    import parasail
    r = parasail.nw_trace_striped_32(src, dst, ALIGN_GAP_OPEN, ALIGN_GAP_EXTEND, parasail.blosum62)
    q, d = r.traceback.query, r.traceback.ref
    out, i, j = {}, 0, 0
    for a, b in zip(q, d):
        if a != "-":
            i += 1
        if b != "-":
            j += 1
        if a != "-" and b != "-" and a == b:
            out[i] = j
    return out


def sifts_segments(accs: set) -> dict:
    s = pd.read_csv(SIFTS, sep="\t", comment="#", dtype=str)
    s = s[s.SP_PRIMARY.isin(accs)]
    num = s.PDB_BEG.str.fullmatch(r"-?\d+") & s.PDB_END.str.fullmatch(r"-?\d+")
    s = s[num].astype({"PDB_BEG": int, "PDB_END": int, "SP_BEG": int, "SP_END": int})
    s = s[(s.PDB_END - s.PDB_BEG) == (s.SP_END - s.SP_BEG)]
    seg = defaultdict(list)
    for p, c, a, pb, pe, sb in zip(s.PDB, s.CHAIN, s.SP_PRIMARY, s.PDB_BEG, s.PDB_END, s.SP_BEG):
        seg[(p.lower(), c)].append((a, pb, pe, sb - pb))
    return seg


def biolip_instances(seg: dict, v6: dict, artifacts: set, audit: Counter) -> dict:
    """-> {accession: {(ccd, pdb, chain, bs): {'exp': set, 'all': set}}}"""
    out = defaultdict(dict)
    with gzip.open(BIOLIP, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            pdb, ch, bs, ccd, res = f[0].lower(), f[1], f[3], f[4], f[7]
            if (pdb, ch) not in seg:
                continue
            audit["biolip_rows_on_atlas_chains"] += 1
            if ccd in artifacts:
                audit["biolip_rows_artifact_excluded"] += 1
                continue
            per_acc = defaultdict(set)
            for tok in res.split():
                m = re.fullmatch(r"([A-Z])(-?\d+)", tok)
                if not m:
                    audit["biolip_res_unparsed_or_inscode"] += 1
                    continue
                aa, n = m.group(1), int(m.group(2))
                hit = [(a, n + off) for a, pb, pe, off in seg[(pdb, ch)] if pb <= n <= pe]
                if not hit:
                    audit["biolip_res_unmapped"] += 1
                    continue
                a, u = hit[0]
                seq = v6.get(a, "")
                if not (0 < u <= len(seq)) or seq[u - 1] != aa:
                    audit["biolip_res_letter_mismatch"] += 1
                    continue
                audit["biolip_res_mapped_ok"] += 1
                per_acc[a].add(u)
            for a, pos in per_acc.items():
                out[a][(ccd, pdb, ch, bs)] = {"exp": pos, "all": pos}
    return out


def mcsa_positions(v6: dict, audit: Counter) -> dict:
    out = defaultdict(set)
    for e in json.load(open(MCSA)):
        for r in e.get("residues", []):
            for rs in r.get("residue_sequences", []):
                a, n, code = rs.get("uniprot_id"), rs.get("resid"), rs.get("code")
                if a not in v6 or n is None:
                    continue
                if 0 < n <= len(v6[a]) and v6[a][n - 1] == AA3.get(code, "?"):
                    out[a].add(n)
                    audit["mcsa_res_ok"] += 1
                else:
                    audit["mcsa_res_letter_mismatch"] += 1
    return out


def main():
    audit = Counter()
    sites = pd.read_parquet(f"{DERIVED}/sites.parquet", columns=["site_id", "accession", "residues"])
    accs = set(sites.accession)
    v6 = read_fasta_glob(V6_FASTA_GLOB)
    up = read_fasta_glob(UNIPROT_FASTA_GLOB)
    seq_ok = {a: (a in up and up[a] == v6.get(a)) for a in accs}
    audit["atlas_acc"] = len(accs)
    audit["atlas_acc_uniprot_seq_equal_v6"] = sum(seq_ok.values())

    lc = pd.read_csv(LIGAND_CLASSES, sep="\t", dtype={"key": str})
    cls = {(t, k): (c, int(g)) for t, k, c, g in zip(lc.key_type, lc.key, lc.ligand_class, lc.generic)}

    ann = pd.read_parquet(UNIPROT_ANNOT, columns=["Entry", "Binding site", "Active site"])
    ann = ann[ann.Entry.isin(accs)]
    up_inst, act = {}, defaultdict(set)
    for a, b, s in zip(ann.Entry, ann["Binding site"], ann["Active site"]):
        pmap = None
        if not seq_ok.get(a):
            if not (isinstance(b, str) or isinstance(s, str)) or a not in up:
                continue
            pmap = align_map(up[a], v6[a])  # current-UniProt position -> v6 position (identical letters only)
            audit["uniprot_acc_realigned_seq_mismatch"] += 1
        if isinstance(b, str):
            feats = parse_binding(b)
            if pmap is not None:
                for f in feats:
                    n0 = len(f["positions"])
                    f["positions"] = [pmap[x] for x in f["positions"] if x in pmap]
                    audit["uniprot_binding_res_dropped_realign"] += n0 - len(f["positions"])
            up_inst[a] = uniprot_instances(feats)
        if isinstance(s, str):
            for m in re.finditer(r"ACT_SITE\s+(\d+)\b", s):
                x = int(m.group(1))
                if pmap is None or x in pmap:
                    act[a].add(x if pmap is None else pmap[x])

    artifacts = set(pd.read_csv(BIOLIP_ARTIFACTS, sep="\t", header=None, dtype=str)[0])
    bl_inst = biolip_instances(sifts_segments(accs), v6, artifacts, audit)
    mcsa = mcsa_positions(v6, audit)

    long_rows, lab_rows = [], []
    for sid, a, res in zip(sites.site_id, sites.accession, sites.residues):
        rs = set(res)
        agg = {}  # (source, key) -> [name, tier, n_res, n_inst]
        for (chebi, _lbl), (tier, n) in assign(rs, up_inst.get(a, {}), LIGAND_MIN_RESIDUES).items():
            agg.setdefault(("uniprot", chebi), [up_inst[a][(chebi, _lbl)]["name"], tier, 0, 0])
            r = agg[("uniprot", chebi)]
            r[1] = "experimental" if "experimental" in (r[1], tier) else "inferred"
            r[2], r[3] = max(r[2], n), r[3] + 1
        for (ccd, *_), (tier, n) in assign(rs, bl_inst.get(a, {}), LIGAND_MIN_RESIDUES).items():
            r = agg.setdefault(("biolip", ccd), [ccd, tier, 0, 0])
            r[2], r[3] = max(r[2], n), r[3] + 1
        exp, inf, gen_any = set(), set(), False
        for (src, key), (name, tier, n, k) in agg.items():
            c, g = cls.get(("chebi" if src == "uniprot" else "ccd", key), ("other", 0))
            long_rows.append((sid, a, src, key, name, c, g, tier, n, k))
            if g:
                gen_any = True
                continue
            (exp if tier == "experimental" else inf).add(c)
        nm, na = len(rs & mcsa.get(a, set())), len(rs & act.get(a, set()))
        lab_rows.append((sid, a, seq_ok[a], sorted(exp), sorted(inf - exp), gen_any and not (exp or inf),
                         nm, nm > 0, na, na > 0))

    sl = pd.DataFrame(long_rows, columns=["site_id", "accession", "source", "ligand_key", "ligand_name",
                                          "ligand_class", "generic", "tier", "n_res_in_site", "n_instances"])
    sl.to_parquet(f"{DERIVED}/site_ligands.parquet", index=False)
    lab = pd.DataFrame(lab_rows, columns=["site_id", "accession", "uniprot_seq_ok", "lig_classes_exp",
                                          "lig_classes_inf", "has_generic_only", "n_mcsa_res", "has_mcsa",
                                          "n_act_site_res", "has_act_site"])
    lab.to_parquet(f"{DERIVED}/site_labels.parquet", index=False)
    pd.Series(audit).rename("count").to_csv(f"{DERIVED}/ligand_mapping_audit.tsv", sep="\t", index_label="counter")
    print(dict(audit))
    print(f"sites with experimental non-generic label {(lab.lig_classes_exp.str.len() > 0).sum()}, "
          f"inferred-only {((lab.lig_classes_exp.str.len() == 0) & (lab.lig_classes_inf.str.len() > 0)).sum()}, "
          f"M-CSA {lab.has_mcsa.sum()}, act-site {lab.has_act_site.sum()}")


if __name__ == "__main__":
    main()
