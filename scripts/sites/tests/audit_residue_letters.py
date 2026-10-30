#!/usr/bin/env python
"""Residue-letter round-trip audit of site residue numbering (DESIGN §5).

Status: audit script; its output (results/sites/audit_residue_letters.tsv) is the evidence, not this docstring.

For a random sample of sites (seed = PREREG SEEDS[0]): AUDIT_N_RANDOM sites drawn uniformly + up to
AUDIT_N_FRAGMENT sites with a member pocket on a fragment > 1. For every member pocket, each atlas lining residue
number is looked up in the AFDB v6 model (_atom_site CA records, auth_seq_id -> residue name), converted to UniProt
numbering (fragment offset), and compared with (a) the AFDB v6 full sequence (Ancestra FASTA) and (b) the current
UniProt FASTA (data/raw/uniprot). Also checks that the site's union residues equal the members' mapped residues.
"""
import os
import re
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from common import (DERIVED, MAX_WORKERS, P, POCKET_META, PROTEINS_TSV, UNIPROT_FASTA_GLOB,  # noqa: E402
                    V6_FASTA_GLOB, model_name, parse_residues, prereg_seeds, read_fasta_glob, read_model,
                    tar_for_proteome)

AUDIT_N_RANDOM = 2000
AUDIT_N_FRAGMENT = 500
OUT = P("results", "sites", "audit_residue_letters.tsv")
AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H",
       "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
       "TYR": "Y", "VAL": "V"}


def ca_residues(cif: str) -> dict:
    """auth_seq_id -> one-letter code from CA atom records (column order taken from the _atom_site loop header)."""
    hdr = re.findall(r"^_atom_site\.(\S+)", cif, re.M)
    ic, ia, iseq = hdr.index("auth_comp_id"), hdr.index("label_atom_id"), hdr.index("auth_seq_id")
    out = {}
    for line in cif.splitlines():
        if line.startswith("ATOM"):
            f = line.split()
            if f[ia] == "CA":
                out[int(f[iseq])] = AA3.get(f[ic], "X")
    return out


def check(job):
    acc, proteome, items = job  # items: [(site_id, fragment, offset, residues_str)]
    tar = tar_for_proteome(proteome)
    cache, rows = {}, []
    for sid, frag, off, res in items:
        if frag not in cache:
            cache[frag] = ca_residues(read_model(tar, model_name(acc, frag)))
        ca = cache[frag]
        for _, n in parse_residues(res):
            rows.append((sid, acc, frag, n, n + off, ca.get(n, "-")))
    return rows


def main():
    seed = prereg_seeds()[0]
    sites = pd.read_parquet(f"{DERIVED}/sites.parquet", columns=["site_id", "accession", "member_rows", "residues",
                                                                  "fragments"])
    rng = np.random.default_rng(seed)
    frag_sites = sites.index[sites.fragments.map(max) > 1]
    pick = set(rng.choice(len(sites), AUDIT_N_RANDOM, replace=False)) | set(
        rng.choice(frag_sites, min(AUDIT_N_FRAGMENT, len(frag_sites)), replace=False))
    samp = sites.loc[sorted(pick)]
    meta = pd.read_parquet(POCKET_META, columns=["accession", "fragment", "residues"])
    off = pd.read_csv(f"{DERIVED}/fragment_offsets.tsv", sep="\t")
    offs = {(a, int(f)): int(o) for a, f, o in zip(off.accession, off.fragment, off.offset)}
    prot = pd.read_csv(PROTEINS_TSV, sep="\t").set_index("accession").proteome
    jobs = {}
    for sid, acc, rows in zip(samp.site_id, samp.accession, samp.member_rows):
        for r in rows:
            fr = int(meta.fragment.iat[r])
            assert meta.accession.iat[r] == acc
            jobs.setdefault(acc, []).append((sid, fr, offs.get((acc, fr), 0), meta.residues.iat[r]))
    with ProcessPoolExecutor(MAX_WORKERS) as ex:
        res = [r for chunk in ex.map(check, [(a, prot[a], it) for a, it in jobs.items()], chunksize=8) for r in chunk]
    d = pd.DataFrame(res, columns=["site_id", "accession", "fragment", "model_pos", "uniprot_pos", "model_aa"])
    v6, up = read_fasta_glob(V6_FASTA_GLOB), read_fasta_glob(UNIPROT_FASTA_GLOB)
    at = lambda s, i: s[i - 1] if s and 0 < i <= len(s) else "-"  # noqa: E731
    d["v6_aa"] = [at(v6.get(a), i) for a, i in zip(d.accession, d.uniprot_pos)]
    d["uniprot_aa"] = [at(up.get(a), i) for a, i in zip(d.accession, d.uniprot_pos)]
    d["uniprot_seq_equal_v6"] = [up.get(a) == v6.get(a) for a in d.accession]
    # union check: site residues == set of mapped member residues
    mapped = d.groupby("site_id").uniprot_pos.apply(lambda x: sorted(set(x)))
    union_ok = (samp.set_index("site_id").residues.map(list) == mapped.reindex(samp.site_id)).mean()

    def rate(x, col):
        return f"{(x.model_aa != x[col]).sum()}/{len(x)} ({(x.model_aa != x[col]).mean():.4%})"
    lines = [("n_sites", len(samp)), ("n_sites_fragment_gt1", int(samp.fragments.map(max).gt(1).sum())),
             ("n_residue_checks", len(d)),
             ("model_vs_v6_mismatch_all", rate(d, "v6_aa")),
             ("model_vs_v6_mismatch_fragment_gt1", rate(d[d.fragment > 1], "v6_aa")),
             ("model_vs_uniprot_mismatch_all", rate(d, "uniprot_aa")),
             ("model_vs_uniprot_mismatch_fragment_gt1", rate(d[d.fragment > 1], "uniprot_aa")),
             ("model_vs_uniprot_mismatch_where_uniprot_seq_equal_v6",
              rate(d[d.uniprot_seq_equal_v6], "uniprot_aa")),
             ("frac_checked_residues_in_proteins_with_uniprot_seq_ne_v6", f"{(~d.uniprot_seq_equal_v6).mean():.4f}"),
             ("residue_missing_in_model", int((d.model_aa == "-").sum())),
             ("site_union_equals_member_residues_frac", f"{union_ok:.4f}"),
             ("seed", seed)]
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    pd.DataFrame(lines, columns=["metric", "value"]).to_csv(OUT, sep="\t", index=False)
    print(pd.DataFrame(lines).to_string(index=False, header=False))


if __name__ == "__main__":
    main()
