#!/usr/bin/env python
"""Pocket-bearing TED domain per site (DESIGN §2.2) + TED v4 -> v6 sequence consistency.

Status: first attempt; domain assignment tested on toy data (tests/test_sites.py::test_pocket_domain).

TED (Lau et al. 2024; data/raw/ted) was computed on AFDB v4 models. Column 2 of the TED summary is the md5 of the
domain sequence (concatenated chopping segments; verified on a handful of entries against the v6 sequence, not on all).
An accession's TED domains are kept only if EVERY domain md5 equals the md5 of the same segments cut from the AFDB v6
sequence (Ancestra FASTA); otherwise the accession is marked ted_status='seq_mismatch' and all its TED rows dropped.

Site -> domain: the TED domain holding the most lining residues; kept if that count / n_res >= POCKET_DOMAIN_MIN_FRAC
(PREREG.md), else 'multi/none'.

Outputs:
  data/derived/ted_consistency.tsv   accession, n_domains, n_md5_match, ted_status (ok | seq_mismatch | no_v6_seq)
  data/derived/site_domains.parquet  site_id, accession, ted_status, pocket_domain, pocket_domain_frac,
                                     pocket_cath, pocket_cath_level, pocket_cath_CAT
"""
import hashlib
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
from common import DERIVED, P, V6_FASTA_GLOB, prereg_params, read_fasta_glob  # noqa: E402

POCKET_DOMAIN_MIN_FRAC = prereg_params()["POCKET_DOMAIN_MIN_FRAC"]
TED = P("data", "raw", "ted", "ted_atlas_subset.tsv.gz")
TED_COLS = {0: "ted_id", 1: "md5_domain", 3: "chopping", 13: "cath_label", 14: "cath_level"}
NO_DOMAIN = "multi/none"
TED_NO_LABEL = "-"
CATH_RE = r"^\d"


def segments(chopping: str) -> list[tuple[int, int]]:
    return [tuple(int(x) for x in seg.split("-")) for seg in chopping.split("_")]


def domain_seq(seq: str, chopping: str) -> str:
    return "".join(seq[a - 1:b] for a, b in segments(chopping))


def assign_domain(residues, doms: list[tuple[str, list]], min_frac: float):
    """residues: iterable of UniProt positions; doms: [(domain_id, [(start, end), ...])]. -> (domain_id|None, frac)."""
    r = np.asarray(sorted(residues))
    if not len(r) or not doms:
        return None, 0.0
    best, bc = None, 0
    for did, segs in doms:
        c = int(sum(((r >= a) & (r <= b)).sum() for a, b in segs))
        if c > bc:
            best, bc = did, c
    frac = bc / len(r)
    return (best, frac) if frac >= min_frac else (None, frac)


def main():
    ted = pd.read_csv(TED, sep="\t", header=None, usecols=list(TED_COLS), dtype=str).rename(columns=TED_COLS)
    ted["accession"] = ted.ted_id.str.split("-").str[1]
    ted["fragment"] = ted.ted_id.str.extract(r"-F(\d+)-")[0].astype(int)
    assert (ted.fragment == 1).all(), "TED rows for fragment > 1 need an offset mapping (not implemented)"
    v6 = read_fasta_glob(V6_FASTA_GLOB)
    ted["md5_match"] = [acc in v6 and hashlib.md5(domain_seq(v6[acc], ch).encode()).hexdigest() == m
                        for acc, ch, m in zip(ted.accession, ted.chopping, ted.md5_domain)]
    cons = ted.groupby("accession").agg(n_domains=("ted_id", "size"), n_md5_match=("md5_match", "sum")).reset_index()
    cons["ted_status"] = np.where(~cons.accession.isin(list(v6)), "no_v6_seq",
                                  np.where(cons.n_domains == cons.n_md5_match, "ok", "seq_mismatch"))
    cons.to_csv(f"{DERIVED}/ted_consistency.tsv", sep="\t", index=False)
    ok = set(cons.accession[cons.ted_status == "ok"])
    ted = ted[ted.accession.isin(ok)]
    doms = {acc: [(t, segments(c)) for t, c in zip(g.ted_id, g.chopping)] for acc, g in ted.groupby("accession")}
    lab = ted.set_index("ted_id")[["cath_label", "cath_level"]]

    sites = pd.read_parquet(f"{DERIVED}/sites.parquet", columns=["site_id", "accession", "residues"])
    status = dict(zip(cons.accession, cons.ted_status))
    out = []
    for sid, acc, res in zip(sites.site_id, sites.accession, sites.residues):
        d, f = assign_domain(res, doms.get(acc, []), POCKET_DOMAIN_MIN_FRAC)
        out.append((sid, acc, status.get(acc, "no_ted"), d or NO_DOMAIN, f))
    sd = pd.DataFrame(out, columns=["site_id", "accession", "ted_status", "pocket_domain", "pocket_domain_frac"])
    sd = sd.join(lab, on="pocket_domain")
    sd["pocket_cath"] = np.where(sd.pocket_domain == NO_DOMAIN, NO_DOMAIN,
                                 sd.cath_label.fillna(TED_NO_LABEL).replace(TED_NO_LABEL, "unlabelled"))
    sd = sd.rename(columns={"cath_level": "pocket_cath_level"}).drop(columns="cath_label")
    parts = sd.pocket_cath.str.split(".")
    sd["pocket_cath_CAT"] = np.where(parts.str.len() >= 3, parts.str[:3].str.join("."), None)
    sd.to_parquet(f"{DERIVED}/site_domains.parquet", index=False)
    print("TED accessions by status:", cons.ted_status.value_counts().to_dict())
    print(f"POCKET_DOMAIN_MIN_FRAC={POCKET_DOMAIN_MIN_FRAC}; sites {len(sd)}; with pocket domain "
          f"{(sd.pocket_domain != NO_DOMAIN).mean():.3f}; CATH-labelled pocket domain "
          f"{sd.pocket_cath.str.match(CATH_RE).mean():.3f}; CATH level of labelled: "
          f"{sd.pocket_cath_level.value_counts().to_dict()}")


if __name__ == "__main__":
    main()
