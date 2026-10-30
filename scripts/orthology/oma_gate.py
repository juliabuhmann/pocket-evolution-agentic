#!/usr/bin/env python
"""Ancestra-vs-OMA gate (PREREG Addendum A item 10) and agreement with PANTHER / eggNOG co-membership.

Precision = among Ancestra ortholog pairs whose two proteins both belong to some OMA group (species shared with
OMA), the fraction in the same OMA group. Recall = among protein pairs co-members of an OMA group (both proteins in
the Ancestra input), the fraction Ancestra calls orthologs. OMA groups are cliques of (mostly 1:1) orthologs with at
most one protein per species, so precision against them is a lower bound for 1:m / m:m pairs (a correct co-ortholog
is in a different OMA group or none); the 1:1 row is the most comparable number. The gate threshold applies to
the overall precision as pre-registered.

Species matching: OMA species file NCBI taxid == proteome taxid (data/derived/proteomes.tsv).
Accessions: OMA entry -> UniProt accession via oma-uniprot.txt.gz (entry-name rows ignored).
PANTHER / eggNOG: UniProt cross-references (data/derived/uniprot_annot_atlas.parquet; PANTHER subfamilies stripped,
eggNOG restricted to COG/KOG ids); only pairs with both proteins annotated in the layer are counted.

Outputs: results/orthology/oma_gate.md, results/orthology/oma_gate.tsv; cache data/derived/oma_group_membership.parquet
Status: first attempt; numbers are whatever this script produces on the current Ancestra output.
"""
import argparse
import gzip
import os
import time

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

from classify import _csr_from_lists, shares_any
from common import DERIVED, PROTEINS_TSV, P
from orthology import OrthologyIndex

OMA_DIR = P("data", "raw", "oma")
PROTEOMES = P("data", "derived", "proteomes.tsv")
UNIPROT = P("data", "derived", "uniprot_annot_atlas.parquet")
OUT_DIR = P("results", "orthology")
GATE_PRECISION = 0.80  # PREREG Addendum A item 10
ANNOT_SAMPLE = 5_000_000  # seed-0 subsample of pairs for the PANTHER / eggNOG agreement (cost only)
SEED = 0
# diagnostic species pairs (NCBI taxids, all in data/derived/proteomes.tsv): human-mouse, human-zebrafish,
# E. coli K-12 - S. Typhimurium LT2, Arabidopsis-soybean
DIAG_SPECIES_PAIRS = [(9606, 10090), (9606, 7955), (83333, 99287), (3702, 3847)]


def oma_species(proteomes: pd.DataFrame) -> dict:
    sp = pd.read_csv(os.path.join(OMA_DIR, "oma-species.txt"), sep="\t", comment="#", header=None,
                     usecols=[0, 2], names=["code", "ncbi"])
    sp["ncbi"] = pd.to_numeric(sp.ncbi, errors="coerce")  # the file has a non-commented header row
    sp = sp[sp.ncbi.isin(proteomes.taxid.astype(float))]
    return dict(zip(sp.code, sp.ncbi))


def oma_entry_to_acc(codes: set) -> dict:
    out = {}
    for ch in pd.read_csv(os.path.join(OMA_DIR, "oma-uniprot.txt.gz"), sep="\t", comment="#", header=None,
                          names=["entry", "xref"], chunksize=5_000_000, dtype=str):
        ch = ch[ch.entry.str[:5].isin(codes) & ~ch.xref.str.contains("_", regex=False)]
        out.update(zip(ch.entry, ch.xref))
    return out


def build_membership(path: str) -> pd.DataFrame:
    """accession -> OMA group for Ancestra-input proteins of shared species (cached parquet; the A1/E1 OMA
    fallback of item 10 can reuse it). Independent of the Ancestra run (uses data/ancestra/inputs/proteins.tsv)."""
    if os.path.exists(path):
        return pd.read_parquet(path)
    prot = pd.read_csv(PROTEOMES, sep="\t")
    codes = set(oma_species(prot))
    e2a = oma_entry_to_acc(codes)
    acc_index = pd.Index(pd.read_csv(PROTEINS_TSV, sep="\t", usecols=["accession"]).accession)
    pi, gi = oma_groups(codes, e2a, acc_index)
    df = pd.DataFrame({"accession": acc_index[pi], "oma_group": gi})
    df.to_parquet(path, index=False)
    return df


def oma_groups(codes: set, e2a: dict, acc_index: pd.Index):
    """Return (protein index array, group id array) for OMA group members present in acc_index."""
    pi, gi = [], []
    with gzip.open(os.path.join(OMA_DIR, "oma-groups.txt.gz"), "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            accs = [e2a[e] for e in f[2:] if e[:5] in codes and e in e2a]
            if len(accs) < 1:
                continue
            idx = acc_index.get_indexer(accs)
            idx = idx[idx >= 0]
            pi.extend(idx.tolist()); gi.extend([int(f[0])] * len(idx))
    pi, gi = np.array(pi, np.int64), np.array(gi, np.int64)
    # a protein in >1 group (mapping collisions) -> keep first
    _, first = np.unique(pi, return_index=True)
    return pi[first], gi[first]


def annot_matrix(O: OrthologyIndex, col: str, keep=None, transform=None):
    u = pd.read_parquet(UNIPROT, columns=["Entry", col]).set_index("Entry")[col].reindex(pd.Index(O.acc))
    def parse(s):
        if not isinstance(s, str):
            return []
        out = {transform(t.strip()) if transform else t.strip() for t in s.split(";") if t.strip()}
        return sorted(t for t in out if keep is None or keep(t))
    return _csr_from_lists([parse(s) for s in u.to_numpy()], len(O.acc))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--derived", default=DERIVED)
    ap.add_argument("--out", default=OUT_DIR)
    ap.add_argument("--prepare-only", action="store_true", help="only build the OMA membership cache")
    a = ap.parse_args()
    memb_path = os.path.join(a.derived, "oma_group_membership.parquet")
    if a.prepare_only:
        m = build_membership(memb_path)
        print(f"[oma] {len(m)} proteins in OMA groups, {m.oma_group.nunique()} groups -> {memb_path}")
        return
    t0 = time.time()
    os.makedirs(a.out, exist_ok=True)
    O = OrthologyIndex.load(a.derived)
    prot = pd.read_csv(PROTEOMES, sep="\t")
    code2tax = oma_species(prot)
    codes = set(code2tax)
    shared_tax = set(code2tax.values())
    print(f"[oma] {len(codes)} shared species")
    memb = build_membership(memb_path)
    pi = O.index_of(memb.accession)
    gi = memb.oma_group.to_numpy(np.int64)[pi >= 0]
    pi = pi[pi >= 0]
    grp = np.full(len(O.acc), -1, np.int64)
    grp[pi] = gi
    print(f"[oma] {len(pi)} Ancestra proteins in OMA groups ({time.time() - t0:.0f}s)")

    rows = []
    # ---- precision on Ancestra pairs
    pairs = pq.read_table(os.path.join(a.derived, "ortholog_pairs.parquet"),
                          columns=["gid_a", "gid_b", "taxid_a", "taxid_b", "orth_type", "split_rank"]).to_pandas()
    ia = pairs.gid_a.to_numpy(np.int64)
    ib = pairs.gid_b.to_numpy(np.int64)
    assert (O.acc_index.get_indexer(O.acc) == np.arange(len(O.acc))).all()  # gid == row index of hog_table
    sh = pairs.taxid_a.isin(shared_tax).to_numpy() & pairs.taxid_b.isin(shared_tax).to_numpy()
    both = sh & (grp[ia] >= 0) & (grp[ib] >= 0)
    same = grp[ia] == grp[ib]
    def prec(mask, label, stratum):
        n = int((both & mask).sum()); k = int((both & mask & same).sum())
        rows.append(dict(metric="precision", stratum_type=label, stratum=stratum, n=n, k=k,
                         value=k / n if n else np.nan))
    prec(np.ones(len(pairs), bool), "all", "all")
    for t in sorted(pairs.orth_type.astype(str).unique()):
        prec((pairs.orth_type.astype(str) == t).to_numpy(), "orth_type", t)
    is11 = (pairs.orth_type.astype(str) == "1:1").to_numpy()
    for r in sorted(pairs.split_rank.astype(str).unique()):
        prec((pairs.split_rank.astype(str) == r).to_numpy(), "split_rank", r)
    for r in sorted(pairs.split_rank.astype(str).unique()):
        prec(is11 & (pairs.split_rank.astype(str) == r).to_numpy(), "1:1 x split_rank", r)
    for ta, tb in DIAG_SPECIES_PAIRS:
        sp_ = (((pairs.taxid_a == ta) & (pairs.taxid_b == tb)) | ((pairs.taxid_a == tb) & (pairs.taxid_b == ta))).to_numpy()
        prec(is11 & sp_, "1:1 x species pair", f"{ta}-{tb}")

    # ---- recall on OMA pairs
    order = np.argsort(gi, kind="stable")
    g_s, p_s = gi[order], pi[order]
    starts = np.r_[0, np.where(np.diff(g_s) != 0)[0] + 1]; ends = np.r_[starts[1:], len(g_s)]
    oa, ob = [], []
    for s, e in zip(starts, ends):
        if e - s < 2:
            continue
        i, j = np.triu_indices(e - s, 1)
        oa.append(p_s[s:e][i]); ob.append(p_s[s:e][j])
    oa, ob = np.concatenate(oa), np.concatenate(ob)
    found = O.is_ortholog(oa, ob)
    rows.append(dict(metric="recall", stratum_type="all", stratum="all", n=len(oa), k=int(found.sum()),
                     value=float(found.mean())))
    same_fam = O.family[oa] == O.family[ob]
    rows.append(dict(metric="oma_pairs_in_same_ancestra_root_family", stratum_type="all", stratum="all",
                     n=len(oa), k=int(same_fam.sum()), value=float(same_fam.mean())))

    # ---- PANTHER / eggNOG co-membership
    rng = np.random.default_rng(SEED)
    layers = {"PANTHER family": annot_matrix(O, "PANTHER", transform=lambda t: t.split(":")[0]),
              "eggNOG COG/KOG": annot_matrix(O, "eggNOG", keep=lambda t: t.startswith(("COG", "KOG")))}
    sel = rng.choice(len(ia), min(ANNOT_SAMPLE, len(ia)), replace=False)
    sets = {"ancestra_orthologs": (ia[sel], ib[sel]),
            "oma_group_pairs": (oa, ob)}
    for nm, M in layers.items():
        has = np.diff(M.indptr) > 0
        for sname, (x, y) in sets.items():
            m = has[x] & has[y]
            s_ = shares_any(M, x[m], y[m])
            rows.append(dict(metric=f"share {nm}", stratum_type="pair_set", stratum=sname, n=int(m.sum()),
                             k=int(s_.sum()), value=float(s_.mean()) if m.any() else np.nan))
    res = pd.DataFrame(rows)
    res.to_csv(os.path.join(a.out, "oma_gate.tsv"), sep="\t", index=False)

    gsz = pd.Series(gi).value_counts()
    cov = len(pi) / int(np.isin(O.taxid, list(shared_tax)).sum())
    p_all = res.query("metric=='precision' and stratum=='all'").value.iloc[0]
    passed = p_all >= GATE_PRECISION
    md = ["# Ancestra vs OMA gate (PREREG Addendum A item 10)", "",
          f"Generated by scripts/orthology/oma_gate.py; Ancestra run: data/ancestra/run_accurate; OMA release in "
          f"data/raw/oma (see DATA.md). Shared species: {len(codes)} of {len(prot)}.", "",
          f"**Overall ortholog-pair precision vs OMA groups: {p_all:.3f}** (threshold {GATE_PRECISION}) -> "
          + ("gate PASSED: OMA-orthology repeat of A1/E1 not triggered." if passed else
             "gate FAILED: A1/E1 tables must be repeated with OMA-group orthologs (item 10)."), "",
          f"OMA coverage: {cov:.2f} of Ancestra proteins of shared species are in an OMA group; OMA groups restricted "
          f"to these species have median size {gsz.median():.0f} (mean {gsz.mean():.2f}, max {gsz.max()}), i.e. OMA "
          "groups (cliques over ~3,000 genomes) are strongly fragmented relative to our 46-species HOGs.", "",
          "Precision counts only pairs with both proteins in some OMA group; OMA groups hold <= 1 protein per species,"
          " so 1:m / m:m precision is a lower bound (true co-orthologs fall into different groups).", "",
          res.to_markdown(index=False, floatfmt=".4f") if hasattr(res, "to_markdown") else res.to_string(index=False),
          ""]
    open(os.path.join(a.out, "oma_gate.md"), "w").write("\n".join(md))
    print("\n".join(md))
    print(f"[done] {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
