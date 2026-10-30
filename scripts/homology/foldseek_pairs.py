#!/usr/bin/env python
"""Run Foldseek on an explicit list of accession pairs (no prefilter): every pair is aligned.

Input : TSV/parquet with columns acc_a, acc_b (UniProt accessions in the atlas DB).
Output: parquet with one row per (acc_a, acc_b): best hit over fragment combinations of
        query,target,evalue,bits,alntmscore,qtmscore,ttmscore,prob, plus foldseek_hit = evalue < FOLDSEEK_EVALUE.
        Pairs with no reported alignment get evalue = NaN, foldseek_hit = False.
Method: pairs -> fake prefilter DB (tsv2db, dbtype 7) -> structurealign (exhaustive on given pairs, -e inf) -> convertalis.
Both directions are aligned (a->b and b->a) and the better E-value kept, unless --one-direction.

Status: smoke-tested on small pair lists only (see logs/homology/foldseek_pairs_smoke.log).
"""
import argparse
import os
import subprocess
import tempfile

import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
FS = os.environ.get("FOLDSEEK", os.path.join(ROOT, "conda_envs/ancestra/bin/foldseek"))
DB = os.path.join(ROOT, "data/foldseek/db/atlas")
FOLDSEEK_EVALUE = 1e-3  # PREREG
FMT = "query,target,evalue,bits,alntmscore,qtmscore,ttmscore,prob"
FMT_FAST = "query,target,evalue,bits,prob,fident,alnlen"  # no TM-score columns (TM-scores dominate runtime)


def run(cmd, log):
    with open(log, "a") as fo:
        fo.write(" ".join(cmd) + "\n")
        fo.flush()
        subprocess.run(cmd, check=True, stdout=fo, stderr=subprocess.STDOUT)


def foldseek_pairs(pairs: pd.DataFrame, db=DB, threads=24, both_directions=True, workdir=None,
                   extra_align_args=(), fmt=FMT) -> pd.DataFrame:
    lk = pd.read_csv(db + ".lookup", sep="\t", header=None, usecols=[0, 1], names=["key", "name"])
    lk["acc"] = lk["name"].str.split("-").str[1]
    p = pairs[["acc_a", "acc_b"]].drop_duplicates().reset_index(drop=True)
    # expand accessions to fragment entries
    x = p.merge(lk.rename(columns={"key": "qkey", "name": "query", "acc": "acc_a"}), on="acc_a") \
         .merge(lk.rename(columns={"key": "tkey", "name": "target", "acc": "acc_b"}), on="acc_b")
    jobs = x[["qkey", "tkey"]]
    if both_directions:
        jobs = pd.concat([jobs, jobs.rename(columns={"qkey": "tkey", "tkey": "qkey"})])
    jobs = jobs[jobs.qkey != jobs.tkey].drop_duplicates().sort_values(["qkey", "tkey"])
    tmp = workdir or tempfile.mkdtemp(prefix="fs_pairs_", dir=os.path.join(ROOT, "data/foldseek"))
    os.makedirs(tmp, exist_ok=True)
    log = os.path.join(tmp, "foldseek.log")
    pref_tsv = os.path.join(tmp, "pref.tsv")
    # prefilter entry line format: targetKey \t score \t diagonal
    jobs.assign(s=0, d=0).to_csv(pref_tsv, sep="\t", header=False, index=False)
    run([FS, "tsv2db", pref_tsv, os.path.join(tmp, "pref"), "--output-dbtype", "7"], log)
    run([FS, "structurealign", db, db, os.path.join(tmp, "pref"), os.path.join(tmp, "aln"),
         "-e", "inf", "-a", "--threads", str(threads), *extra_align_args], log)
    out_tsv = os.path.join(tmp, "aln.tsv")
    run([FS, "convertalis", db, db, os.path.join(tmp, "aln"), out_tsv, "--format-output", fmt,
         "--threads", str(threads)], log)
    h = pd.read_csv(out_tsv, sep="\t", header=None, names=fmt.split(","))
    h["qa"] = h["query"].str.split("-").str[1]
    h["ta"] = h["target"].str.split("-").str[1]
    # orient every hit onto the requested (acc_a, acc_b) pair
    fwd = h.rename(columns={"qa": "acc_a", "ta": "acc_b"})
    rev = h.rename(columns={"qa": "acc_b", "ta": "acc_a"})
    cand = pd.concat([fwd, rev]).merge(p, on=["acc_a", "acc_b"])
    best = cand.sort_values(["evalue", "bits"], ascending=[True, False]).drop_duplicates(["acc_a", "acc_b"])
    res = p.merge(best.drop(columns=[]), on=["acc_a", "acc_b"], how="left")
    res["foldseek_hit"] = (res["evalue"] < FOLDSEEK_EVALUE).fillna(False).astype(bool)
    res["n_jobs"] = len(jobs)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("pairs", help="TSV or parquet with columns acc_a, acc_b")
    ap.add_argument("out", help="output parquet")
    ap.add_argument("--db", default=DB)
    ap.add_argument("--threads", type=int, default=24)
    ap.add_argument("--one-direction", action="store_true")
    ap.add_argument("--workdir", default=None)
    ap.add_argument("--tmalign", action="store_true", help="--alignment-type 1 (TM-align) instead of 3Di+AA")
    ap.add_argument("--no-tm", action="store_true", help="skip TM-score columns (~10x faster conversion)")
    a = ap.parse_args()
    pairs = pd.read_parquet(a.pairs) if a.pairs.endswith(".parquet") else pd.read_csv(a.pairs, sep="\t")
    extra = ("--alignment-type", "1") if a.tmalign else ()
    res = foldseek_pairs(pairs, db=a.db, threads=a.threads, both_directions=not a.one_direction,
                         workdir=a.workdir, extra_align_args=extra, fmt=FMT_FAST if a.no_tm else FMT)
    res.to_parquet(a.out, index=False)
    print(f"pairs {len(res)}, aligned {int(res.evalue.notna().sum())}, foldseek_hit {int(res.foldseek_hit.sum())}")


if __name__ == "__main__":
    main()
