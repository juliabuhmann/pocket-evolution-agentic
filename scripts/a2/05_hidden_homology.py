"""A2 step 5: hidden-homology rate h among "unrelated" top-1 NN pairs (PREREG Addendum A item 7).

Input : <RES>/nn_unrelated_sample.tsv (04_nn_view.py; seed-0 sample of <= 20,000 unrelated top-1 NN site pairs).
Method: exhaustive pairwise Foldseek on the unique protein pairs via scripts/homology/foldseek_pairs.py
        (a) 3Di+AA alignment -> foldseek_hit = E < FOLDSEEK_EVALUE (1e-3)
        (b) TM-align mode (--alignment-type 1) -> tm_hit = max(qtmscore, ttmscore) >= SAME_FOLD_TM (0.5).
        NOTE (b) is a whole-chain proxy: PREREG A.7/A.14 ask for the pocket-domain TM-score, which needs per-domain
        structure files (not prepared yet). Reported separately from (a).
        Results are cached per protein pair in data/large/a2/foldseek_pairs_cache_{3di,tm}.parquet (mode-independent),
        so a FINAL rerun only aligns pairs not seen before.
Output: <RES>/nn_unrelated_foldseek.parquet (acc_a, acc_b, evalue, foldseek_hit, tm_max, tm_hit, hidden_any) and
        <RES>/nn_hidden_homology.json (h for each criterion, raw and corrected top-1 unrelated share).
Uses <= A2_THREADS (default 12) CPU threads.

Status: first attempt.
"""
import importlib.util
import json
import os

import numpy as np
import pandas as pd

from common_a2 import BANNER, MODE, P, RES, log, write_json
from a2lib import hidden_homology_corrected

THREADS = int(os.environ.get("A2_THREADS", "12"))
RUN_TM = os.environ.get("A2_HH_TM", "1") == "1"  # TM-align pass (slower); A2_HH_TM=0 skips it
SAME_FOLD_TM = 0.5  # PREREG A.6/A.14
POS_CTRL_N = 500  # QC: top-1 NN pairs per homologous class (seed 0) run through the same pairwise Foldseek
POS_CTRL_CLASSES = ["ortholog", "remote_homolog"]
CACHE = {k: P("data", "large", "a2", f"foldseek_pairs_cache_{k}.parquet") for k in ("3di", "tm")}


def _fsmod():
    spec = importlib.util.spec_from_file_location("foldseek_pairs", P("scripts", "homology", "foldseek_pairs.py"))
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


def run_cached(pairs, kind):
    fs = _fsmod()
    cache = pd.read_parquet(CACHE[kind]) if os.path.exists(CACHE[kind]) else None
    todo = pairs
    if cache is not None:
        todo = pairs.merge(cache[["acc_a", "acc_b"]], how="left", indicator=True)
        todo = todo[todo._merge == "left_only"][["acc_a", "acc_b"]]
    log(kind, "pairs", len(pairs), "to align", len(todo))
    if len(todo):
        import tempfile
        base = P("data", "large", "a2", "fs_work"); os.makedirs(base, exist_ok=True)
        wd = tempfile.mkdtemp(prefix=f"{kind}_{MODE}_", dir=base)  # fresh workdir per call (no stale Foldseek DBs)
        extra = ("--alignment-type", "1") if kind == "tm" else ()
        fmt = fs.FMT if kind == "tm" else getattr(fs, "FMT_FAST", fs.FMT)  # 3Di run: E-value only (--no-tm)
        res = fs.foldseek_pairs(todo, threads=THREADS, workdir=wd, extra_align_args=extra, fmt=fmt)
        cache = pd.concat([cache, res]) if cache is not None else res
        cache.to_parquet(CACHE[kind], index=False)
    return pairs.merge(cache, on=["acc_a", "acc_b"], how="left")


def main():
    log(BANNER)
    smp = pd.read_csv(os.path.join(RES, "nn_unrelated_sample.tsv"), sep="\t")
    pairs = smp[["acc_a", "acc_b"]].drop_duplicates().reset_index(drop=True)
    a = run_cached(pairs, "3di")
    if RUN_TM:
        t = run_cached(pairs, "tm")
        t["tm_max"] = t[["qtmscore", "ttmscore"]].max(axis=1)
    else:
        t = pairs.assign(tm_max=np.nan)
    out = a[["acc_a", "acc_b", "evalue", "foldseek_hit", "prob"]].merge(
        t[["acc_a", "acc_b", "tm_max"]], on=["acc_a", "acc_b"])
    out["tm_hit"] = out.tm_max.fillna(-1) >= SAME_FOLD_TM
    out["foldseek_hit"] = out.foldseek_hit.fillna(False).astype(bool)
    out["hidden_any"] = out.foldseek_hit | out.tm_hit
    out.to_parquet(os.path.join(RES, "nn_unrelated_foldseek.parquet"), index=False)
    m = smp.merge(out, on=["acc_a", "acc_b"], how="left")
    meta = json.load(open(os.path.join(RES, "nn_meta.json")))
    raw = meta["unrelated_share_top1_raw"]
    res = {"mode": MODE, "banner": BANNER, "n_site_pairs": len(m), "n_protein_pairs": len(out),
           "unrelated_share_top1_raw": raw,
           "tm_pass_run": RUN_TM,
           "note_tm": "whole-chain TM-score proxy (max of q/t-normalised), not pocket-domain TM (PREREG A.14)"}
    for crit in (("foldseek_hit", "tm_hit", "hidden_any") if RUN_TM else ("foldseek_hit",)):
        h = float(m[crit].fillna(False).astype(bool).mean())
        k = len(m)
        res[f"h_{crit}"] = h
        res[f"h_{crit}_binom_se"] = float(np.sqrt(h * (1 - h) / k))
        res[f"unrelated_share_top1_corrected_{crit}"] = hidden_homology_corrected(raw, h)
    # positive control: does the same pairwise Foldseek call detect known homologs among NN pairs?
    from common_a2 import CLASS_NAMES, LARGE, SEED_TAU
    nnp = np.load(os.path.join(LARGE, "nn_pairs.npz"))
    acc = pd.read_parquet(P("data", "derived", "sites.parquet"), columns=["accession"]).accession.to_numpy()
    rng = np.random.default_rng(SEED_TAU)
    for c in POS_CTRL_CLASSES:
        idx = np.nonzero(nnp["c1"] == CLASS_NAMES.index(c))[0]
        idx = np.sort(rng.choice(idx, min(POS_CTRL_N, len(idx)), replace=False))
        pc = pd.DataFrame({"acc_a": acc[nnp["q1"][idx]], "acc_b": acc[nnp["b1"][idx]]}).drop_duplicates()
        r = run_cached(pc.reset_index(drop=True), "3di")
        res[f"positive_control_{c}_n"] = len(r)
        res[f"positive_control_{c}_foldseek_hit_rate"] = float(r.foldseek_hit.fillna(False).astype(bool).mean())
    write_json(res, os.path.join(RES, "nn_hidden_homology.json"))
    log(res)


if __name__ == "__main__":
    main()
