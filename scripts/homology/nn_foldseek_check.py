#!/usr/bin/env python
"""Targeted robustness check of the A2 NN view: pairwise Foldseek (3Di+AA, both directions, E < FOLDSEEK_EVALUE)
on unique top-1 nearest-neighbour protein pairs, by A2 relationship class.

Input : data/large/a2/<MODE>/nn_pairs.npz (q1, b1 = site rows into data/derived/sites.parquet; c1 = A2 class code,
        names in scripts/a2/common_a2.CLASS_NAMES).
Pairs : unordered protein pairs (acc_a < acc_b), unique per class.
        unrelated: all pairs, or a seed-0 uniform sample of UNRELATED_FALLBACK_N if the 20k-pair timing
                   extrapolates to > MAX_HOURS;
        remote_homolog, same_fold_unclear: all; ortholog: seed-0 sample of ORTHOLOG_N (positive reference).
Engine: scripts/homology/foldseek_pairs.py (no TM-score columns). Results cached per canonical pair in
        data/large/a2/nn_foldseek_check_cache.parquet, seeded with data/large/a2/foldseek_pairs_cache_3di.parquet
        (same engine and settings, orientation-independent since both directions are aligned).
Output: results/a2/nn_foldseek_check/{pairs_<class>.tsv, rates.tsv, timing.json, diagnosis_*.tsv, SUMMARY.txt}

Status: first attempt.
"""
import argparse
import json
import os
import sys
import time

import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
P = lambda *a: os.path.join(ROOT, *a)  # noqa: E731
sys.path.insert(0, P("scripts", "homology"))
sys.path.insert(0, P("scripts", "a2"))
from foldseek_pairs import FMT_FAST, foldseek_pairs  # noqa: E402

CLASS_NAMES = ["same_protein", "ortholog", "paralog_same_species", "paralog_between_species", "remote_homolog",
               "same_fold_unclear", "unrelated", "undetermined"]  # = scripts/a2/common_a2.CLASS_NAMES (asserted)
SEED = 0  # PREREG SEEDS[0]
ESTIMATE_N = 20_000
MAX_HOURS = 3.0
UNRELATED_FALLBACK_N = 300_000
ORTHOLOG_N = 50_000
BATCH = 100_000
UNRELATED_SHARE_RAW_KEY = "unrelated_share_top1_raw"  # from results/a2/nn_meta.json
MODE = os.environ.get("A2_MODE", "fallback")
NN = P("data", "large", "a2", MODE, "nn_pairs.npz")
CACHE = P("data", "large", "a2", "nn_foldseek_check_cache.parquet")
SEED_CACHE = P("data", "large", "a2", "foldseek_pairs_cache_3di.parquet")
OUT = P("results", "a2", "nn_foldseek_check")
LOCAL_DB = f"/tmp/{os.environ.get('USER', 'user')}_fs/db/atlas"
DB = LOCAL_DB if os.path.exists(LOCAL_DB + ".index") else P("data", "foldseek", "db", "atlas")
WORK = os.path.dirname(os.path.dirname(LOCAL_DB)) if os.path.exists(LOCAL_DB + ".index") else P("data", "foldseek")
KEEP = ["acc_a", "acc_b", "query", "target", "evalue", "bits", "prob", "fident", "alnlen", "foldseek_hit"]


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def nn_protein_pairs():
    try:
        from common_a2 import CLASS_NAMES as CN
        assert list(CN) == CLASS_NAMES
    except ImportError:
        pass
    z = np.load(NN)
    acc = pd.read_parquet(P("data", "derived", "sites.parquet"), columns=["accession"]).accession.to_numpy()
    a, b = acc[z["q1"]], acc[z["b1"]]
    d = pd.DataFrame({"acc_a": np.where(a < b, a, b), "acc_b": np.where(a < b, b, a),
                      "cls": np.asarray(CLASS_NAMES)[z["c1"]]})
    g = d.groupby(["cls", "acc_a", "acc_b"]).size().rename("n_site_pairs").reset_index()
    return g


def load_cache():
    parts = []
    if os.path.exists(CACHE):
        parts.append(pd.read_parquet(CACHE))
    elif os.path.exists(SEED_CACHE):
        s = pd.read_parquet(SEED_CACHE)
        lo = np.where(s.acc_a < s.acc_b, s.acc_a, s.acc_b)
        hi = np.where(s.acc_a < s.acc_b, s.acc_b, s.acc_a)
        s = s.assign(acc_a=lo, acc_b=hi)
        parts.append(s[[c for c in KEEP if c in s.columns]])
    if not parts:
        return pd.DataFrame(columns=KEEP)
    c = pd.concat(parts).drop_duplicates(["acc_a", "acc_b"])
    return c


def align(pairs, cache, threads, tag):
    todo = pairs.merge(cache[["acc_a", "acc_b"]], how="left", indicator=True)
    todo = todo[todo._merge == "left_only"][["acc_a", "acc_b"]].reset_index(drop=True)
    log(f"{tag}: {len(pairs)} pairs, {len(todo)} to align")
    t_total = 0.0
    for s in range(0, len(todo), BATCH):
        part = todo.iloc[s:s + BATCH]
        wd = os.path.join(WORK, f"nncheck_{tag}_{s}")
        t0 = time.time()
        r = foldseek_pairs(part, db=DB, threads=threads, workdir=wd, fmt=FMT_FAST)
        dt = time.time() - t0
        t_total += dt
        os.system(f"rm -rf '{wd}'")
        cache = pd.concat([cache, r[[c for c in KEEP if c in r.columns]]]).drop_duplicates(["acc_a", "acc_b"])
        cache.to_parquet(CACHE, index=False)
        log(f"{tag}: batch {s // BATCH}: {len(part)} pairs in {dt:.0f} s")
    return cache, t_total, len(todo)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--threads", type=int, default=40)
    ap.add_argument("--stage", choices=["estimate", "run", "all"], default="all")
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    g = nn_protein_pairs()
    counts = g.groupby("cls").agg(n_protein_pairs=("acc_a", "size"), n_site_pairs=("n_site_pairs", "sum"))
    log(counts)
    cache = load_cache()
    unrel = g[g.cls == "unrelated"]
    rng = np.random.default_rng(SEED)
    timing_path = os.path.join(OUT, "timing.json")

    if a.stage in ("estimate", "all") and not os.path.exists(timing_path):
        known = unrel.merge(cache[["acc_a", "acc_b"]], how="left", indicator=True)
        fresh = known[known._merge == "left_only"]
        est = fresh.iloc[np.sort(rng.choice(len(fresh), ESTIMATE_N, replace=False))][["acc_a", "acc_b"]]
        cache, dt, n = align(est, cache, a.threads, "estimate")
        n_all = len(g[g.cls.isin(["unrelated", "remote_homolog", "same_fold_unclear"])]) + ORTHOLOG_N
        tim = {"estimate_pairs": n, "estimate_seconds": dt, "s_per_pair": dt / max(n, 1),
               "n_unrelated_pairs": len(unrel), "n_all_requested_pairs": n_all,
               "extrapolated_hours_unrelated": dt / max(n, 1) * len(unrel) / 3600,
               "extrapolated_hours_all": dt / max(n, 1) * n_all / 3600, "threads": a.threads, "db": DB}
        json.dump(tim, open(timing_path, "w"), indent=1)
        log(tim)
    if a.stage == "estimate":
        return
    tim = json.load(open(timing_path))
    full_unrel = tim["extrapolated_hours_unrelated"] <= MAX_HOURS
    rng = np.random.default_rng(SEED)
    sets = {}
    sets["unrelated"] = unrel if full_unrel else unrel.iloc[np.sort(rng.choice(len(unrel), UNRELATED_FALLBACK_N, replace=False))]
    sets["remote_homolog"] = g[g.cls == "remote_homolog"]
    sets["same_fold_unclear"] = g[g.cls == "same_fold_unclear"]
    orth = g[g.cls == "ortholog"]
    rng_o = np.random.default_rng(SEED)
    sets["ortholog"] = orth.iloc[np.sort(rng_o.choice(len(orth), min(ORTHOLOG_N, len(orth)), replace=False))]
    for cls in ["ortholog", "same_fold_unclear", "remote_homolog", "unrelated"]:
        cache, _, _ = align(sets[cls][["acc_a", "acc_b"]], cache, a.threads, cls)
    rows = []
    for cls, s in sets.items():
        m = s.merge(cache, on=["acc_a", "acc_b"], how="left")
        m["foldseek_hit"] = m.foldseek_hit.fillna(False).astype(bool)
        m.to_csv(os.path.join(OUT, f"pairs_{cls}.tsv"), sep="\t", index=False)
        k, n = int(m.foldseek_hit.sum()), len(m)
        h = k / n
        w = float(np.average(m.foldseek_hit, weights=m.n_site_pairs))
        rows.append({"class": cls, "sampled": cls == "ortholog" or (cls == "unrelated" and not full_unrel),
                     "n_protein_pairs_class": int(counts.loc[cls, "n_protein_pairs"]), "n_checked": n, "n_hit": k,
                     "hit_rate": h, "hit_rate_se": float(np.sqrt(h * (1 - h) / n)),
                     "hit_rate_site_weighted": w, "n_aligned": int(m.evalue.notna().sum())})
    rates = pd.DataFrame(rows)
    rates.to_csv(os.path.join(OUT, "rates.tsv"), sep="\t", index=False)
    log(rates.to_string())
    meta = json.load(open(P("results", "a2", "nn_meta.json")))
    raw = meta[UNRELATED_SHARE_RAW_KEY]
    r = rates.set_index("class")
    h_site = float(r.loc["unrelated", "hit_rate_site_weighted"])
    json.dump({"unrelated_share_top1_raw": raw, "full_unrelated": bool(full_unrel),
               "h_unrelated_protein_pairs": float(r.loc["unrelated", "hit_rate"]),
               "h_unrelated_site_weighted": h_site,
               "unrelated_share_top1_corrected": raw * (1 - h_site)},
              open(os.path.join(OUT, "corrected_share.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
