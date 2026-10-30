"""A3 step 2: PREREG A.6 fallback recheck - exhaustive pairwise Foldseek (scripts/homology/foldseek_pairs.py, 3Di+AA,
both directions, TM-score columns) on the protein pairs of
  (1) every unrelated experimental-label site pair with cos >= TAU_PRIMARY (E3 high cells; catalogue candidates),
  (2) every unrelated inferred-union site pair with cos >= TAU_PRIMARY sharing a specific ligand class (secondary
      catalogue candidates),
  (3) a seed-0 random sample of N_LOW unrelated experimental-label protein pairs with all site pairs < TAU_PRIMARY
      (hidden-homology rate in the low cells; sensitivity only, not in PREREG),
  (4) unrelated pairs in the high cells at TAU_99 / TAU_99.99 when --sens is given.
Results are cached per (acc_a, acc_b) in data/large/a3/foldseek_recheck.parquet (only new pairs are run).

Rule applied downstream (classify.py): E < FOLDSEEK_EVALUE => remote homolog; TM >= 0.5 => same-fold-unclear.
TM-score used: max(qtmscore, ttmscore) of the best Foldseek alignment (whole-chain models; normalised by either
chain length). This is a PROXY for the pre-registered pocket-domain TM-score (A.6/A.14) - deviation, see
DEVIATIONS.md / A3_summary.md. Using the max of the two normalisations is the conservative direction (more pairs
called same-fold).
Status: first attempt.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

from common_a3 import A2, LARGE, P, SEED, U, Labels, load_tau, log

sys.path.insert(0, P("scripts", "homology"))
from foldseek_pairs import foldseek_pairs  # noqa: E402

CACHE = f"{LARGE}/foldseek_recheck.parquet"
N_LOW = 3000       # low-cell hidden-homology sample (protein pairs), sensitivity only
THREADS = 12       # task allocation for pairwise Foldseek
CHUNK = 20000      # protein pairs per Foldseek call (cache written after each)


def acc_pairs(acc, a, b):
    x, y = acc[a], acc[b]
    sw = x > y
    lo, hi = np.where(sw, y, x), np.where(sw, x, y)
    return pd.DataFrame({"acc_a": lo, "acc_b": hi}).drop_duplicates()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sens", action="store_true")
    ap.add_argument("--max-pairs", type=int, default=400_000)
    args = ap.parse_args()
    tau = load_tau()["tau_cosine"]
    acc = pd.read_parquet(P("data", "derived", "sites.parquet"), columns=["accession"]).accession.to_numpy().astype(str)
    Lb = Labels()
    spec = Lb.any & ~Lb.nonspecific
    e = np.load(f"{LARGE}/pairs_exp.npz")
    ue = e["cls"] == U
    need = [acc_pairs(acc, e["a"][ue & (e["cos"] >= tau["primary"])], e["b"][ue & (e["cos"] >= tau["primary"])])
            .assign(src="exp_high")]
    h = np.load(f"{LARGE}/pairs_inf_high.npz")
    m = (h["cls"] == U) & (h["cos"] >= tau["primary"]) & ((spec[h["a"]] & spec[h["b"]]) != 0)
    need.append(acc_pairs(acc, h["a"][m], h["b"][m]).assign(src="inf_cat"))
    # low-cell sample: unrelated exp protein pairs none of whose site pairs reach tau
    lowp = acc_pairs(acc, e["a"][ue], e["b"][ue])
    hi_set = need[0][["acc_a", "acc_b"]]
    lowp = lowp.merge(hi_set, how="left", indicator=True)
    lowp = lowp[lowp._merge == "left_only"].drop(columns="_merge")
    need.append(lowp.sample(n=min(N_LOW, len(lowp)), random_state=SEED).assign(src="exp_low_sample"))
    if args.sens:
        for k in ("sens_99", "sens_99.99"):
            mm = ue & (e["cos"] >= tau[k])
            need.append(acc_pairs(acc, e["a"][mm], e["b"][mm]).assign(src=f"exp_high_{k}"))
    need = pd.concat(need, ignore_index=True)
    srcs = need.groupby(["acc_a", "acc_b"]).src.agg(lambda s: ",".join(sorted(set(s)))).reset_index()
    log("protein pairs needed", len(srcs), srcs.src.value_counts().to_dict())
    done = pd.read_parquet(CACHE) if os.path.exists(CACHE) else None
    todo = srcs if done is None else srcs.merge(done[["acc_a", "acc_b"]], how="left", indicator=True) \
        .query("_merge == 'left_only'").drop(columns="_merge")
    # order: exp_high first (needed by E3), then catalogue, then the rest
    pri = todo.src.str.contains("exp_high").astype(int) * 4 + todo.src.str.contains("inf_cat").astype(int) * 2 \
        + todo.src.str.contains("exp_low").astype(int)
    todo = todo.assign(pri=pri).sort_values("pri", ascending=False).head(args.max_pairs)
    log("to run", len(todo))
    for s in range(0, len(todo), CHUNK):
        chunk = todo.iloc[s:s + CHUNK]
        wd = f"{LARGE}/fs_work_{s}"
        r = foldseek_pairs(chunk[["acc_a", "acc_b"]], threads=THREADS, workdir=wd)
        for c in ("evalue", "bits", "alntmscore", "qtmscore", "ttmscore", "prob"):
            r[c] = pd.to_numeric(r[c], errors="coerce")  # occasional non-numeric TM fields in convertalis output
        r["tm_max"] = r[["qtmscore", "ttmscore"]].max(axis=1)
        done = r if done is None else pd.concat([done, r], ignore_index=True)
        done.to_parquet(CACHE, index=False)
        os.system(f"rm -rf {wd}")
        log("done", s + len(chunk), "/", len(todo), "hits", int(r.foldseek_hit.sum()), "tm>=0.5",
            int((r.tm_max >= 0.5).sum()))
    srcs.to_parquet(f"{LARGE}/foldseek_recheck_sources.parquet", index=False)


if __name__ == "__main__":
    main()
