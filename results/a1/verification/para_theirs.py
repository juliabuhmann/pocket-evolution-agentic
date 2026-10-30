"""Run verifier site-equivalence code on a seed-0 sample of 12,000 of the A1 agent's paralog units (sampling check)."""
import pandas as pd, numpy as np
from multiprocessing import Pool
import verify_a1 as V
N = 12000
if __name__ == "__main__":
    p = pd.read_parquet(f"{V.ROOT}/data/derived/a1_pairs.parquet")
    p = p[p.pair_set == "para"].sample(N, random_state=V.SEED)
    tasks = [("para_theirs", a, b, r) for a, b, r in zip(p.acc_a.astype(str), p.acc_b.astype(str), p.split_rank.astype(str))]
    with Pool(V.NPROC) as pool:
        res = [r for c in pool.imap_unordered(V.work, tasks, chunksize=50) for r in c]
    df = pd.DataFrame(res, columns=["kind","qacc","pacc","split_rank","ident","lenratio","site_id","bestJ","bestJ_strict","J_plus","J_minus","match_cos","n_mapped"])
    df["fam"] = df.qacc.map(dict(zip(p.acc_a.astype(str), p.family_a)) | dict(zip(p.acc_b.astype(str), p.family_b)))
    df.to_parquet(f"{V.OUT}/verify_para_theirs.parquet"); print("done", len(df))
