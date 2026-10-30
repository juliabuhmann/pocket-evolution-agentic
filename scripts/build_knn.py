"""Exact all-vs-all top-K cosine neighbours of the tier-1 atlas pockets, on GPU.

Step 1 (--extract): read pockets/tier1/*.parquet -> data/large/pocket_meta.parquet (metadata, row order = matrix row)
                    and data/large/fp16.npy (N x 384 float16, unit-norm fingerprints as stored in the atlas).
Step 2 (default):   for each pocket, the K most similar pockets (self excluded) -> data/large/knn_idx.npy (int32),
                    data/large/knn_sim.npy (float16). One process per GPU over a slice of query rows; merged after.

Not yet verified: correctness is checked by scripts/verify_knn.py (brute force on a random subset).
"""
import argparse
import glob
import os

import numpy as np

import sys  # noqa: E402
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # scripts/
from project_paths import env_path  # noqa: E402  (external data locations; see config/paths.example.env)
ATLAS = env_path("ATLAS_DIR")
OUT = os.path.join(os.path.dirname(__file__), "..", "data", "large")
META_COLS = ["pocket_id", "accession", "fragment", "taxid", "organism", "burrow_score", "volume_A3",
             "site_volume_A3", "n_points", "plddt_mean", "residues", "center_x", "center_y", "center_z"]


def extract():
    import pyarrow.parquet as pq
    import pandas as pd
    files = sorted(glob.glob(f"{ATLAS}/pockets/tier1/*.parquet"))
    metas, fps, methods = [], [], set()
    for f in files:
        t = pq.read_table(f, columns=META_COLS + ["fingerprint"])
        md = pq.read_schema(f).metadata or {}
        methods.add(md.get(b"pocketcompare", b"")[:200])
        metas.append(t.drop(["fingerprint"]).to_pandas())
        fps.append(np.asarray(t["fingerprint"].combine_chunks().flatten()).reshape(-1, 384).astype(np.float16))
    # all files must carry the same method record (POCKETOME.md: only compare same-method fingerprints)
    assert len(methods) == 1, f"mixed method records: {len(methods)}"
    meta = pd.concat(metas, ignore_index=True)
    fp = np.concatenate(fps)
    assert len(meta) == len(fp) and meta.pocket_id.is_unique
    os.makedirs(OUT, exist_ok=True)
    meta.to_parquet(f"{OUT}/pocket_meta.parquet")
    np.save(f"{OUT}/fp16.npy", fp)
    with open(f"{OUT}/method_record.txt", "wb") as fh:
        fh.write(next(iter(methods)))
    print(len(meta), "pockets from", len(files), "files")


def knn_slice(gpu, n_gpu, k, batch):
    import torch
    fp = np.load(f"{OUT}/fp16.npy")
    n = len(fp)
    dev = torch.device(f"cuda:{gpu}")
    db = torch.from_numpy(fp).to(dev)
    lo, hi = gpu * n // n_gpu, (gpu + 1) * n // n_gpu
    idx_out = np.empty((hi - lo, k), np.int32)
    sim_out = np.empty((hi - lo, k), np.float16)
    for s in range(lo, hi, batch):
        e = min(s + batch, hi)
        sims = db[s:e] @ db.T  # fp16 matmul, cosine since rows are unit-norm
        sims[torch.arange(e - s, device=dev), torch.arange(s, e, device=dev)] = -2  # drop self
        v, i = torch.topk(sims, k, dim=1)  # fp16 topk: avoids a 2x fp32 copy of the batch x N matrix
        idx_out[s - lo:e - lo] = i.cpu().numpy()
        sim_out[s - lo:e - lo] = v.cpu().numpy().astype(np.float16)
    np.save(f"{OUT}/knn_idx.part{gpu}.npy", idx_out)
    np.save(f"{OUT}/knn_sim.part{gpu}.npy", sim_out)


def merge(n_gpu):
    for name in ("idx", "sim"):
        parts = [np.load(f"{OUT}/knn_{name}.part{g}.npy") for g in range(n_gpu)]
        np.save(f"{OUT}/knn_{name}.npy", np.concatenate(parts))
        for g in range(n_gpu):
            os.remove(f"{OUT}/knn_{name}.part{g}.npy")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--extract", action="store_true")
    ap.add_argument("--gpu", type=int)
    ap.add_argument("--n-gpu", type=int, default=4)
    ap.add_argument("--k", type=int, default=200)
    ap.add_argument("--batch", type=int, default=1024)
    ap.add_argument("--merge", action="store_true")
    a = ap.parse_args()
    if a.extract:
        extract()
    elif a.merge:
        merge(a.n_gpu)
    else:
        knn_slice(a.gpu, a.n_gpu, a.k, a.batch)
