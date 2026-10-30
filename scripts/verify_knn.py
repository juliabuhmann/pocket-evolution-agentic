"""Check the GPU kNN output against a float32 numpy brute force on random query rows.

Checks: shapes; no self in neighbour lists; similarities sorted descending; recomputed float32 similarities of the
listed neighbours match the stored ones; the stored K-th similarity is >= the brute-force K-th similarity minus a
fp16 tolerance (i.e. no better neighbour was missed); overlap of neighbour sets with the brute force.
"""
import os
import sys

import numpy as np

OUT = os.path.join(os.path.dirname(__file__), "..", "data", "large")
SEED = 0
N_QUERY = 200
TOL = 2e-3  # fp16 matmul accumulation error budget on unit vectors of length 384

fp = np.load(f"{OUT}/fp16.npy")
idx = np.load(f"{OUT}/knn_idx.npy", mmap_mode="r")
sim = np.load(f"{OUT}/knn_sim.npy", mmap_mode="r")
n, k = idx.shape
assert n == len(fp), (n, len(fp))
norms = np.linalg.norm(fp[np.random.default_rng(SEED).integers(0, n, 1000)].astype(np.float32), axis=1)
print("norm range of 1000 random fingerprints", norms.min(), norms.max())

rng = np.random.default_rng(SEED)
q = rng.choice(n, N_QUERY, replace=False)
F = fp.astype(np.float32)
fails, overlaps = 0, []
for r in q:
    s = F @ F[r]
    s[r] = -np.inf
    top = np.argpartition(-s, k)[:k]
    kth_true = np.sort(s[top])[0]
    row_i, row_s = np.asarray(idx[r]), np.asarray(sim[r]).astype(np.float32)
    ok = (r not in row_i) and np.all(np.diff(row_s) <= TOL) and \
        np.allclose(s[row_i], row_s, atol=TOL) and row_s[-1] >= kth_true - TOL
    fails += not ok
    overlaps.append(len(set(top) & set(row_i)) / k)
print(f"queries={N_QUERY} fails={fails} mean_overlap={np.mean(overlaps):.4f} min_overlap={np.min(overlaps):.4f}")
sys.exit(1 if fails else 0)
