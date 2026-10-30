"""How often is the top-1 cross-protein neighbour reached through a NON-representative pocket row of the neighbour
site, and how far does knn_sim (rep row vs member row) differ from the rep-vs-rep fp32 cosine used for tau / E1?"""
import os

import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
s = pd.read_parquet(os.path.join(ROOT, "data/derived/sites.parquet"), columns=["accession", "member_rows", "rep_row"])
S = len(s); acc = pd.factorize(s.accession)[0]; rep = s.rep_row.to_numpy(np.int64)
ex = s[["member_rows"]].explode("member_rows")
row2site = np.empty(int(ex.member_rows.max()) + 1, np.int64)
row2site[ex.member_rows.to_numpy(np.int64)] = ex.index.to_numpy(np.int64)
I = np.load(os.path.join(ROOT, "data/large/knn_idx.npy"), mmap_mode="r")
V = np.load(os.path.join(ROOT, "data/large/knn_sim.npy"), mmap_mode="r")
X = np.load(os.path.join(ROOT, "data/large/fp16.npy"), mmap_mode="r")
nrow = np.empty(S, np.int64); nsim = np.empty(S, np.float32)
for a in range(0, S, 200_000):
    q = np.arange(a, min(S, a + 200_000))
    ii = np.asarray(I[rep[q]], np.int64); vv = np.asarray(V[rep[q]], np.float32)
    ok = acc[row2site[ii]] != acc[q][:, None]
    j = ok.argmax(1)
    nrow[q] = ii[q - a, j]; nsim[q] = vv[q - a, j]
nsite = row2site[nrow]
nonrep = nrow != rep[nsite]
print("top-1 neighbour via non-rep member row:", nonrep.mean(), "n =", int(nonrep.sum()))
rng = np.random.default_rng(0)
sel = rng.choice(np.nonzero(nonrep)[0], min(200_000, int(nonrep.sum())), replace=False)
a = X[rep[sel]].astype(np.float32); b = X[rep[nsite[sel]]].astype(np.float32)
c = (a * b).sum(1) / np.linalg.norm(a, axis=1) / np.linalg.norm(b, axis=1)
d = nsim[sel] - c
print("non-rep cases (seed-0 sample of %d): knn_sim - repcos  median %.3f  p90 %.3f  frac>0.1 %.3f" %
      (len(sel), np.median(d), np.percentile(d, 90), (d > 0.1).mean()))
