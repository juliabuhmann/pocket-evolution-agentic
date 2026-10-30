"""A1 step 1-2: align every pair of data/derived/a1_pairs.parquet, map each query site to the partner, record
site-equivalence, matched-site cosine, rank, shift-by-k control and a random-site cosine.

Per (pair, direction, query site a in A) one record:
  n_res, n_mapped        lining residues of a; how many fall on aligned (non-gap) positions of B
  jac, t_site            best Jaccard of mapped residues vs B's sites, and that B site (sites.parquet row; -1 none)
  jac_sp, jac_sm         same with mapped positions shifted by +SHIFT_K / -SHIFT_K (shift-by-k control)
  cos_best               fp32 cosine (fp16 vectors -> fp32) between a and the best-Jaccard B site (NaN if none)
  rank_best              1 + number of B sites with cosine to a strictly greater than cos_best
  n_t_sites              number of B sites
  cos_rand               cosine between a and one uniformly random B site (seed [SEED, pair_id, dir])
  ident                  identical aligned positions / shorter length (a1_core.identity)
Directions: 0 = A->B, 1 = B->A (both for all sets except `unrel`, where only the real protein is the query).

Output: data/derived/a1_site_records.parquet
Status: first attempt; not independently verified.
"""
import os
import sys
import time
from multiprocessing import Pool

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from a1_core import align, aln_to_map, best_match, identity, map_site  # noqa: E402

ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
DERIVED = os.path.join(ROOT, "data", "derived")
FP16 = os.path.join(ROOT, "data", "large", "fp16.npy")
FASTA_DIR = os.path.join(ROOT, "data", "ancestra", "inputs", "proteomes")
OUT = os.path.join(DERIVED, "a1_site_records.parquet")
SEED = 0              # PREREG seed 0 (primary)
SHIFT_K = 20          # A1 task: shift-by-k control, k = +-20 aa
N_PROC = 30           # <= 32 CPU processes (task constraint; Foldseek may share the node)
CHUNK = 1000

G = {}  # globals inherited by forked workers


def read_fasta_dir(d, keep):
    seqs = {}
    for f in sorted(os.listdir(d)):
        acc, buf = None, []
        for line in open(os.path.join(d, f)):
            if line.startswith(">"):
                if acc in keep:
                    seqs[acc] = "".join(buf)
                acc, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
        if acc in keep:
            seqs[acc] = "".join(buf)
    return seqs


def query(pair_id, d, acc_q, acc_t, m, len_t, fp, rows):
    sq, st = G["site_of"][acc_q], G["site_of"][acc_t]
    t_res = st[1]
    vq = np.asarray(fp[sq[2]], np.float32)
    vt = np.asarray(fp[st[2]], np.float32)
    C = vq @ vt.T  # [n_q, n_t] cosine (vectors are unit-norm in fp16; fp32 product)
    rng = np.random.default_rng([SEED, int(pair_id), d])
    rnd = rng.integers(0, len(t_res), len(sq[0]))
    for k, (srow, res) in enumerate(zip(sq[0], sq[1])):
        mp = map_site(res, m)
        j, bi = best_match(mp, t_res)
        jp, _ = best_match(map_site(res, m, SHIFT_K, len_t), t_res)
        jm, _ = best_match(map_site(res, m, -SHIFT_K, len_t), t_res)
        if bi >= 0:
            cb = float(C[k, bi]); rk = int((C[k] > C[k, bi]).sum()) + 1; ts = int(st[0][bi])
        else:
            cb, rk, ts = np.nan, -1, -1
        rows.append((pair_id, d, int(srow), len(res), len(mp), j, ts, jp, jm, cb, rk, len(t_res),
                     float(C[k, rnd[k]])))


def work(chunk):
    fp = G.get("fp")
    if fp is None:
        fp = G["fp"] = np.load(FP16, mmap_mode="r")
    rows, ids = [], []
    for pair_id, a, b, both in chunk:
        sa, sb = G["seq"][a], G["seq"][b]
        m_ab, m_ba, nid = aln_to_map(*align(sa, sb))
        ids.append((pair_id, identity(nid, len(sa), len(sb))))
        query(pair_id, 0, a, b, m_ab, len(sb), fp, rows)
        if both:
            query(pair_id, 1, b, a, m_ba, len(sa), fp, rows)
    return rows, ids


def main():
    t0 = time.time()
    pairs = pd.read_parquet(os.path.join(DERIVED, "a1_pairs.parquet"))
    accs = set(pairs.acc_a) | set(pairs.acc_b)
    sites = pd.read_parquet(os.path.join(DERIVED, "sites.parquet"), columns=["accession", "residues", "rep_row"])
    sites["row"] = np.arange(len(sites))
    sites = sites[sites.accession.isin(accs)]
    site_of = {}
    for acc, g in sites.groupby("accession", sort=False):
        site_of[acc] = (g.row.to_numpy(), [np.unique(np.asarray(r, np.int64)) for r in g.residues],
                        g.rep_row.to_numpy())
    G["site_of"] = site_of
    G["seq"] = read_fasta_dir(FASTA_DIR, accs)
    missing = accs - set(G["seq"])
    assert not missing, f"{len(missing)} accessions without sequence"
    # sanity: residues within sequence length
    bad = sum(int(r[-1] > len(G["seq"][a])) for a, (_, rs, _) in site_of.items() for r in rs if len(r))
    print(f"[a1] {len(pairs)} pairs, {len(site_of)} proteins, sites beyond sequence end: {bad}", flush=True)
    tasks = list(zip(pairs.pair_id.tolist(), pairs.acc_a.tolist(), pairs.acc_b.tolist(),
                     (pairs.pair_set != "unrel").tolist()))
    # longest pairs first spreads load; deterministic order
    L = (pairs.len_a * pairs.len_b).to_numpy()
    tasks = [tasks[i] for i in np.argsort(-L, kind="stable")]
    chunks = [tasks[i:i + CHUNK] for i in range(0, len(tasks), CHUNK)]
    rows, ids = [], []
    with Pool(N_PROC) as pool:
        for n, (r, i) in enumerate(pool.imap_unordered(work, chunks)):
            rows.extend(r); ids.extend(i)
            if n % 50 == 0:
                print(f"[a1] {n}/{len(chunks)} chunks, {time.time() - t0:.0f}s", flush=True)
    cols = ["pair_id", "dir", "q_site", "n_res", "n_mapped", "jac", "t_site", "jac_sp", "jac_sm", "cos_best",
            "rank_best", "n_t_sites", "cos_rand"]
    rec = pd.DataFrame(rows, columns=cols)
    idf = pd.DataFrame(ids, columns=["pair_id", "ident"])
    rec = rec.merge(idf, on="pair_id").sort_values(["pair_id", "dir", "q_site"]).reset_index(drop=True)
    for c in ["jac", "jac_sp", "jac_sm", "cos_best", "cos_rand", "ident"]:
        rec[c] = rec[c].astype(np.float32)
    rec.to_parquet(OUT, index=False)
    print(f"[a1] {len(rec)} site records -> {OUT} ({time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main()
