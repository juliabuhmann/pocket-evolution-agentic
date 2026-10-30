"""Independent verification of V1 (PREREG.md Addendum B) - first attempt, written without reading scripts/v1_orthogonal/.

Inputs used from the V1 run: only the pair IDs in results/v1_orthogonal/pairs.tsv.gz (set, q_site, top1_site,
t_site, rand_site, cluster); none of its scores, and none of its code or pocket cache.

1. Eligibility re-check (all sampled queries; first N_SHOW printed in detail):
   - top1_site == nn_pairs.npz b1[q]; class c1[q] == 'unrelated' (set U) or a homolog class (set H)
   - (q_site, t_site) is an A1 site record of an 'orth11' pair with jac >= SITE_EQUIV_JACCARD (site equivalence)
   - the ortholog site is outranked: recomputed from the query's representative-row top-200 kNN list
     (data/large/knn_idx.npy -> sites, same-protein dropped, first occurrence kept), rank of t_site != 1
   - rand_site: other protein than query, same site-volume quintile as top1, frozen classifier class 'unrelated'
2. Own pocket similarity: all heavy atoms of the lining residues (sites.parquet residues, AFDB v6 model of the
   site's first fragment). Score = Gaussian-overlap Tanimoto  O_AB / (O_AA + O_BB - O_AB),
   O_XY = sum_ij [type_i == type_j] exp(-|x_i - y_j|^2 / (2 KERNEL_SIGMA^2)), maximised over rigid transforms of B by
   soft (Gaussian-weighted, all-pairs) weighted-Kabsch EM with sigma annealing from many start rotations
   (4 proper PCA frames + N_RANDOM_ROT seeded random rotations). No residue correspondence, no sequence order.
   Variants: 'elem' (all heavy atoms typed by element C/N/O/S), 'geo' (all heavy atoms, untyped),
   'bb' (backbone N, CA, C, O + CB only, untyped: shape of the lining backbone, independent of residue identity
   apart from Gly lacking CB).
3. V1a = P(S_NN > S_RAND), V1b = P(S_ORTH > S_NN), ties counted 0.5; exact (Clopper-Pearson) CI on untied counts and
   cluster bootstrap (query root family, as given in pairs.tsv) CI.
Outputs: data/large/v1_verif/scores.tsv (per-pair scores), stdout summary used for VERIFICATION.txt.
"""
import gzip
import os
import sys
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy.spatial.transform import Rotation
from scipy.stats import beta

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "scripts", "sites"))
sys.path.insert(0, os.path.join(ROOT, "scripts", "a2"))
import common as S  # noqa: E402  AFDB v6 tar access
from common_a2 import CLASS_NAMES, VOLUME_QUANTILES, Sites, classify, load_classifier  # noqa: E402


def P(*a):
    return os.path.join(ROOT, *a)


SEED = 1                 # task instruction: random subsample with seed 1
N_U = 400                # queries from set U (unrelated top-1 NN); task asks >= 300
N_H = 200                # queries from set H (homolog top-1 NN), positive reference
N_SHOW = 30              # queries printed in detail for the eligibility hand check
SITE_EQUIV_JACCARD = 0.3  # PREREG SITE_EQUIV_JACCARD (also read by scripts/a1/a1_core.py)
KERNEL_SIGMA = 1.0       # Angstrom, scoring kernel width (chosen a priori, ~ bond length scale)
ANNEAL = [(3.0, 6), (2.0, 6), (1.5, 6), (1.0, 8)]  # (sigma, EM iterations) schedule for the optimiser
N_RANDOM_ROT = 40        # seeded random start rotations in addition to the 4 PCA frames
N_REFINE = 6             # best starts (after the first annealing stage) refined through the full schedule
N_BOOT = 2000
HOMOLOG_CLASSES = {"ortholog", "paralog_same_species", "paralog_between_species", "remote_homolog"}
ELEM = {"C": 0, "N": 1, "O": 2, "S": 3}
BB = {"N", "CA", "C", "O", "CB"}
OUT = P("data", "large", "v1_verif")


# ---------------------------------------------------------------- structures
_SITES = None
_STEM = None
_MODEL_CACHE = {}


def _tables():
    global _SITES, _STEM
    if _SITES is None:
        _SITES = pd.read_parquet(P("data", "derived", "sites.parquet"),
                                 columns=["accession", "taxid", "residues", "fragments"])
        h = pd.read_parquet(P("data", "derived", "hog_table.parquet"), columns=["accession", "species"])
        _STEM = dict(zip(h.accession, h.species))
        pr = pd.read_csv(P("data", "derived", "proteomes.tsv"), sep="\t")
        _STEM["__tax__"] = {int(t): f"{p}_{int(t)}" for p, t in zip(pr.proteome, pr.taxid)}
    return _SITES, _STEM


def parse_atoms(txt):
    """_atom_site loop of an AFDB mmCIF -> DataFrame(auth_seq_id, atom, element, x, y, z), heavy atoms only."""
    lines = txt.splitlines()
    cols, rows, inloop = [], [], False
    for ln in lines:
        if ln.startswith("_atom_site."):
            cols.append(ln.split(".", 1)[1].strip())
            inloop = True
            continue
        if inloop:
            if ln.startswith("ATOM") or ln.startswith("HETATM"):
                rows.append(ln.split())
            elif cols and rows and (ln.startswith("#") or ln.startswith("loop_") or ln.startswith("_")):
                break
    c = {n: i for i, n in enumerate(cols)}
    a = np.array(rows, dtype=object)
    df = pd.DataFrame({"res": a[:, c["auth_seq_id"]].astype(int), "atom": a[:, c["label_atom_id"]],
                       "el": a[:, c["type_symbol"]],
                       "x": a[:, c["Cartn_x"]].astype(float), "y": a[:, c["Cartn_y"]].astype(float),
                       "z": a[:, c["Cartn_z"]].astype(float)})
    return df[df.el != "H"]


def model_atoms(acc, frag, taxid):
    key = (acc, frag)
    if key not in _MODEL_CACHE:
        _, stem = _tables()
        st = stem.get(acc) or stem["__tax__"][int(taxid)]
        tar = S.tar_for_proteome(st)
        txt = S.read_model(tar, S.model_name(acc, frag))
        off = S.offset_of(S.model_ref(txt))
        df = parse_atoms(txt)
        df["upos"] = df.res + off  # UniProt numbering
        if len(_MODEL_CACHE) > 200:
            _MODEL_CACHE.clear()
        _MODEL_CACHE[key] = df
    return _MODEL_CACHE[key]


def pocket(site):
    s, _ = _tables()
    r = s.iloc[int(site)]
    df = model_atoms(r.accession, int(r.fragments[0]), r.taxid)
    df = df[df.upos.isin(set(int(x) for x in r.residues))]
    xyz = df[["x", "y", "z"]].to_numpy(float)
    el = df.el.map(lambda e: ELEM.get(e, 4)).to_numpy(int)
    bb = df.atom.isin(BB).to_numpy()
    return {"elem": (xyz, el), "geo": (xyz, np.zeros(len(xyz), int)), "bb": (xyz[bb], np.zeros(bb.sum(), int)),
            "nres": int(df.upos.nunique())}


# ---------------------------------------------------------------- similarity
ROT_RANDOM = Rotation.random(N_RANDOM_ROT, random_state=SEED).as_matrix()


def pca_frame(x):
    c = x - x.mean(0)
    _, v = np.linalg.eigh(c.T @ c)
    v = v[:, ::-1]
    if np.linalg.det(v) < 0:
        v[:, 2] *= -1
    return v


def overlap(a, ta, b, tb, sig):
    d2 = ((a[:, None, :] - b[None, :, :]) ** 2).sum(-1)
    return (np.exp(-d2 / (2 * sig * sig)) * (ta[:, None] == tb[None, :])).sum()


def em(a, ta, b0, tb, R, t, schedule):
    """Soft weighted-Kabsch EM: maximise sum_ij m_ij exp(-|a_i - (R b_j + t)|^2 / 2 s^2) over (R, t)."""
    m = (ta[:, None] == tb[None, :]).astype(float)
    for sig, n in schedule:
        for _ in range(n):
            b = b0 @ R.T + t
            d2 = ((a[:, None, :] - b[None, :, :]) ** 2).sum(-1)
            w = m * np.exp(-d2 / (2 * sig * sig))
            W = w.sum()
            if W < 1e-12:
                return R, t
            mua = w.sum(1) @ a / W
            mub = w.sum(0) @ b0 / W
            H = (b0 - mub).T @ w.T @ (a - mua)  # 3x3: sum_ij w_ij (b_j - mub)(a_i - mua)^T
            U, _, Vt = np.linalg.svd(H)
            dd = np.sign(np.linalg.det(Vt.T @ U.T))
            R = Vt.T @ np.diag([1, 1, dd]) @ U.T
            t = mua - mub @ R.T
    return R, t


def similarity(A, B):
    a, ta = A
    b, tb = B
    if len(a) < 3 or len(b) < 3:
        return np.nan
    ca, cb = a.mean(0), b.mean(0)
    fa, fb = pca_frame(a), pca_frame(b)
    starts = []
    for sx, sy in [(1, 1), (1, -1), (-1, 1), (-1, -1)]:  # 4 proper sign flips of the PCA frame
        F = fb @ np.diag([sx, sy, sx * sy])
        starts.append(fa @ F.T)
    starts += list(ROT_RANDOM)
    first = [ANNEAL[0]]
    cand = []
    for R0 in starts:
        R, t = em(a, ta, b, tb, R0, ca - cb @ R0.T, first)
        cand.append((overlap(a, ta, b @ R.T + t, tb, ANNEAL[0][0]), R, t))
    cand.sort(key=lambda z: -z[0])
    oaa = overlap(a, ta, a, ta, KERNEL_SIGMA)
    obb = overlap(b, tb, b, tb, KERNEL_SIGMA)
    best = 0.0
    for _, R, t in cand[:N_REFINE]:
        R, t = em(a, ta, b, tb, R, t, ANNEAL[1:])
        oab = overlap(a, ta, b @ R.T + t, tb, KERNEL_SIGMA)
        best = max(best, oab / (oaa + obb - oab))
    return best


def score_query(row):
    out = {"set": row["set"], "q_site": row["q_site"], "cluster": row["cluster"]}
    try:
        pq = pocket(row["q_site"])
        out["nres_Q"] = pq["nres"]
        for lab, col in [("NN", "top1_site"), ("ORTH", "t_site"), ("RAND", "rand_site")]:
            if pd.isna(row[col]) or int(row[col]) < 0:
                for v in ("elem", "geo", "bb"):
                    out[f"{v}_{lab}"] = np.nan
                continue
            pc = pocket(int(row[col]))
            out[f"nres_{lab}"] = pc["nres"]
            for v in ("elem", "geo", "bb"):
                out[f"{v}_{lab}"] = similarity(pq[v], pc[v])
    except Exception as e:  # record, do not hide
        out["error"] = repr(e)[:200]
    return out


# ---------------------------------------------------------------- eligibility
def eligibility(sub, sites):
    z = np.load(P("data", "large", "a2", "fallback", "nn_pairs.npz"))
    b1, c1 = z["b1"], z["c1"]
    rec = pd.read_parquet(P("data", "derived", "a1_site_records.parquet"), columns=["pair_id", "q_site", "t_site", "jac"])
    pairs = pd.read_parquet(P("data", "derived", "a1_pairs.parquet"), columns=["pair_id", "pair_set"])
    rec = rec[rec.q_site.isin(set(sub.q_site))].merge(pairs, on="pair_id")
    equiv = set(zip(rec[(rec.pair_set == "orth11") & (rec.jac >= SITE_EQUIV_JACCARD)].q_site,
                    rec[(rec.pair_set == "orth11") & (rec.jac >= SITE_EQUIV_JACCARD)].t_site))
    jac = {(q, t): j for q, t, j, ps in zip(rec.q_site, rec.t_site, rec.jac, rec.pair_set) if ps == "orth11"}
    knn = np.load(P("data", "large", "knn_idx.npy"), mmap_mode="r")
    q, nn, t, rn = (sub[c].to_numpy(np.int64) for c in ("q_site", "top1_site", "t_site", "rand_site"))
    has_r = rn >= 0
    clf = load_classifier()
    rcls = np.full(len(sub), -1, np.int8)
    rcls[has_r] = classify(clf, q[has_r], rn[has_r])
    nncls = classify(clf, q, nn)
    rows = []
    for i in range(len(sub)):
        nb = sites.row2site[np.asarray(knn[sites.rep_row[q[i]]], np.int64)]
        nb = nb[(nb >= 0) & (sites.prot[np.maximum(nb, 0)] != sites.prot[q[i]])]
        _, first = np.unique(nb, return_index=True)
        nb = nb[np.sort(first)]
        pos = np.where(nb == t[i])[0]
        rank = int(pos[0]) + 1 if len(pos) else -1
        rows.append({
            "q_site": q[i], "set": sub["set"].iloc[i],
            "nn_is_b1": bool(b1[q[i]] == nn[i]), "c1": CLASS_NAMES[c1[q[i]]], "nn_cls_reclass": CLASS_NAMES[nncls[i]],
            "knn_top1_is_nn": bool(len(nb) and nb[0] == nn[i]),
            "orth_jac": jac.get((q[i], t[i]), np.nan), "orth_equiv": (q[i], t[i]) in equiv,
            "orth_rank_recomp": rank, "orth_outranked": rank != 1,
            "orth_other_prot": bool(sites.prot[t[i]] != sites.prot[q[i]]),
            "rand_cls": CLASS_NAMES[rcls[i]] if has_r[i] else "none",
            "rand_vq_match": bool(has_r[i] and sites.vq[rn[i]] == sites.vq[nn[i]]),
            "rand_other_prot": bool(has_r[i] and sites.prot[rn[i]] != sites.prot[q[i]]),
        })
    e = pd.DataFrame(rows)
    want = np.where(e.set == "U_unrelatedNN", e.c1 == "unrelated", e.c1.isin(HOMOLOG_CLASSES))
    e["ok"] = (e.nn_is_b1 & want & e.orth_equiv & e.orth_other_prot & (e.set.ne("U_unrelatedNN") | e.orth_outranked)
               & ((e.rand_cls == "unrelated") & e.rand_vq_match & e.rand_other_prot | (e.rand_cls == "none")))
    return e


# ---------------------------------------------------------------- stats
def frac_ci(x, y, cl, rng):
    ok = ~(np.isnan(x) | np.isnan(y))
    x, y, cl = x[ok], y[ok], cl[ok]
    win = (x > y).astype(float) + 0.5 * (x == y)
    k, n = int((x > y).sum()), int((x != y).sum())
    lo = beta.ppf(0.025, k, n - k + 1) if k > 0 else 0.0
    hi = beta.ppf(0.975, k + 1, n - k) if k < n else 1.0
    uc = np.unique(cl)
    idx = {c: np.where(cl == c)[0] for c in uc}
    bs = []
    for _ in range(N_BOOT):
        pick = np.concatenate([idx[c] for c in rng.choice(uc, len(uc))])
        bs.append(win[pick].mean())
    return win.mean(), lo, hi, np.percentile(bs, 2.5), np.percentile(bs, 97.5), len(x), int((x == y).sum())


def main():
    os.makedirs(OUT, exist_ok=True)
    pairs = pd.read_csv(P("results", "v1_orthogonal", "pairs.tsv.gz"), sep="\t",
                        usecols=["set", "q_site", "top1_site", "t_site", "rand_site", "cluster"])  # IDs only
    pairs["rand_site"] = pairs.rand_site.fillna(-1).astype(np.int64)
    rng = np.random.default_rng(SEED)
    U = pairs[pairs.set == "U_unrelatedNN"]
    H = pairs[pairs.set == "H_homologNN"]
    sub = pd.concat([U.iloc[np.sort(rng.choice(len(U), N_U, replace=False))],
                     H.iloc[np.sort(rng.choice(len(H), N_H, replace=False))]]).reset_index(drop=True)
    sites = Sites()
    print(f"volume quintiles: {VOLUME_QUANTILES}", flush=True)
    e = eligibility(sub, sites)
    e.to_csv(os.path.join(OUT, "eligibility.tsv"), sep="\t", index=False)
    print("ELIGIBILITY (all sampled queries)")
    for s_, g in e.groupby("set"):
        print(f"  {s_}: n {len(g)}; all criteria ok {int(g.ok.sum())}; nn==b1 {int(g.nn_is_b1.sum())}; "
              f"c1 classes {g.c1.value_counts().to_dict()}; reclassified NN classes {g.nn_cls_reclass.value_counts().to_dict()}; "
              f"knn top1 == NN {int(g.knn_top1_is_nn.sum())}; orth site-equivalent {int(g.orth_equiv.sum())}; "
              f"orth outranked (recomputed) {int(g.orth_outranked.sum())}; rand classes {g.rand_cls.value_counts().to_dict()}; "
              f"rand vq match {int(g.rand_vq_match.sum())}")
    show = e[e.set == "U_unrelatedNN"].head(N_SHOW)
    print("HAND CHECK (first %d U queries)" % N_SHOW)
    print(show[["q_site", "nn_is_b1", "c1", "knn_top1_is_nn", "orth_jac", "orth_rank_recomp", "rand_cls",
                "rand_vq_match"]].to_string(index=False))

    _tables()
    with Pool(min(48, os.cpu_count())) as pool:
        res = pool.map(score_query, sub.to_dict("records"), chunksize=2)
    sc = pd.DataFrame(res)
    sc.to_csv(os.path.join(OUT, "scores.tsv"), sep="\t", index=False)
    n_err = int(sc["error"].notna().sum()) if "error" in sc else 0
    print(f"SCORING: {len(sc)} queries, errors {n_err}")
    if n_err:
        print(sc[sc["error"].notna()]["error"].value_counts().head().to_string())
    brng = np.random.default_rng(SEED)
    for s_, g in sc.groupby("set"):
        cl = g.cluster.to_numpy()
        for v in ("elem", "geo", "bb"):
            nn, orth, rand = (g[f"{v}_{x}"].to_numpy(float) for x in ("NN", "ORTH", "RAND"))
            a = frac_ci(nn, rand, cl, brng)
            b = frac_ci(orth, nn, cl, brng)
            c = frac_ci(orth, rand, cl, brng)
            print(f"  {s_} {v:4s}: V1a P(S_NN>S_RAND) {a[0]:.3f} [exact {a[1]:.3f},{a[2]:.3f}; boot {a[3]:.3f},{a[4]:.3f}] "
                  f"n {a[5]} ties {a[6]} | V1b P(S_ORTH>S_NN) {b[0]:.3f} [exact {b[1]:.3f},{b[2]:.3f}; boot "
                  f"{b[3]:.3f},{b[4]:.3f}] n {b[5]} ties {b[6]} | P(S_ORTH>S_RAND) {c[0]:.3f} | median S NN "
                  f"{np.nanmedian(nn):.3f} ORTH {np.nanmedian(orth):.3f} RAND {np.nanmedian(rand):.3f}")


if __name__ == "__main__":
    main()
