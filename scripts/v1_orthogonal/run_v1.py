"""V1 (PREREG.md Addendum B): fingerprint-independent pocket similarity of nearest-neighbour pairs.

Status: first attempt, not independently verified. Post hoc relative to the original pre-registration.

Query sets (from the A2Y task-2 records, results/a2y/t2_records.tsv.gz: a seed-0 sample of sites with a
site-equivalent 1:1-ortholog site t_site, its rank among the query's cross-protein neighbours, and the A2 top-1
cross-protein neighbour top1_site with its class):
  U ("Addendum B set"): top-1 NN class 'unrelated' AND the ortholog site ranked below it (rank != 1).
  H (positive reference): top-1 NN class in the homolog classes (ortholog, paralogs, remote homolog).
Each set: seed-0 sample of up to N_QUERIES.
Comparators per query: NN = A2 top-1 site; ORTH = A2Y ortholog site; RAND = random site in another protein with the
same site-volume quintile as the NN (quintiles as in scripts/a2/common_a2.Sites, PREREG A.2), classified 'unrelated'
to the query by the frozen A2 fallback classifier (first unrelated of seed-0 candidate draws).
Pockets: lining residues of data/derived/sites.parquet (UniProt numbering) mapped to the representative pocket's AFDB
v6 model (fragment offsets data/derived/fragment_offsets.tsv), read from the v6 tars via the atlas tar_index.
Scores: scripts/v1_orthogonal/pocketsim.py (S_sup primary, S_pm secondary; declared in README.md before running).
Statistics (Addendum B): V1a sign test on S_NN vs S_RAND (ties dropped), exact Clopper-Pearson 95 % CI;
V1b fraction S_ORTH > S_NN (ties count as not greater) with 95 % cluster bootstrap CI (query Ancestra root family,
as in A2Y; N_BOOT, seed 0). Interpretation rule applied verbatim to the primary score of set U.
Outputs: results/v1_orthogonal/ (pairs.tsv.gz, stats.tsv, summary.json, v1_scores.png, SUMMARY.txt);
intermediate pockets in data/large/v1/.
Run: .venv/bin/python scripts/v1_orthogonal/run_v1.py
"""
from __future__ import annotations

import importlib.util
import json
import os
import pickle
import re
import sys
import time
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy.stats import binomtest, spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
P = lambda *a: os.path.join(ROOT, *a)  # noqa: E731
sys.path.insert(0, HERE)
import pocketsim as ps  # noqa: E402

sys.path.insert(0, P("scripts", "a2"))
import common_a2 as ca2  # noqa: E402  (frozen classifier, Sites with volume quintiles)

_spec = importlib.util.spec_from_file_location("sites_common", P("scripts", "sites", "common.py"))
sc = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(sc)  # AFDB v6 tar access

SEED = 0                      # Addendum B: seed 0
N_QUERIES = 2000              # task: up to ~2,000 queries per set
N_RAND_CAND = 40              # candidate random sites drawn per query before classification
N_BOOT = ca2.N_BOOT           # PREREG BOOTSTRAP (1,000)
N_PROC = 30
T2 = P("results", "a2y", "t2_records.tsv.gz")
OUT = P("results", "v1_orthogonal")
LARGE = P("data", "large", "v1")
UNRELATED = ca2.CLASS_NAMES.index("unrelated")
HOMOLOG_CLASSES = ["ortholog", "paralog_same_species", "paralog_between_species", "remote_homolog"]
V1B_HI, V1B_LO = 0.8, 0.5     # Addendum B frozen V1b thresholds
os.makedirs(OUT, exist_ok=True); os.makedirs(LARGE, exist_ok=True)
log = ca2.log


# ---- sampling ----------------------------------------------------------------------------------------------------
def sample_queries():
    t2 = pd.read_csv(T2, sep="\t")
    U = t2[(t2.top1_cls == "unrelated") & (t2["rank"] != 1) & (t2.top1_site != t2.t_site)]
    H = t2[t2.top1_cls.isin(HOMOLOG_CLASSES)]
    out = []
    for name, d in [("U_unrelatedNN", U), ("H_homologNN", H)]:
        log(f"set {name}: eligible {len(d):,}")
        d = d.sample(n=min(N_QUERIES, len(d)), random_state=SEED).copy()
        d["set"] = name; d["n_eligible"] = len(U) if name.startswith("U") else len(H)
        out.append(d)
    return pd.concat(out, ignore_index=True)


def pick_random(q, nn, S, clf, seed=SEED):
    """Per query: candidate sites with vq == vq[nn] in another protein, classified unrelated to q (ordered list)."""
    rng = np.random.default_rng(seed)
    by_q = {k: np.nonzero(S.vq == k)[0] for k in np.unique(S.vq)}
    A, B, I = [], [], []
    for i, (qq, bb) in enumerate(zip(q, nn)):
        pool = by_q[S.vq[bb]]
        c = pool[rng.integers(0, len(pool), N_RAND_CAND)]
        c = c[S.prot[c] != S.prot[qq]]
        A.append(np.full(len(c), qq)); B.append(c); I.append(np.full(len(c), i))
    A, B, I = map(np.concatenate, (A, B, I))
    cls = ca2.classify(clf, A, B)
    ok = cls == UNRELATED
    cands = [[] for _ in range(len(q))]
    for i, b in zip(I[ok], B[ok]):
        cands[i].append(int(b))
    return cands


# ---- structures --------------------------------------------------------------------------------------------------
def _load_protein(args):
    """(accession, proteome, [(site_idx, fragment, offset, residues)]) -> {site_idx: pocket or None}."""
    acc, proteome, items = args
    out = {}
    try:
        tar = sc.tar_for_proteome(proteome)
    except Exception:
        return {s: None for s, *_ in items}
    cache = {}
    for s, frag, off, res in items:
        try:
            if frag not in cache:
                cache[frag] = ps.parse_cif_atoms(sc.read_model(tar, sc.model_name(acc, frag)))
            out[s] = ps.pocket_from_residues(cache[frag], [int(r) - off for r in res])
        except Exception:
            out[s] = None
    return out


def load_pockets(site_idx):
    cache_f = os.path.join(LARGE, "pockets.pkl")
    have = pickle.load(open(cache_f, "rb")) if os.path.exists(cache_f) else {}
    need = sorted(set(int(x) for x in site_idx) - set(have))
    if need:
        s = pd.read_parquet(P("data", "derived", "sites.parquet"), columns=["accession", "rep_pocket_id", "residues"])
        prot = pd.read_csv(sc.PROTEINS_TSV, sep="\t", usecols=["accession", "proteome"])
        prot = dict(zip(prot.accession, prot.proteome))
        fo = pd.read_csv(P("data", "derived", "fragment_offsets.tsv"), sep="\t")
        offs = {(a, int(f)): int(o) for a, f, o in zip(fo.accession, fo.fragment, fo.offset)}
        jobs = {}
        for i in need:
            acc = s.accession.iat[i]
            frag = int(re.search(r"-F(\d+)-model_v\d+:", s.rep_pocket_id.iat[i]).group(1))
            jobs.setdefault(acc, []).append((i, frag, offs.get((acc, frag), 0), list(s.residues.iat[i])))
        args = [(a, prot.get(a, ""), it) for a, it in jobs.items()]
        log(f"extracting pockets of {len(need):,} sites from {len(args):,} models")
        with Pool(N_PROC) as pool:
            for d in pool.imap_unordered(_load_protein, args, chunksize=4):
                have.update(d)
        pickle.dump(have, open(cache_f, "wb"))
    return have


# ---- scoring -----------------------------------------------------------------------------------------------------
_POCK = {}


def _init(pockets):
    global _POCK
    _POCK = pockets


def _score(pair):
    a, b = pair
    A, B = _POCK.get(a), _POCK.get(b)
    if A is None or B is None:
        return (np.nan, np.nan)
    r = ps.all_scores(A, B, SEED)
    return (r["S_sup"], r["S_pm"])


def fp_cos(S, a, b):
    fp = np.load(P("data", "large", "fp16.npy"), mmap_mode="r")
    rows = np.unique(np.r_[S.rep_row[a], S.rep_row[b]])
    X = {r: np.asarray(fp[r], np.float32) for r in rows}
    out = np.empty(len(a), np.float32)
    for k, (i, j) in enumerate(zip(S.rep_row[a], S.rep_row[b])):
        x, y = X[i], X[j]
        out[k] = x @ y / (np.linalg.norm(x) * np.linalg.norm(y))
    return out


# ---- statistics --------------------------------------------------------------------------------------------------
def boot_frac(ok, valid, cluster, seed=SEED, n_boot=N_BOOT):
    ok = ok[valid].astype(float); cl = pd.factorize(cluster[valid])[0]
    K = np.bincount(cl, ok); N = np.bincount(cl).astype(float)
    rng = np.random.default_rng(seed)
    W = np.stack([np.bincount(rng.integers(0, len(K), len(K)), minlength=len(K)) for _ in range(n_boot)])
    B = (W @ K) / np.maximum(W @ N, 1)
    return float(ok.mean()), float(np.percentile(B, 2.5)), float(np.percentile(B, 97.5)), int(len(K))


def stats_for(d, score):
    r = {}
    nn, rd, orr = d[f"{score}_NN"].to_numpy(), d[f"{score}_RAND"].to_numpy(), d[f"{score}_ORTH"].to_numpy()
    v = ~np.isnan(nn) & ~np.isnan(rd)
    pos, neg = int((nn[v] > rd[v]).sum()), int((nn[v] < rd[v]).sum())
    bt = binomtest(pos, pos + neg, 0.5)
    ci = bt.proportion_ci(0.95, method="exact")
    bp = boot_frac(nn > rd, v & (nn != rd), d.cluster.to_numpy())
    r.update(V1a_n=int(v.sum()), V1a_pos=pos, V1a_neg=neg, V1a_ties=int(v.sum()) - pos - neg,
             V1a_P=pos / max(pos + neg, 1), V1a_CI_lo=ci.low, V1a_CI_hi=ci.high, V1a_pvalue=bt.pvalue,
             V1a_clusterboot_lo=bp[1], V1a_clusterboot_hi=bp[2])
    w = ~np.isnan(nn) & ~np.isnan(orr)
    f, lo, hi, ncl = boot_frac(orr > nn, w, d.cluster.to_numpy())
    r.update(V1b_n=int(w.sum()), V1b_frac=f, V1b_CI_lo=lo, V1b_CI_hi=hi, V1b_ties=int((orr[w] == nn[w]).sum()),
             V1b_clusters=ncl, frac_ORTH_gt_RAND=float((orr[w & ~np.isnan(rd)] > rd[w & ~np.isnan(rd)]).mean()))
    for c in ["NN", "ORTH", "RAND"]:
        x = d[f"{score}_{c}"].dropna()
        r[f"median_{c}"] = float(x.median()); r[f"q25_{c}"] = float(x.quantile(.25)); r[f"q75_{c}"] = float(x.quantile(.75))
    return r


def correlations(d, score):
    rows = []
    long = pd.concat([pd.DataFrame({"set": d.set, "cmp": c, "S": d[f"{score}_{c}"], "cos": d[f"cos_{c}"]})
                      for c in ["NN", "ORTH", "RAND"]]).dropna()
    for (st, cmp_), g in list(long.groupby(["set", "cmp"])) + [(("all", "pooled"), long)] + \
            [((st, "pooled"), g) for st, g in long.groupby("set")]:
        rho = spearmanr(g.S, g.cos)
        rows.append(dict(score=score, set=st, comparator=cmp_, n=len(g), spearman_rho=rho.statistic, p=rho.pvalue))
    return rows


def verdicts(r):
    a = ("SUPPORTED: unrelated NN pairs are geometrically similar beyond chance by an independent measure "
         "('crowding is real geometry')") if (r["V1a_P"] > 0.5 and r["V1a_CI_lo"] > 0.5) else \
        "NOT SUPPORTED: P(S_NN > S_RAND) is not > 0.5 with a 95 % CI excluding 0.5"
    f = r["V1b_frac"]
    b = ("'ortholog outranked' attributed mainly to fingerprint resolution" if f >= V1B_HI else
         "'ortholog outranked' attributed to genuine geometric degeneracy" if f <= V1B_LO else "mixed")
    return a, b


def plot(d, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    cols = {"NN": "#c0504d", "ORTH": "#4f81bd", "RAND": "#9b9b9b"}
    labels = {"U_unrelatedNN": "U: unrelated top-1 NN", "H_homologNN": "H: homolog top-1 NN"}
    pos = 0; ticks = []
    for st in ["U_unrelatedNN", "H_homologNN"]:
        g = d[d.set == st]
        for c in ["NN", "ORTH", "RAND"]:
            x = g[f"S_sup_{c}"].dropna()
            b = ax[0].boxplot(x, positions=[pos], widths=0.7, patch_artist=True, showfliers=False)
            b["boxes"][0].set_facecolor(cols[c]); b["medians"][0].set_color("k")
            pos += 1
        ticks.append((pos - 2, labels[st])); pos += 1
    ax[0].set_xticks([t for t, _ in ticks]); ax[0].set_xticklabels([l for _, l in ticks])
    ax[0].set_ylabel("S_sup (superposition score)")
    ax[0].legend([plt.Rectangle((0, 0), 1, 1, fc=cols[c]) for c in cols], ["top-1 NN", "ortholog site", "random unrelated"],
                 frameon=False, fontsize=8)
    for c in ["RAND", "ORTH", "NN"]:
        ax[1].scatter(d[f"cos_{c}"], d[f"S_sup_{c}"], s=3, alpha=0.3, color=cols[c], label=c)
    ax[1].set_xlabel("fingerprint cosine"); ax[1].set_ylabel("S_sup")
    ax[1].legend(frameon=False, fontsize=8, markerscale=4)
    fig.suptitle("V1: fingerprint-independent pocket similarity (first attempt, not verified)", fontsize=10)
    fig.tight_layout(); fig.savefig(path, dpi=150); plt.close(fig)


def main():
    t0 = time.time()
    d = sample_queries()
    clf = ca2.load_classifier()
    S = ca2.Sites(clf)
    q, nn = d.q_site.to_numpy(np.int64), d.top1_site.to_numpy(np.int64)
    log("drawing random unrelated comparators")
    cands = pick_random(q, nn, S, clf)
    need = set(q) | set(nn) | set(d.t_site.astype(int)) | {c for cs in cands for c in cs[:5]}
    pockets = load_pockets(sorted(need))
    rand = np.array([next((c for c in cs[:5] if pockets.get(c) is not None), cs[0] if cs else -1) for cs in cands])
    d["rand_site"] = rand
    d["n_rand_unrelated_cands"] = [len(c) for c in cands]
    d["cluster"] = S.root_family[q]
    assert (S.vq[rand[rand >= 0]] == S.vq[nn[rand >= 0]]).all()
    for c, col in [("NN", "top1_site"), ("ORTH", "t_site"), ("RAND", "rand_site")]:
        b = d[col].to_numpy(np.int64)
        d[f"cos_{c}"] = np.where(b >= 0, fp_cos(S, q, np.maximum(b, 0)), np.nan)
        d[f"nres_{c}"] = [len(pockets[x]["t"]) if pockets.get(x) is not None else 0 for x in b]
    d["nres_Q"] = [len(pockets[x]["t"]) if pockets.get(x) is not None else 0 for x in q]
    pairs = sorted({(int(a), int(b)) for c in ["top1_site", "t_site", "rand_site"]
                    for a, b in zip(q, d[c]) if b >= 0})
    log(f"scoring {len(pairs):,} pairs")
    with Pool(N_PROC, initializer=_init, initargs=(pockets,)) as pool:
        res = dict(zip(pairs, pool.map(_score, pairs, chunksize=8)))
    for c, col in [("NN", "top1_site"), ("ORTH", "t_site"), ("RAND", "rand_site")]:
        r = [res.get((int(a), int(b)), (np.nan, np.nan)) for a, b in zip(q, d[col])]
        d[f"S_sup_{c}"] = [x[0] for x in r]; d[f"S_pm_{c}"] = [x[1] for x in r]
    keep = ["set", "n_eligible", "q_site", "top1_site", "top1_cls", "t_site", "rank", "ident", "rand_site",
            "n_rand_unrelated_cands", "cluster"] + [c for c in d.columns if c.startswith(("cos_", "nres_", "S_"))]
    d[keep].to_csv(os.path.join(OUT, "pairs.tsv.gz"), sep="\t", index=False, float_format="%.5f")

    st_rows, corr_rows, summ = [], [], {}
    for score in ["S_sup", "S_pm"]:
        for st, g in d.groupby("set", sort=False):
            r = stats_for(g, score)
            r.update(score=score, set=st, n_queries=len(g), n_eligible=int(g.n_eligible.iat[0]),
                     primary=score == "S_sup")
            st_rows.append(r)
        corr_rows += correlations(d, score)
    stats = pd.DataFrame(st_rows)
    lead = ["score", "set", "primary", "n_eligible", "n_queries"]
    stats = stats[lead + [c for c in stats.columns if c not in lead]]
    stats.to_csv(os.path.join(OUT, "stats.tsv"), sep="\t", index=False, float_format="%.4g")
    corr = pd.DataFrame(corr_rows)
    corr.to_csv(os.path.join(OUT, "correlation_S_vs_cosine.tsv"), sep="\t", index=False, float_format="%.4g")
    prim = stats[(stats.score == "S_sup") & (stats.set == "U_unrelatedNN")].iloc[0].to_dict()
    va, vb = verdicts(prim)
    summ = {"primary_U": prim, "verdict_V1a": va, "verdict_V1b": vb,
            "all_stats": stats.to_dict("records"), "correlations": corr.to_dict("records"),
            "n_missing_random": int((d.rand_site < 0).sum()), "runtime_s": time.time() - t0}
    ca2.write_json(summ, os.path.join(OUT, "summary.json"))
    plot(d, os.path.join(OUT, "v1_scores.png"))
    log(stats.T.to_string()); log(va); log(vb)
    log(corr.to_string())


if __name__ == "__main__":
    main()
