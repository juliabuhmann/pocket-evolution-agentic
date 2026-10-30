#!/usr/bin/env python
"""Why does whole-chain pairwise Foldseek detect few annotation-defined remote-homolog pairs?

Two sets of protein pairs classified remote_homolog by A2/A3 (scripts/orthology/classify.py):
  NN     : top-1 NN remote_homolog pairs (results/a2/nn_foldseek_check/pairs_remote_homolog.tsv) - seed-0 sample of
           SAMPLE_N, re-aligned here with residue ranges
  RANDOM : random cross-protein site pairs classified remote_homolog in the A2 null sample
           (data/large/a2/<MODE>/null_seed0.npz, cls == remote_homolog) - seed-0 sample of SAMPLE_N site pairs
           (the A3 positive check of 300 pairs drew from this kind of universe)
For each pair: which annotation layers are shared (scripts/homology/pairs.HomologyIndex flags + pocket-domain CATH
superfamily from data/derived/site_domains.parquet), how many ECOD good domains each protein has, and whether the
best Foldseek alignment (E-value-best, any E) overlaps, in the query, an ECOD domain of an H-group shared with the
target ("aligned on the shared domain"). Hit = E < FOLDSEEK_EVALUE.
Outputs: results/a2/nn_foldseek_check/diagnosis_{pairs.parquet, by_layer.tsv, by_domains.tsv, summary.json}

Status: first attempt.
"""
import json
import os
import sys

import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
P = lambda *a: os.path.join(ROOT, *a)  # noqa: E731
sys.path.insert(0, P("scripts", "homology"))
from foldseek_pairs import foldseek_pairs  # noqa: E402
from pairs import HomologyIndex  # noqa: E402
from nn_foldseek_check import CLASS_NAMES, DB, MODE, OUT, WORK, SEED  # noqa: E402

SAMPLE_N = 20_000
FOLDSEEK_EVALUE = 1e-3  # PREREG
FMT_POS = "query,target,evalue,bits,prob,fident,alnlen,qstart,qend,tstart,tend,qlen,tlen"
REMOTE = CLASS_NAMES.index("remote_homolog")
PROTEIN_FLAGS = ["shared_panther", "shared_cog", "shared_pfam_clan", "shared_supfam", "shared_gene3d",
                 "shared_ecod_h", "same_afdb_cluster"]


def parse_ranges(r):
    out = []
    for seg in str(r).split(","):
        if "-" in seg:
            a, b = seg.rsplit("-", 1)
            try:
                out.append((int(a), int(b)))
            except ValueError:
                pass
    return out


def main():
    rng = np.random.default_rng(SEED)
    acc = pd.read_parquet(P("data", "derived", "sites.parquet"), columns=["accession"]).accession.to_numpy()
    sd = pd.read_parquet(P("data", "derived", "site_domains.parquet"), columns=["pocket_cath", "pocket_cath_level"])
    site_sf = np.where(sd.pocket_cath_level.to_numpy() == "H", sd.pocket_cath.to_numpy(), None)

    # RANDOM universe
    z = np.load(P("data", "large", "a2", MODE, "null_seed0.npz"))
    idx = np.nonzero(z["cls"] == REMOTE)[0]
    idx = np.sort(rng.choice(idx, min(SAMPLE_N, len(idx)), replace=False))
    sa, sb = z["a"][idx].astype(np.int64), z["b"][idx].astype(np.int64)
    rnd = pd.DataFrame({"set": "random", "sa": sa, "sb": sb})
    # NN universe (site pairs from nn_pairs restricted to remote_homolog; one site pair per protein pair)
    nn = np.load(P("data", "large", "a2", MODE, "nn_pairs.npz"))
    m = nn["c1"] == REMOTE
    nnd = pd.DataFrame({"set": "nn", "sa": nn["q1"][m], "sb": nn["b1"][m]})
    d = pd.concat([rnd, nnd], ignore_index=True)
    a, b = acc[d.sa], acc[d.sb]
    d["acc_a"], d["acc_b"] = np.where(a < b, a, b), np.where(a < b, b, a)
    d["site_same_cath_sf"] = (site_sf[d.sa] != None) & (site_sf[d.sa] == site_sf[d.sb])  # noqa: E711
    d = d.groupby(["set", "acc_a", "acc_b"], as_index=False).agg(site_same_cath_sf=("site_same_cath_sf", "any"))
    nn_p = d[d.set == "nn"]
    d = pd.concat([d[d.set == "random"],
                   nn_p.iloc[np.sort(rng.choice(len(nn_p), min(SAMPLE_N, len(nn_p)), replace=False))]])

    hx = HomologyIndex.from_files(foldseek_hits=None)
    f = hx.pair_flags(d.acc_a.to_numpy(), d.acc_b.to_numpy())
    for k in PROTEIN_FLAGS:
        d[k] = f[k]
    lay = PROTEIN_FLAGS + ["site_same_cath_sf"]
    d["n_layers"] = d[lay].sum(axis=1)
    strong = ["shared_panther", "shared_cog", "shared_pfam_clan", "same_afdb_cluster"]
    d["only_structural_sf"] = ~d[strong].any(axis=1)  # driven only by SUPFAM/Gene3D/ECOD-H/site-CATH

    # ECOD domains per protein and shared H-group domain ranges
    e = pd.read_parquet(P("data", "derived", "ecod_domains_atlas.parquet"))
    e = e[e.domain_type == "good_domain"]
    nd = e.groupby("accession").size()
    d["n_dom_a"] = d.acc_a.map(nd).fillna(0).astype(int)
    d["n_dom_b"] = d.acc_b.map(nd).fillna(0).astype(int)
    d["multidomain"] = (d.n_dom_a > 1) | (d.n_dom_b > 1)
    d["both_single_domain"] = (d.n_dom_a == 1) & (d.n_dom_b == 1)

    # Foldseek with residue ranges (cheap; pairwise mode)
    wd = os.path.join(WORK, "nncheck_diag")
    r = foldseek_pairs(d[["acc_a", "acc_b"]].drop_duplicates(), db=DB, threads=int(os.environ.get("THREADS", 40)),
                       workdir=wd, fmt=FMT_POS)
    os.system(f"rm -rf '{wd}'")
    d = d.merge(r, on=["acc_a", "acc_b"], how="left")
    d["foldseek_hit"] = d.foldseek_hit.fillna(False).astype(bool)
    d["aln_cov_short"] = d.alnlen / d[["qlen", "tlen"]].min(axis=1)

    # does the best alignment sit on a domain of a shared ECOD H-group? (query side, F1 models only: UniProt numbering)
    dom = {k: list(zip(g.h_id, g.range.map(parse_ranges))) for k, g in e.groupby("accession")}
    on_shared, has_shared = [], []
    for q, t, qs, qe in zip(d["query"], d["target"], d.qstart, d.qend):
        if not isinstance(q, str) or not q.endswith("F1-model_v6") or not t.endswith("F1-model_v6"):
            on_shared.append(np.nan); has_shared.append(np.nan); continue
        qa, ta = q.split("-")[1], t.split("-")[1]
        hq, ht = dom.get(qa, []), dom.get(ta, [])
        shared = {h for h, _ in hq} & {h for h, _ in ht}
        has_shared.append(bool(shared))
        if not shared:
            on_shared.append(np.nan); continue
        cov = 0
        for h, segs in hq:
            if h in shared:
                for s0, s1 in segs:
                    cov += max(0, min(qe, s1) - max(qs, s0) + 1)
        on_shared.append(cov / max(qe - qs + 1, 1) >= 0.5)
    d["has_shared_ecod_h"] = has_shared
    d["aln_on_shared_domain"] = on_shared
    os.makedirs(OUT, exist_ok=True)
    d.to_parquet(os.path.join(OUT, "diagnosis_pairs.parquet"), index=False)

    rows = []
    for st, g in d.groupby("set"):
        rows.append({"set": st, "group": "all", "n": len(g), "hit_rate": g.foldseek_hit.mean()})
        for k in lay:
            gg = g[g[k]]
            rows.append({"set": st, "group": f"has_{k}", "n": len(gg), "frac_of_set": len(gg) / len(g),
                         "hit_rate": gg.foldseek_hit.mean()})
            only = g[g[k] & (g.n_layers == 1)]
            rows.append({"set": st, "group": f"only_{k}", "n": len(only), "frac_of_set": len(only) / len(g),
                         "hit_rate": only.foldseek_hit.mean()})
        for nl, gg in g.groupby(np.minimum(g.n_layers, 4)):
            rows.append({"set": st, "group": f"n_layers={nl}{'+' if nl == 4 else ''}", "n": len(gg),
                         "frac_of_set": len(gg) / len(g), "hit_rate": gg.foldseek_hit.mean()})
        for k in ["only_structural_sf"]:
            for v in (True, False):
                gg = g[g[k] == v]
                rows.append({"set": st, "group": f"{k}={v}", "n": len(gg), "frac_of_set": len(gg) / len(g),
                             "hit_rate": gg.foldseek_hit.mean()})
    by_layer = pd.DataFrame(rows)
    by_layer.to_csv(os.path.join(OUT, "diagnosis_by_layer.tsv"), sep="\t", index=False, float_format="%.4f")

    rows = []
    for st, g in d.groupby("set"):
        for name, mask in [("both_single_domain", g.both_single_domain), ("multidomain", g.multidomain),
                           ("no_ecod_domain_one_side", (g.n_dom_a == 0) | (g.n_dom_b == 0))]:
            gg = g[mask]
            rows.append({"set": st, "group": name, "n": len(gg), "frac_of_set": len(gg) / len(g),
                         "hit_rate": gg.foldseek_hit.mean()})
        gs = g[(g.has_shared_ecod_h == True) & g.multidomain]  # noqa: E712
        for v in (True, False):
            gg = gs[gs.aln_on_shared_domain == v]
            rows.append({"set": st, "group": f"multidomain_shared_ecodH_aln_on_shared={v}", "n": len(gg),
                         "frac_of_set": len(gg) / len(g), "hit_rate": gg.foldseek_hit.mean()})
        gss = g[(g.has_shared_ecod_h == True) & g.both_single_domain]  # noqa: E712
        rows.append({"set": st, "group": "single_domain_shared_ecodH", "n": len(gss), "frac_of_set": len(gss) / len(g),
                     "hit_rate": gss.foldseek_hit.mean()})
    by_dom = pd.DataFrame(rows)
    by_dom.to_csv(os.path.join(OUT, "diagnosis_by_domains.tsv"), sep="\t", index=False, float_format="%.4f")
    summ = {st: {"n": int(len(g)), "hit_rate": float(g.foldseek_hit.mean()),
                 "median_aln_cov_short": float(g.aln_cov_short.median()),
                 "frac_only_structural_sf": float(g.only_structural_sf.mean()),
                 "frac_multidomain": float(g.multidomain.mean())} for st, g in d.groupby("set")}
    json.dump(summ, open(os.path.join(OUT, "diagnosis_summary.json"), "w"), indent=1)
    print(by_layer.to_string()); print(by_dom.to_string()); print(summ)


if __name__ == "__main__":
    main()
