#!/usr/bin/env python
"""A2Z (EXPLORATORY, post hoc; not pre-registered): what are the 'undetermined' top-1 NN pairs of the A2 NN view,
and how would the NN composition change if they were resolved by pairwise structure search?

Steps
  1. Characterise undetermined top-1 site pairs (data/large/a2/<MODE>/nn_pairs.npz, class code c1) by the classifier
     reason (scripts/orthology/classify.py rules, PREREG item 16 / A.6):
       missing_from_ancestra   >= 1 protein absent from the Ancestra input (relation REL_MISSING; classifier stops)
       no_uniprot_row          both in Ancestra, different family, >= 1 protein without a UniProt annotation row
       no_pfam_or_cath         ... rows present, >= 1 protein without Pfam / Gene3D / TED / pocket CATH annotation
       not_in_foldseek_db      ... annotated, >= 1 protein not in the Foldseek DB
       other                   none of the above (should be 0)
     and by proteome (sites.parquet taxid -> data/derived/proteomes.tsv mnemonic).
  2. Pairwise Foldseek on ALL unique unordered undetermined top-1 protein pairs, same engine and settings as
     scripts/homology/nn_foldseek_check.py (scripts/homology/foldseek_pairs.py, FMT_FAST, 3Di+AA, both directions,
     all fragment combinations, best E per protein pair, hit = E < FOLDSEEK_EVALUE). Pairs already in the
     nn_foldseek_check cache are reused read-only; new results go to data/large/a2z/undetermined_foldseek.parquet.
  3. Bounds on the NN view (top-1, raw and root-family-weighted as in scripts/a2/04_nn_view.py):
       homologous share  = A2 homologous (ortholog + paralogs + remote) + undetermined with a Foldseek hit
       unrelated-or-no-evidence = A2 unrelated + undetermined without a hit
     A Foldseek miss is not evidence of no homology (whole-chain Foldseek confirms only ~35 % of annotated remote
     homolog NN pairs), so the hit share is a lower bound on homology among undetermined pairs.

Outputs: results/a2z/{A2Z_summary.txt, undetermined_reasons.tsv, undetermined_proteomes.tsv, nn_bounds.tsv,
         undetermined_pairs.tsv.gz}
Status: first attempt, not independently verified.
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
sys.path.insert(0, P("scripts", "a2"))
sys.path.insert(0, P("scripts", "homology"))
from common_a2 import CLASS_NAMES, MODE, Sites, load_classifier  # noqa: E402
from a2lib import family_weights  # noqa: E402
from foldseek_pairs import FMT_FAST, FOLDSEEK_EVALUE, foldseek_pairs  # noqa: E402
from orthology import REL_DIFF_FAMILY, REL_MISSING  # noqa: E402

NN = P("data", "large", "a2", MODE, "nn_pairs.npz")
NNCHECK_CACHE = P("data", "large", "a2", "nn_foldseek_check_cache.parquet")  # read-only reuse
LARGE = P("data", "large", "a2z")
FS_OUT = os.path.join(LARGE, "undetermined_foldseek.parquet")
OUT = P("results", "a2z")
DB = P("data", "foldseek", "db", "atlas")  # same DB as nn_foldseek_check (its /tmp copy is a mirror of this)
BATCH = 100_000  # = nn_foldseek_check.BATCH
HOMOLOGOUS = ["ortholog", "paralog_same_species", "paralog_between_species", "remote_homolog"]
KEEP = ["acc_a", "acc_b", "query", "target", "evalue", "bits", "prob", "fident", "alnlen", "foldseek_hit"]


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def characterise():
    clf = load_classifier()
    S = Sites(clf)
    z = np.load(NN)
    q1, b1, c1 = z["q1"], z["b1"], z["c1"]
    fw = family_weights(S.root_family[q1])
    UND = CLASS_NAMES.index("undetermined")
    und = c1 == UND
    pa, pb = clf.sites["prot"][q1], clf.sites["prot"][b1]
    rel = clf.O.relation(pa, pb)
    # per-protein flags (orthology index space); proteins missing from Ancestra are looked up in homology_labels
    lab = pd.read_parquet(P("data", "derived", "homology_labels.parquet"), columns=["accession", "has_uniprot_annot"])
    annot_by_acc = pd.Series(lab.has_uniprot_annot.fillna(False).astype(bool).to_numpy(), index=lab.accession)
    acc = S.acc

    def flag(p, arr):
        return np.where(p >= 0, arr[np.maximum(p, 0)], False)

    miss_a, miss_b = pa < 0, pb < 0
    annot_a = np.where(miss_a, annot_by_acc.reindex(acc[q1]).fillna(False).to_numpy(bool), flag(pa, clf.has_annot))
    annot_b = np.where(miss_b, annot_by_acc.reindex(acc[b1]).fillna(False).to_numpy(bool), flag(pb, clf.has_annot))
    pfc_a, pfc_b = flag(pa, clf.has_pfam_or_cath), flag(pb, clf.has_pfam_or_cath)
    fs_a, fs_b = flag(pa, clf.in_foldseek), flag(pb, clf.in_foldseek)
    diff = rel == REL_DIFF_FAMILY
    reason = np.full(len(q1), "other", object)
    reason[diff & ~(fs_a & fs_b)] = "not_in_foldseek_db"
    reason[diff & ~(pfc_a & pfc_b)] = "no_pfam_or_cath"
    reason[diff & ~(annot_a & annot_b)] = "no_uniprot_row"
    reason[rel == REL_MISSING] = "missing_from_ancestra"
    taxid = pd.read_parquet(P("data", "derived", "sites.parquet"), columns=["taxid"]).taxid.to_numpy()
    d = pd.DataFrame({"q": q1, "b": b1, "cls": np.asarray(CLASS_NAMES)[c1], "fw": fw, "cos1": z["cos1"],
                      "acc_q": acc[q1], "acc_b": acc[b1], "tax_q": taxid[q1], "tax_b": taxid[b1],
                      "reason": reason, "miss_q": miss_a, "miss_b": miss_b, "annot_q": annot_a, "annot_b": annot_b,
                      "pfc_q": pfc_a, "pfc_b": pfc_b})
    d["und"] = und
    return d


def run_foldseek(pairs, threads):
    cache = pd.DataFrame(columns=KEEP)
    if os.path.exists(FS_OUT):
        cache = pd.read_parquet(FS_OUT)
    if os.path.exists(NNCHECK_CACHE):
        old = pd.read_parquet(NNCHECK_CACHE).merge(pairs, on=["acc_a", "acc_b"])
        cache = pd.concat([cache, old[[c for c in KEEP if c in old.columns]]]).drop_duplicates(["acc_a", "acc_b"])
    todo = pairs.merge(cache[["acc_a", "acc_b"]], how="left", indicator=True)
    todo = todo[todo._merge == "left_only"][["acc_a", "acc_b"]].reset_index(drop=True)
    log(f"undetermined: {len(pairs)} unique protein pairs, {len(pairs) - len(todo)} cached, {len(todo)} to align")
    t_total = 0.0
    for s in range(0, len(todo), BATCH):
        part = todo.iloc[s:s + BATCH]
        wd = os.path.join(LARGE, f"fs_work_{s}")
        t0 = time.time()
        r = foldseek_pairs(part, db=DB, threads=threads, workdir=wd, fmt=FMT_FAST)
        t_total += time.time() - t0
        os.system(f"rm -rf '{wd}'")
        cache = pd.concat([cache, r[[c for c in KEEP if c in r.columns]]]).drop_duplicates(["acc_a", "acc_b"])
        cache.to_parquet(FS_OUT, index=False)
        log(f"batch {s // BATCH}: {len(part)} pairs in {time.time() - t0:.0f} s")
    return cache, t_total, len(todo)


def shares(d, w=None):
    w = np.ones(len(d)) if w is None else w
    return pd.Series(w, index=d.index).groupby(d["cls2"]).sum() / w.sum()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--threads", type=int, default=40)  # task limit: <= 40
    a = ap.parse_args()
    assert a.threads <= 40
    os.makedirs(OUT, exist_ok=True)
    os.makedirs(LARGE, exist_ok=True)
    d = characterise()
    n = len(d)
    U = d[d.und].copy()
    log(f"top-1 undetermined: {len(U):,}/{n:,} = {len(U) / n:.4f}; family-weighted {d.fw[d.und].sum() / d.fw.sum():.4f}")

    # (1) reasons
    rs = U.groupby("reason").agg(n_sites=("q", "size"), fw=("fw", "sum"))
    rs["share_of_undetermined"] = rs.n_sites / len(U)
    rs["share_of_all_sites"] = rs.n_sites / n
    rs["fw_share_of_all"] = rs.fw / d.fw.sum()
    m = U.reason == "missing_from_ancestra"
    sub = {"query_missing_only": (U.miss_q & ~U.miss_b)[m].sum(), "neighbour_missing_only": (~U.miss_q & U.miss_b)[m].sum(),
           "both_missing": (U.miss_q & U.miss_b)[m].sum(),
           "missing_protein_has_no_uniprot_row": (((U.miss_q & ~U.annot_q) | (U.miss_b & ~U.annot_b)))[m].sum()}
    rs.reset_index().to_csv(os.path.join(OUT, "undetermined_reasons.tsv"), sep="\t", index=False)

    # proteomes: query-site proteome (undetermined rate) and proteome of the failing ('culprit') protein(s)
    prot = pd.read_csv(P("data", "derived", "proteomes.tsv"), sep="\t").set_index("taxid").mnemonic
    pq = d.groupby("tax_q").agg(n_sites=("q", "size"), n_undet=("und", "sum"))
    culprit_q = np.where(U.reason == "missing_from_ancestra", U.miss_q,
                         np.where(U.reason == "no_uniprot_row", ~U.annot_q, ~U.pfc_q))
    culprit_b = np.where(U.reason == "missing_from_ancestra", U.miss_b,
                         np.where(U.reason == "no_uniprot_row", ~U.annot_b, ~U.pfc_b))
    cul = pd.concat([pd.Series(U.tax_q.to_numpy()[culprit_q]), pd.Series(U.tax_b.to_numpy()[culprit_b])])
    cq, cb = np.asarray(culprit_q, bool), np.asarray(culprit_b, bool)
    sub.update({"culprit_query_only": int((cq & ~cb).sum()), "culprit_neighbour_only": int((~cq & cb).sum()),
                "culprit_both": int((cq & cb).sum()),
                "undet_sites_query_family_singleton_site": int((U.fw == 1).sum()),
                "all_sites_query_family_singleton_site": int((d.fw == 1).sum()),
                "fw_share_of_undet_from_singleton": float(U.fw[U.fw == 1].sum() / U.fw.sum())})
    pq["n_culprit_site_sides"] = cul.value_counts().reindex(pq.index).fillna(0).astype(int)
    pq["undet_rate"] = pq.n_undet / pq.n_sites
    pq["proteome"] = prot.reindex(pq.index).to_numpy()
    pq = pq.sort_values("n_undet", ascending=False)
    pq.reset_index().rename(columns={"tax_q": "taxid"}).to_csv(os.path.join(OUT, "undetermined_proteomes.tsv"),
                                                               sep="\t", index=False)

    # (2) Foldseek on all unique undetermined protein pairs
    U["acc_a"] = np.where(U.acc_q < U.acc_b, U.acc_q, U.acc_b)
    U["acc_b2"] = np.where(U.acc_q < U.acc_b, U.acc_b, U.acc_q)
    pairs = U[["acc_a", "acc_b2"]].rename(columns={"acc_b2": "acc_b"}).drop_duplicates().reset_index(drop=True)
    cache, t_fs, n_new = run_foldseek(pairs, a.threads)
    res = pairs.merge(cache, on=["acc_a", "acc_b"], how="left")
    res["foldseek_hit"] = res.foldseek_hit.fillna(False).astype(bool)
    U = U.merge(res[["acc_a", "acc_b", "evalue", "foldseek_hit"]].rename(columns={"acc_b": "acc_b2"}),
                on=["acc_a", "acc_b2"], how="left")
    assert len(U) == int(d.und.sum())
    pairtab = U.groupby(["acc_a", "acc_b2", "reason"]).agg(n_site_pairs=("q", "size"), evalue=("evalue", "first"),
                                                            foldseek_hit=("foldseek_hit", "first")).reset_index()
    pairtab.rename(columns={"acc_b2": "acc_b"}).to_csv(os.path.join(OUT, "undetermined_pairs.tsv.gz"), sep="\t",
                                                        index=False)

    # (3) bounds
    d["cls2"] = d.cls
    hit_idx = U.loc[U.foldseek_hit, "q"].to_numpy()
    pos = pd.Series(np.arange(n), index=d.q.to_numpy())
    d.loc[d.index[pos.reindex(hit_idx).to_numpy()], "cls2"] = "undetermined_hit"
    d.loc[(d.cls == "undetermined") & (d.cls2 != "undetermined_hit"), "cls2"] = "undetermined_nohit"
    rows = []
    for view, w in [("top1_raw", None), ("top1_family_weighted", d.fw.to_numpy())]:
        s = shares(d, w)
        g = lambda k: float(s.get(k, 0.0))  # noqa: E731
        hom = sum(g(k) for k in HOMOLOGOUS)
        rows.append({"view": view, "homologous_A2": hom, "unrelated_A2": g("unrelated"),
                     "same_fold_unclear": g("same_fold_unclear"),
                     "undetermined": g("undetermined_hit") + g("undetermined_nohit"),
                     "undet_hit": g("undetermined_hit"), "undet_nohit": g("undetermined_nohit"),
                     "homologous_resolved_lower": hom + g("undetermined_hit"),
                     "unrelated_or_no_evidence_upper": g("unrelated") + g("undetermined_nohit"),
                     "homologous_ceiling_all_undet": hom + g("undetermined_hit") + g("undetermined_nohit")})
    bounds = pd.DataFrame(rows)
    bounds.to_csv(os.path.join(OUT, "nn_bounds.tsv"), sep="\t", index=False)

    byr = U.groupby("reason").agg(n_sites=("q", "size"), site_hit_rate=("foldseek_hit", "mean"))
    byr_p = pairtab.groupby("reason").agg(n_pairs=("acc_a", "size"), pair_hit_rate=("foldseek_hit", "mean"))
    byr = byr.join(byr_p)
    rs2 = rs.join(byr[["n_pairs", "pair_hit_rate", "site_hit_rate"]])
    rs2.reset_index().to_csv(os.path.join(OUT, "undetermined_reasons.tsv"), sep="\t", index=False)
    meta = {"n_sites": n, "n_undetermined_sites": int(len(U)), "n_unique_protein_pairs": int(len(pairs)),
            "n_aligned_new": n_new, "foldseek_seconds_new": t_fs, "n_pairs_with_alignment": int(res.evalue.notna().sum()),
            "n_pair_hits": int(res.foldseek_hit.sum()), "pair_hit_rate": float(res.foldseek_hit.mean()),
            "site_hit_rate": float(U.foldseek_hit.mean()), "breakdown": {k: (float(v) if isinstance(v, float) else int(v)) for k, v in sub.items()},
            "threads": a.threads, "evalue": FOLDSEEK_EVALUE, "mode": MODE}
    json.dump(meta, open(os.path.join(OUT, "meta.json"), "w"), indent=1)
    log(json.dumps(meta, indent=1))
    log(rs2.to_string())
    log(bounds.T.to_string())
    log(pq.head(15).to_string())


if __name__ == "__main__":
    main()
