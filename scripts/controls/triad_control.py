#!/usr/bin/env python
"""POST-HOC control (not pre-registered; requested by reviewer R3 point 4, reviews/R3_structural_evolution.txt):
convergent Ser-His-Asp/Glu catalytic triad on unrelated folds (Buller & Townsend 2013 PNAS).

Groups (rule = Pfam membership in data/derived/uniprot_annot_atlas.parquet, our 46 proteomes; a protein matching
more than one group is dropped as ambiguous):
  S1_chymotrypsin  PF00089 (Trypsin; MEROPS S1, PA clan CL0124)
  S8_subtilisin    PF00082 (Peptidase_S8)
  ab_hydrolase     alpha/beta-hydrolase-clan (CL0028) Pfams listed in GROUPS (Abhydrolase_1/3/6, COesterase,
                   Peptidase_S9, Peptidase_S10)
  SGNH             PF00657 / PF13472 (GDSL / SGNH hydrolase, flavodoxin-like fold; further triad positive)
Catalytic residues: UniProt 'Active site' (ACT_SITE) positions, brought to AFDB-v6 numbering exactly as
scripts/sites/05_site_ligands.py does (identity if the UniProt sequence equals v6, else its align_map, identical
letters only). Catalytic Ser = ACT_SITE position whose v6 residue is S; His / acid likewise (H; D or E).
Members need >= 1 catalytic Ser. Site per protein = the site in data/derived/sites.parquet whose lining residues
contain a catalytic Ser; ties -> also contains His -> also contains Asp/Glu -> more ACT_SITE residues -> higher
rep_burrow_score (same tie-break as scripts/a3/06_controls.py).
Pairs: all cross-group pairs and within-group cross-species pairs, up to MAX_PER_GROUP covered proteins per group
(seed 0, sampled AFTER site selection, unlike A3 which sampled before). Score = fp32 cosine of the fp16 site
fingerprints of each site's representative pocket (same formula as scripts/a2/common_a2.GPUFingerprints.cos,
computed on CPU here because the project GPU was full); percentile vs the seed-0 unrelated null and tau from
results/a2/tau.json (scripts/a3/common_a3); relationship class from the A.6 fallback classifier.
Outputs: results/controls/triad_control.tsv (group-pair summary), triad_control_members.tsv, triad_control.txt.
Status: first attempt, not verified.
"""
import importlib.util
import itertools
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "a3"))
from common_a3 import A2, CLASS_NAMES, P, SEED, load_tau, log, null_percentile, unrelated_null_cos  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

# reuse the UniProt -> v6 position mapping of the site-labelling step (import only; main() not run)
# (scripts/sites/common.py clashes by name with scripts/orthology/common.py already on sys.path -> swap temporarily)
_saved = sys.modules.pop("common", None)
sys.path.insert(0, P("scripts", "sites"))
_spec = importlib.util.spec_from_file_location("site_ligands", P("scripts", "sites", "05_site_ligands.py"))
SL = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(SL)
sys.path.pop(0)
sys.modules.pop("common", None)
if _saved is not None:
    sys.modules["common"] = _saved

GROUPS = {  # Pfam accessions per fold group (Pfam clan in comment)
    "S1_chymotrypsin": ["PF00089"],                                                         # CL0124 PA
    "S8_subtilisin": ["PF00082"],                                                           # CL0146
    "ab_hydrolase": ["PF00561", "PF07859", "PF12697", "PF00135", "PF00326", "PF00450"],     # CL0028
    "SGNH": ["PF00657", "PF13472"],                                                         # CL0264
}
CROSS_FOLD = [("S1_chymotrypsin", "S8_subtilisin"), ("S1_chymotrypsin", "ab_hydrolase"),
              ("S8_subtilisin", "ab_hydrolase"), ("S1_chymotrypsin", "SGNH"), ("S8_subtilisin", "SGNH"),
              ("ab_hydrolase", "SGNH")]
MAX_PER_GROUP = 200  # as scripts/a3/06_controls.py
OUT = P("results", "controls")


def pfams(x):
    return set(t.strip() for t in str(x).split(";") if t.strip()) if isinstance(x, str) else set()


def main():
    tau = load_tau()["tau_cosine"]
    ann = pd.read_parquet(P("data", "derived", "uniprot_annot_atlas.parquet"),
                          columns=["Entry", "Organism (ID)", "Gene Names (primary)", "Pfam", "Active site"])
    ann["grp"] = [[g for g, pf in GROUPS.items() if pfams(x) & set(pf)] for x in ann.Pfam]
    ann = ann[ann.grp.str.len() > 0]
    n_pfam = ann.assign(g=ann.grp.str[0])[ann.grp.str.len() == 1].groupby("g").size()
    n_ambig = int((ann.grp.str.len() > 1).sum())
    ann = ann[ann.grp.str.len() == 1].assign(grp=lambda d: d.grp.str[0])

    sites = pd.read_parquet(P("data", "derived", "sites.parquet"),
                            columns=["site_id", "accession", "taxid", "rep_row", "rep_burrow_score", "residues"])
    sites["row"] = np.arange(len(sites))
    accs = set(ann.Entry)
    v6 = {a: s for a, s in SL.read_fasta_glob(SL.V6_FASTA_GLOB).items() if a in accs}
    up = {a: s for a, s in SL.read_fasta_glob(SL.UNIPROT_FASTA_GLOB).items() if a in accs}
    sub = sites[sites.accession.isin(accs)]
    by_acc = dict(tuple(sub.groupby("accession")))

    mem = []
    for r in ann.itertuples():
        a, seq = r.Entry, v6.get(r.Entry)
        d = dict(group=r.grp, accession=a, taxid=r[2], gene=r[3], has_act=isinstance(r[5], str), n_ser=0,
                 row=-1, site_id=None, ser_in=False, his_in=False, acid_in=False, n_act_in=0, n_sites=0)
        if d["has_act"] and seq is not None:
            pos = [int(m.group(1)) for m in SL.re.finditer(r"ACT_SITE\s+(\d+)\b", r[5])]
            if up.get(a) != seq:  # same rule as 05_site_ligands: realign when UniProt seq differs from v6
                pm = SL.align_map(up[a], seq) if a in up else {}
                pos = [pm[x] for x in pos if x in pm]
            pos = [x for x in pos if 1 <= x <= len(seq)]
            ser = {x for x in pos if seq[x - 1] == "S"}
            his = {x for x in pos if seq[x - 1] == "H"}
            acid = {x for x in pos if seq[x - 1] in "DE"}
            d["n_ser"] = len(ser)
            s = by_acc.get(a)
            if ser and s is not None:
                d["n_sites"] = len(s)
                cand = []
                for t in s.itertuples():
                    rs = set(np.asarray(t.residues).tolist())
                    if rs & ser:
                        cand.append((bool(rs & his), bool(rs & acid), len(rs & set(pos)), t.rep_burrow_score,
                                     t.row, t.site_id))
                if cand:
                    best = sorted(cand, key=lambda c: c[:4], reverse=True)[0]
                    d.update(ser_in=True, his_in=best[0], acid_in=best[1], n_act_in=best[2], row=int(best[4]),
                             site_id=best[5])
        mem.append(d)
    M = pd.DataFrame(mem)
    M.to_csv(f"{OUT}/triad_control_members.tsv", sep="\t", index=False)
    cov = M.groupby("group").agg(n_pfam=("accession", "size"), n_act_annot=("has_act", "sum"),
                                 n_cat_ser=("n_ser", lambda s: int((s > 0).sum())), n_site_ser=("ser_in", "sum"),
                                 n_site_ser_his=("his_in", "sum"),
                                 n_site_triad=("acid_in", "sum"), n_species=("taxid", "nunique"))
    log("coverage\n", cov, "\nambiguous (multi-group) proteins dropped:", n_ambig)

    C = M[M.row >= 0].copy()
    rng = np.random.default_rng(SEED)
    keep = []
    for g, x in C.groupby("group", sort=True):
        x = x.sort_values("accession")
        if len(x) > MAX_PER_GROUP:
            x = x.iloc[np.sort(rng.choice(len(x), MAX_PER_GROUP, replace=False))]
        keep.append(x)
    C = pd.concat(keep)

    pairs = []
    for g1, g2 in CROSS_FOLD + [(g, g) for g in GROUPS]:
        x, y = C[C.group == g1], C[C.group == g2]
        ia, ib = np.meshgrid(np.arange(len(x)), np.arange(len(y)), indexing="ij")
        ia, ib = ia.ravel(), ib.ravel()
        df = pd.DataFrame({"kind": "cross_fold" if g1 != g2 else "within_fold_cross_species",
                           "group_a": g1, "group_b": g2,
                           "acc_a": x.accession.to_numpy()[ia], "acc_b": y.accession.to_numpy()[ib],
                           "tax_a": x.taxid.to_numpy()[ia], "tax_b": y.taxid.to_numpy()[ib],
                           "row_a": x.row.to_numpy()[ia], "row_b": y.row.to_numpy()[ib],
                           "his_both": x.his_in.to_numpy()[ia] & y.his_in.to_numpy()[ib]})
        if g1 == g2:
            df = df[(df.acc_a < df.acc_b) & (df.tax_a != df.tax_b)]
        pairs.append(df[df.acc_a != df.acc_b])
    D = pd.concat(pairs, ignore_index=True)

    # fp32 cosine of fp16 representative-pocket fingerprints (formula of A2.GPUFingerprints.cos, on CPU)
    rows = np.unique(np.r_[D.row_a, D.row_b])
    fp = np.load(P("data", "large", "fp16.npy"), mmap_mode="r")
    rep = sites.rep_row.to_numpy(np.int64)[rows]
    o = np.argsort(rep)
    X = np.empty((len(rows), fp.shape[1]), np.float32)
    X[o] = np.asarray(fp[rep[o]], np.float32)
    nrm = np.linalg.norm(X, axis=1)
    ix = {r: i for i, r in enumerate(rows)}
    ia = np.fromiter((ix[r] for r in D.row_a), np.int64, len(D))
    ib = np.fromiter((ix[r] for r in D.row_b), np.int64, len(D))
    D["cos"] = (X[ia] * X[ib]).sum(1) / (nrm[ia] * nrm[ib])
    null = unrelated_null_cos()
    D["null_pct"] = null_percentile(null, D.cos)
    for k in ("primary", "sens_99"):
        D[f"ge_{k}"] = D.cos >= tau[k]
    clf = A2.load_classifier()
    D["cls"] = np.asarray(CLASS_NAMES)[A2.classify(clf, D.row_a.to_numpy(np.int64), D.row_b.to_numpy(np.int64))]

    def summ(d, subset):
        return d.groupby(["kind", "group_a", "group_b"], sort=False).agg(
            n_pairs=("cos", "size"), n_prot_a=("acc_a", "nunique"), n_prot_b=("acc_b", "nunique"),
            median_cos=("cos", "median"), q90_cos=("cos", lambda s: s.quantile(0.9)), max_cos=("cos", "max"),
            median_null_pct=("null_pct", "median"), frac_ge_tau=("ge_primary", "mean"),
            frac_ge_tau99=("ge_sens_99", "mean"),
            frac_unrelated=("cls", lambda s: (s == "unrelated").mean())).reset_index().assign(subset=subset)
    T = pd.concat([summ(D, "all"), summ(D[D.his_both], "site_has_Ser+His_both")], ignore_index=True)
    T.to_csv(f"{OUT}/triad_control.tsv", sep="\t", index=False, float_format="%.4g")
    log("\n" + T.to_string())

    L = ["POST-HOC control (not pre-registered; reviewer R3 point 4): convergent Ser-His-Asp/Glu triad folds.",
         "Script scripts/controls/triad_control.py; first attempt, not verified. Pfam rule + UniProt ACT_SITE Ser;",
         "site = sites.parquet site whose lining residues contain the catalytic Ser (v6 numbering as 05_site_ligands).",
         f"tau (99.9th pct unrelated null) = {tau['primary']:.3f}; tau99 = {tau['sens_99']:.3f}; "
         f"<= {MAX_PER_GROUP} proteins/group (seed {SEED}); {n_ambig} multi-group proteins dropped.",
         "", "Coverage (n_pfam -> ACT_SITE annotated -> catalytic Ser -> site with Ser -> +His -> +Asp/Glu):"]
    for g, r in cov.iterrows():
        L.append(f"  {g:16s} {r.n_pfam:4d} -> {r.n_act_annot:4d} -> {r.n_cat_ser:4d} -> {r.n_site_ser:4d} "
                 f"({r.n_site_ser / max(r.n_cat_ser, 1):.0%} of cat-Ser) -> {r.n_site_ser_his:4d} -> "
                 f"{r.n_site_triad:4d}; {r.n_species} species")
    L += ["", "Pairs (all = all covered pairs; SH = both sites also contain the catalytic His):",
          f"  {'pair':36s} {'subset':4s} {'n':>6s} {'med_cos':>7s} {'max':>5s} {'med_pct':>7s} {'>=tau':>6s} "
          f"{'>=t99':>6s} {'unrel':>5s}"]
    for r in T.itertuples():
        L.append(f"  {r.group_a + ' vs ' + r.group_b:36s} {'all' if r.subset == 'all' else 'SH':4s} {r.n_pairs:6d} "
                 f"{r.median_cos:7.3f} {r.max_cos:5.3f} {r.median_null_pct:7.1f} {r.frac_ge_tau:6.3f} "
                 f"{r.frac_ge_tau99:6.3f} {r.frac_unrelated:5.2f}")
    open(f"{OUT}/triad_control.txt", "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
