"""A4 step 6: failure analysis of the pre-registered primary positive control (PREREG A.15: class I vs class II
aminoacyl-tRNA synthetase active sites), which does not reach tau in A3 (results/a3/controls_aaRS.json).

Candidate explanations quantified (CPU only; fingerprints read from data/large/fp16.npy by row, no GPU):
 (1) detection / coverage: fraction of UniProt-annotated active-site / substrate-binding residues (BINDING with an
     ATP / adenylate / amino-acid ligand, plus ACT_SITE; parsed from data/derived/uniprot_annot_atlas.parquet) that
     lie in ANY BURROW site; whether the covered residues fall in one site or are split over several; size of the
     best-covering site vs all atlas sites. Secondary, annotation-independent: class I signature motifs (regex
     H.GH / K[MLIF]S[KA]S, the same regexes as scripts/a3/06_controls.py) located in the sequence.
 (2) representation: per protein pair, cosine of the "active site" pair (A3-like: site with most annotated residues)
     vs the best site pair (max over all site pairs) vs the best member-pocket pair of the two active sites;
     the max-over-sites statistic is compared with the same statistic on random atlas protein pairs (seeded).
 (3) apo model quality: per-residue CA pLDDT of annotated residues (covered vs not covered) in AFDB v6 models for a
     seeded subsample; homologous reference: class I x class I and class II x class II pairs (same / different aa).
Outputs: results/a4/aars_failure/{members.tsv, pair_cos.tsv, null_bestpair.tsv, plddt.tsv, summary.json, aars_failure.png}
Status: first attempt, not independently verified.
"""
from __future__ import annotations

import json
import os
import re
import sys

import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
P = lambda *a: os.path.join(ROOT, *a)  # noqa: E731
sys.path.insert(0, P("scripts", "a1"))
sys.path.insert(0, P("scripts", "sites"))
OUT = P("results", "a4", "aars_failure")
os.makedirs(OUT, exist_ok=True)

CONTROL = "aaRS_classI_vs_classII"  # control name in results/controls/panel_members.tsv
SEED = 0  # PREREG seed 0
N_PER_CLASS = 150  # proteins per class sampled for the pairwise cosine analysis (CPU budget)
N_NULL_PROT_PAIRS = 20_000  # random atlas protein pairs for the max-over-sites null
N_PLDDT = 40  # proteins per class whose AFDB model is read for per-residue pLDDT
# UniProt BINDING ligands that belong to the aminoacylation active site (ATP, aminoacyl-adenylate, amino acid)
ACTIVE_LIGAND_RE = re.compile(r"ATP|AMP|adenylate|^L-|glycine|amino acid|aminoacyl", re.I)
CLASS_I_MOTIFS = [r"H.GH", r"K[MLIF]S[KA]S"]  # as in scripts/a3/06_controls.py
TAU_JSON = P("results", "a2", "tau.json")


def parse_positions(field, ligand_filter=None):
    """UniProt 'BINDING 217..219; /ligand="ATP"; ...' or 'ACT_SITE 56; ...' -> set of positions."""
    out = set()
    if not isinstance(field, str):
        return out
    for m in re.finditer(r"(?:BINDING|ACT_SITE) (\d+)(?:\.\.(\d+))?;((?:(?!BINDING |ACT_SITE ).)*)", field):
        lig = re.search(r'/ligand="([^"]+)"', m.group(3))
        if ligand_filter is not None and not (lig and ligand_filter.search(lig.group(1))):
            continue
        a, b = int(m.group(1)), int(m.group(2) or m.group(1))
        out |= set(range(a, b + 1))
    return out


def cos_rows(F, a, b):
    x, y = F[a].astype(np.float32), F[b].astype(np.float32)
    return (x * y).sum(1) / (np.linalg.norm(x, axis=1) * np.linalg.norm(y, axis=1))


def main():
    tau = json.load(open(TAU_JSON))["tau_cosine"]
    pm = pd.read_csv(P("results", "controls", "panel_members.tsv"), sep="\t")
    pm = pm[(pm.control == CONTROL) & ~pm.ambiguous_group].drop_duplicates("accession")
    pm["aa_ec"] = pm.ec.astype(str).apply(lambda s: frozenset(e for e in s.split("; ") if e.startswith("6.1.1.")
                                                                  and not e.endswith("-")))
    u = pd.read_parquet(P("data", "derived", "uniprot_annot_atlas.parquet"),
                        columns=["Entry", "Binding site", "Active site"]).set_index("Entry")
    sites = pd.read_parquet(P("data", "derived", "sites.parquet"),
                            columns=["site_id", "accession", "member_rows", "rep_row", "residues", "n_res",
                                     "site_volume_A3", "plddt_mean"])
    atlas_nres, atlas_vol = sites.n_res.to_numpy(), sites.site_volume_A3.to_numpy()
    sites["row"] = np.arange(len(sites))
    S = sites[sites.accession.isin(set(pm.accession))]
    by_acc = dict(tuple(S.groupby("accession")))
    from run_a1 import FASTA_DIR, read_fasta_dir
    seqs = read_fasta_dir(FASTA_DIR, set(pm.accession))

    rec = []
    for r in pm.itertuples():
        R = set()
        if r.accession in u.index:
            row = u.loc[r.accession]
            R = parse_positions(row["Binding site"], ACTIVE_LIGAND_RE) | parse_positions(row["Active site"])
        motif = set()
        if r.group == "classI":
            for pat in CLASS_I_MOTIFS:
                for mt in re.finditer(pat, seqs.get(r.accession, "")):
                    motif |= set(range(mt.start() + 1, mt.end() + 1))
        g = by_acc.get(r.accession)
        d = dict(accession=r.accession, group=r.group, ec=r.ec, n_sites=0 if g is None else len(g),
                 n_annot=len(R), n_motif=len(motif))
        if g is not None:
            res = [set(np.asarray(x).tolist()) for x in g.residues]
            union = set().union(*res)
            hit = [len(R & s) for s in res]
            k = int(np.argmax(hit)) if R else -1
            d.update(n_annot_in_any=len(R & union), n_sites_with_annot=int(sum(h > 0 for h in hit)),
                     best_site_share=(max(hit) / len(R & union)) if R and R & union else np.nan,
                     n_motif_in_any=len(motif & union),
                     n_sites_with_motif=int(sum(len(motif & s) > 0 for s in res)))
            if k >= 0 and hit[k] > 0:
                a = g.iloc[k]
                d.update(active_site=a.site_id, active_row=int(a.row), active_n_res=int(a.n_res),
                         active_vol=float(a.site_volume_A3), active_plddt=float(a.plddt_mean),
                         active_n_members=len(a.member_rows),
                         active_nres_pct=float((atlas_nres < a.n_res).mean() * 100),
                         active_vol_pct=float((atlas_vol < a.site_volume_A3).mean() * 100),
                         frac_annot_in_active=hit[k] / len(R))
        rec.append(d)
    M = pd.DataFrame(rec)
    M["frac_annot_in_any"] = M.n_annot_in_any / M.n_annot.replace(0, np.nan)
    M.to_csv(f"{OUT}/members.tsv", sep="\t", index=False)

    # ---- fingerprints (CPU, row reads from the memmap)
    rng = np.random.default_rng(SEED)
    A = M[M.active_row.notna()]
    samp = pd.concat([g.iloc[np.sort(rng.choice(len(g), min(N_PER_CLASS, len(g)), replace=False))]
                      for _, g in A.groupby("group")])
    acc_sites = {a: by_acc[a].row.to_numpy() for a in samp.accession}
    # null: random atlas protein pairs (excluding panel members), all sites
    prot = sites.accession.to_numpy()
    uacc, pidx = np.unique(prot, return_inverse=True)
    order = np.argsort(pidx, kind="stable"); ptr = np.r_[0, np.cumsum(np.bincount(pidx))]
    cand = np.flatnonzero(~np.isin(uacc, pm.accession.to_numpy()))
    na = rng.choice(cand, N_NULL_PROT_PAIRS); nb = rng.choice(cand, N_NULL_PROT_PAIRS)
    keep = na != nb; na, nb = na[keep], nb[keep]
    null_sites = {int(p): order[ptr[p]:ptr[p + 1]] for p in np.unique(np.r_[na, nb])}
    site_rows = np.unique(np.r_[np.concatenate(list(acc_sites.values())), np.concatenate(list(null_sites.values()))])
    act_members = {a: np.asarray(sites.member_rows.iat[int(r)]) for a, r in zip(samp.accession, samp.active_row)}
    fp_rows = np.unique(np.r_[sites.rep_row.to_numpy()[site_rows], np.concatenate(list(act_members.values()))])
    mm = np.load(P("data", "large", "fp16.npy"), mmap_mode="r")
    fp = {int(r): v for r, v in zip(fp_rows, np.asarray(mm[fp_rows]))}
    rep = sites.rep_row.to_numpy()

    def site_fp(rows):
        return np.stack([fp[int(rep[r])] for r in rows]).astype(np.float32)

    def unit(X):
        return X / np.linalg.norm(X, axis=1, keepdims=True)

    SF = {a: unit(site_fp(r)) for a, r in acc_sites.items()}
    AF = {a: unit(site_fp([int(r)])) [0] for a, r in zip(samp.accession, samp.active_row)}
    MF = {a: unit(np.stack([fp[int(x)] for x in m]).astype(np.float32)) for a, m in act_members.items()}
    info = samp.set_index("accession")
    act_local = {a: int(np.flatnonzero(acc_sites[a] == int(info.active_row[a]))[0]) for a in samp.accession}
    accs = samp.accession.tolist()
    rows = []
    for i in range(len(accs)):
        for j in range(i + 1, len(accs)):
            a, b = accs[i], accs[j]
            ga, gb = info.group[a], info.group[b]
            C = SF[a] @ SF[b].T
            ia, ib = np.unravel_index(int(np.argmax(C)), C.shape)
            rows.append(dict(acc_a=a, acc_b=b, pair=("I-II" if ga != gb else ("I-I" if ga == "classI" else "II-II")),
                             cos_active=float(AF[a] @ AF[b]), cos_best_site=float(C.max()),
                             best_is_active_a=bool(ia == act_local[a]), best_is_active_b=bool(ib == act_local[b]),
                             cos_active_best_member=float((MF[a] @ MF[b].T).max()),
                             n_site_pairs=int(C.size)))
    D = pd.DataFrame(rows)
    aa = pm.set_index("accession").aa_ec
    D["same_aa"] = [bool(aa[a] & aa[b]) for a, b in zip(D.acc_a, D.acc_b)]
    D.to_csv(f"{OUT}/pair_cos.tsv", sep="\t", index=False)
    NF = {p: unit(site_fp(r)) for p, r in null_sites.items()}
    nb_rows = [dict(n_site_pairs=len(NF[int(x)]) * len(NF[int(y)]), cos_best_site=float((NF[int(x)] @ NF[int(y)].T).max()))
               for x, y in zip(na, nb)]
    N = pd.DataFrame(nb_rows)
    N.to_csv(f"{OUT}/null_bestpair.tsv", sep="\t", index=False)
    # size-matched null percentile of each pair's best-site cosine (null pairs with similar number of site pairs)
    nbins = np.unique(np.quantile(N.n_site_pairs, np.linspace(0, 1, 11)))
    N["bin"] = np.clip(np.searchsorted(nbins, N.n_site_pairs, side="right") - 1, 0, len(nbins) - 2)
    D["bin"] = np.clip(np.searchsorted(nbins, D.n_site_pairs, side="right") - 1, 0, len(nbins) - 2)
    nulls = {k: np.sort(g.cos_best_site.to_numpy()) for k, g in N.groupby("bin")}
    D["best_site_null_pct"] = [100 * np.searchsorted(nulls[b], c) / len(nulls[b]) for b, c in zip(D.bin, D.cos_best_site)]
    av = M.set_index("accession").active_vol
    D["abs_dlogvol_active"] = np.abs(np.log(av.reindex(D.acc_a).to_numpy()) - np.log(av.reindex(D.acc_b).to_numpy()))
    D.drop(columns="bin").to_csv(f"{OUT}/pair_cos.tsv", sep="\t", index=False)

    # ---- per-residue pLDDT of annotated residues (subsample, AFDB v6 F1 models)
    import common as SC
    sys.path.insert(0, P("scripts", "a4"))
    from common_a4 import proteome_stem
    pl = []
    sub = pd.concat([g.iloc[np.sort(rng.choice(len(g), min(N_PLDDT, len(g)), replace=False))]
                     for _, g in M[M.n_annot > 0].groupby("group")])
    for r in sub.itertuples():
        try:
            txt = SC.read_model(SC.tar_for_proteome(proteome_stem(r.accession)), SC.model_name(r.accession, 1))
        except Exception as e:  # noqa: BLE001
            pl.append(dict(accession=r.accession, group=r.group, error=str(e)[:80])); continue
        off = SC.offset_of(SC.model_ref(txt))
        b = {}
        for line in txt.splitlines():
            if line.startswith("ATOM ") and line.split()[3] == "CA":
                f = line.split()
                b[int(f[16]) + off] = float(f[14])  # AFDB v6 _atom_site layout: B_iso (pLDDT) col 14, auth_seq_id col 16
        row = u.loc[r.accession]
        R = parse_positions(row["Binding site"], ACTIVE_LIGAND_RE) | parse_positions(row["Active site"])
        union = set().union(*[set(np.asarray(x).tolist()) for x in by_acc[r.accession].residues]) \
            if r.accession in by_acc else set()
        cov = [b[x] for x in R & union if x in b]; unc = [b[x] for x in R - union if x in b]
        pl.append(dict(accession=r.accession, group=r.group, plddt_protein=float(np.mean(list(b.values()))),
                       plddt_annot_covered=float(np.mean(cov)) if cov else np.nan,
                       plddt_annot_uncovered=float(np.mean(unc)) if unc else np.nan,
                       n_cov=len(cov), n_unc=len(unc), frac_annot_lt70=float(np.mean([v < 70 for v in cov + unc]))))
    PL = pd.DataFrame(pl)
    PL.to_csv(f"{OUT}/plddt.tsv", sep="\t", index=False)

    # ---- summary
    from scipy.stats import spearmanr
    q = lambda s: {"median": float(np.nanmedian(s)), "q10": float(np.nanquantile(s, .1)),  # noqa: E731
                   "q90": float(np.nanquantile(s, .9)), "n": int(np.isfinite(s).sum())}
    summ = {"tau": tau, "n_members": M.groupby("group").size().to_dict(), "coverage": {}, "pairs": {}, "plddt": {}}
    for grp, g in M.groupby("group"):
        summ["coverage"][grp] = {
            "n": int(len(g)), "frac_with_sites": float((g.n_sites > 0).mean()),
            "frac_with_annotation": float((g.n_annot > 0).mean()),
            "frac_annot_in_any_site": q(g.frac_annot_in_any.to_numpy(float)),
            "frac_proteins_annot_all_missed": float((g[g.n_annot > 0].n_annot_in_any == 0).mean()),
            "n_sites_with_annot_among_covered": q(g[g.n_annot_in_any > 0].n_sites_with_annot.to_numpy(float)),
            "frac_split_ge2_sites": float((g[g.n_annot_in_any > 0].n_sites_with_annot >= 2).mean()),
            "best_site_share": q(g.best_site_share.to_numpy(float)),
            "active_n_res": q(g.active_n_res.to_numpy(float)), "active_vol_A3": q(g.active_vol.to_numpy(float)),
            "active_n_res_atlas_pct": q(g.active_nres_pct.to_numpy(float)),
            "active_vol_atlas_pct": q(g.active_vol_pct.to_numpy(float)),
            "active_n_members": q(g.active_n_members.to_numpy(float)),
            "n_sites_per_protein": q(g.n_sites.to_numpy(float))}
        if grp == "classI":
            h = g[g.n_motif > 0]
            summ["coverage"][grp]["motif"] = {"n_with_motif": int(len(h)),
                                              "frac_motif_res_in_any_site": q((h.n_motif_in_any / h.n_motif).to_numpy(float)),
                                              "frac_proteins_motif_in_no_site": float((h.n_motif_in_any == 0).mean())}
    summ["atlas_sites"] = {"n_res": q(atlas_nres.astype(float)), "vol_A3": q(atlas_vol.astype(float))}
    for (pr, same), g in D.groupby(["pair", "same_aa"]):
        summ["pairs"][f"{pr}|{'same_aa' if same else 'diff_aa'}"] = {
            "n": int(len(g)), "cos_active": q(g.cos_active.to_numpy()),
            "frac_active_ge_tau": float((g.cos_active >= tau["primary"]).mean()),
            "cos_active_best_member": q(g.cos_active_best_member.to_numpy()),
            "frac_active_best_member_ge_tau": float((g.cos_active_best_member >= tau["primary"]).mean()),
            "cos_best_site": q(g.cos_best_site.to_numpy()),
            "frac_best_site_ge_tau": float((g.cos_best_site >= tau["primary"]).mean()),
            "frac_best_pair_is_both_active": float((g.best_is_active_a & g.best_is_active_b).mean()),
            "best_site_null_pct": q(g.best_site_null_pct.to_numpy()),
            "abs_dlogvol_active": q(g.abs_dlogvol_active.to_numpy()),
            "spearman_cos_active_vs_abs_dlogvol": float(spearmanr(g.cos_active, g.abs_dlogvol_active)[0])}
    summ["null_random_protein_pairs_best_site"] = {"cos": q(N.cos_best_site.to_numpy()),
                                                   "frac_ge_tau": float((N.cos_best_site >= tau["primary"]).mean()),
                                                   "n_site_pairs": q(N.n_site_pairs.to_numpy(float))}
    for grp, g in PL.groupby("group"):
        summ["plddt"][grp] = {k: q(g[k].to_numpy(float)) for k in
                              ("plddt_protein", "plddt_annot_covered", "plddt_annot_uncovered", "frac_annot_lt70")
                              if k in g}
    with open(f"{OUT}/summary.json", "w") as fo:
        json.dump(summ, fo, indent=2)
    print(json.dumps(summ, indent=1))

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    for grp, g in M.groupby("group"):
        ax[0].hist(g.frac_annot_in_any.dropna(), bins=np.linspace(0, 1, 21), alpha=.6, label=f"{grp} (n={g.frac_annot_in_any.notna().sum()})")
    ax[0].set_xlabel("fraction of annotated active-site residues in any BURROW site"); ax[0].set_ylabel("proteins")
    ax[0].legend(fontsize=8)
    labels, data = [], []
    for k in sorted(summ["pairs"]):
        pr, s = k.split("|"); g = D[(D.pair == pr) & (D.same_aa == (s == "same_aa"))]
        for col, nm in (("cos_active", "active"), ("cos_best_site", "best site")):
            labels.append(f"{pr} {s} {nm} (n={len(g)})"); data.append(g[col].to_numpy())
    labels.append("random protein pairs, best site"); data.append(N.cos_best_site.to_numpy())
    ax[1].boxplot(data, orientation="horizontal", showfliers=False)
    ax[1].set_yticks(range(1, len(labels) + 1)); ax[1].set_yticklabels(labels, fontsize=7)
    ax[1].axvline(tau["primary"], color="k", ls="--", lw=1, label=f"tau = {tau['primary']:.3f}")
    ax[1].set_xlabel("fingerprint cosine"); ax[1].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(f"{OUT}/aars_failure.png", dpi=150)


if __name__ == "__main__":
    main()
