"""A2 step 2: class-stratified site-pair samples for homologous classes + exact class sizes (DESIGN A2; PREREG A.9).

Outputs (data/large/a2/<mode>/):
  strat_<class>.npz  for ortholog / paralog_same_species / paralog_between_species (Ancestra root-family sampler,
                     scripts/orthology/orthology.sample_family_pairs restricted to atlas proteins with >= 1 site,
                     <= FAMILY_CAP protein pairs per family per class, seed 0, inverse-probability weights), and
                     oma_ortholog (all cross-species protein pairs inside each OMA group, PREREG A.10; weight 1).
                     All site x site pairs of each protein pair; arrays a, b (site rows), w, cos, dlogv, cell, cls
                     (classifier output, for the cross-tab).
  strat_remote_key.npz  remote homologs sampled via shared Pfam clan/family keys: draw key L with prob.
                     C(m_L,2)/T, then a uniform member pair of L; pair inclusion prob. per draw = n_shared/T, so
                     weight = 1/n_shared (n_shared = number of shared pfam_clan_or_fam keys). Kept: classifier class
                     remote_homolog. Covers only the Pfam-sharing part of the remote class; combined with the random
                     sample for the rest in 03_e1_e2.py (stratified estimator).
<RES>/class_sizes_exact.json: exact N_c (site pairs) for ortholog / paralog_same / paralog_between and N_total.

Status: first attempt.
"""
import os
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

from common_a2 import (BANNER, CLASS_NAMES, FAMILY_CAP, LARGE, MODE, P, RES, SEED_TAU, GPUFingerprints, Sites,
                       classify, load_classifier, log, write_json)
from a2lib import cell_index

REMOTE_KEY_DRAWS = 1_000_000  # protein-pair draws for the key-based remote sample (precision only; not PREREG)
ANCESTRA_CLASSES = ["ortholog", "paralog_same_species", "paralog_between_species"]


def _atlas_orthology_index(site_accessions):
    from orthology import OrthologyIndex
    d = P("data", "derived")
    ht = pd.read_parquet(os.path.join(d, "hog_table.parquet"))
    ht = ht[ht.accession.isin(site_accessions)].reset_index(drop=True)
    lv = pd.read_csv(os.path.join(d, "orthology_levels.tsv"), sep="\t")
    spl = pd.read_csv(os.path.join(d, "species_pair_lca.tsv"), sep="\t")
    return OrthologyIndex.from_frames(ht, lv, spl)


def _sample_class(args):
    cls, accs = args
    from orthology import sample_family_pairs
    O = _atlas_orthology_index(accs)
    df = sample_family_pairs(O, cls, cap=FAMILY_CAP, seed=SEED_TAU)
    return cls, df[["family", "acc_a", "acc_b", "n_class_in_family", "n_sampled", "n_is_estimate", "weight"]]


def exact_class_sizes(clf, S: Sites):
    """Exact site-pair counts for the Ancestra classes from per-protein site counts (no sampling)."""
    O = clf.O
    ns = np.zeros(len(O.acc), np.int64)
    pidx = O.index_of(S.prot_names)
    assert (pidx >= 0).all()
    ns[pidx] = S.n_sites_prot
    nsp = len(O.species)
    has = ns > 0
    # within family: total and same-species site pairs
    fam_codes, _ = pd.factorize(O.family)
    df = pd.DataFrame({"f": fam_codes[has], "s": O.sp[has], "n": ns[has], "n2": ns[has] ** 2})
    fs = df.groupby(["f", "s"]).agg(n=("n", "sum"), n2=("n2", "sum")).reset_index()
    same_sp = int(((fs.n ** 2 - fs.n2) // 2).sum())
    ff = fs.groupby("f").agg(n=("n", "sum"), sq=("n", lambda x: (x ** 2).sum())).reset_index()
    between_fam = int(((ff.n ** 2 - ff.sq) // 2).sum())  # within family, different species
    # orthologs: for each internal level column k, HOG x species site sums X_k; pairs (s<t) with LCA column k
    orth = 0
    for k in range(O.H.shape[1]):
        h = O.H[:, k]
        m = has & (h >= 0)
        if not m.any():
            continue
        st = np.argwhere(np.triu(O.lca_col == k, 1))
        if len(st) == 0:
            continue
        hc, hinv = np.unique(h[m], return_inverse=True)
        X = np.zeros((len(hc), nsp), np.float64)
        np.add.at(X, (hinv, O.sp[m]), ns[m].astype(np.float64))
        Gk = X.T @ X
        orth += int(round(Gk[st[:, 0], st[:, 1]].sum()))
    return {"ortholog": orth, "paralog_same_species": same_sp, "paralog_between_species": between_fam - orth}


def expand_and_score(S, G, clf, acc_a, acc_b, w_prot):
    pa = pd.Index(S.prot_names).get_indexer(acc_a)
    pb = pd.Index(S.prot_names).get_indexer(acc_b)
    assert (pa >= 0).all() and (pb >= 0).all()
    sa, sb, pair = S.site_pairs_of_protein_pairs(pa, pb)
    c = classify(clf, sa, sb)
    return dict(a=sa.astype(np.int32), b=sb.astype(np.int32), w=np.asarray(w_prot, np.float64)[pair],
                pair=pair.astype(np.int64), cos=G.cos(sa, sb),
                dlogv=np.abs(S.logv[sa] - S.logv[sb]).astype(np.float32),
                cell=cell_index(S.vq[sa], S.vq[sb]).astype(np.int8), cls=c)


def oma_pairs(S, clf):
    o = pd.read_parquet(P("data", "derived", "oma_group_membership.parquet"))
    o = o[o.accession.isin(pd.Index(S.prot_names))]
    o = o.assign(sp=clf.O.sp[clf.O.index_of(o.accession)])
    o = o.sort_values(["oma_group", "accession"])
    A, B = [], []
    for _, g in o.groupby("oma_group"):
        if len(g) < 2:
            continue
        acc, sp = g.accession.to_numpy(), g.sp.to_numpy()
        i, j = np.triu_indices(len(acc), 1)
        k = sp[i] != sp[j]
        A.append(acc[i[k]]); B.append(acc[j[k]])
    return np.concatenate(A), np.concatenate(B)


def remote_key_sample(S, clf, n_draws=REMOTE_KEY_DRAWS, seed=SEED_TAU):
    lab = pd.read_parquet(P("data", "derived", "homology_labels.parquet"), columns=["accession", "pfam_clan_or_fam"])
    lab = lab[lab.accession.isin(pd.Index(S.prot_names))]
    ex = lab.explode("pfam_clan_or_fam").dropna()
    ex = ex.drop_duplicates()
    keys, kinv = np.unique(ex.pfam_clan_or_fam.to_numpy().astype(str), return_inverse=True)
    accs = ex.accession.to_numpy()
    o = np.argsort(kinv, kind="stable")
    accs_sorted = accs[o]
    m = np.bincount(kinv, minlength=len(keys)).astype(np.int64)
    ptr = np.r_[0, np.cumsum(m)]
    pairs_per_key = m * (m - 1) / 2
    T = pairs_per_key.sum()
    rng = np.random.default_rng(seed)
    L = rng.choice(len(keys), n_draws, p=pairs_per_key / T)
    i = rng.integers(0, m[L]); j = rng.integers(0, m[L] - 1)
    j = j + (j >= i)  # distinct member
    a, b = accs_sorted[ptr[L] + i], accs_sorted[ptr[L] + j]
    # number of shared keys per drawn pair (weight = 1 / n_shared; inclusion prob. per draw = n_shared / T)
    sets = dict(zip(lab.accession, lab.pfam_clan_or_fam))
    n_shared = np.fromiter((len(set(sets[x]) & set(sets[y])) for x, y in zip(a, b)), np.int64, len(a))
    assert (n_shared >= 1).all()
    return a, b, 1.0 / n_shared, float(T)


def main():
    log(BANNER)
    clf = load_classifier()
    S = Sites(clf)
    sizes = exact_class_sizes(clf, S)
    sizes["N_total"] = S.n_total_cross_protein()
    log("exact sizes", sizes)
    write_json({"mode": MODE, "unit": "unordered cross-protein site pairs", **sizes,
                "method": "exact from per-protein site counts (Ancestra HOG/family tables)"},
               os.path.join(RES, "class_sizes_exact.json"))
    accs = pd.Index(S.prot_names)
    with ProcessPoolExecutor(3) as ex:
        samples = dict(ex.map(_sample_class, [(c, accs) for c in ANCESTRA_CLASSES]))
    G = GPUFingerprints(S)
    meta = {}
    for c, df in samples.items():
        df.to_parquet(os.path.join(LARGE, f"strat_{c}_protein_pairs.parquet"), index=False)
        r = expand_and_score(S, G, clf, df.acc_a.to_numpy(), df.acc_b.to_numpy(), df.weight.to_numpy())
        r["family"] = df.family.to_numpy()[r["pair"]]
        agree = float((r["cls"] == CLASS_NAMES.index(c)).mean())
        meta[c] = dict(protein_pairs=len(df), site_pairs=len(r["a"]), families=int(df.family.nunique()),
                       classifier_agreement=agree)
        log(c, meta[c])
        np.savez(os.path.join(LARGE, f"strat_{c}.npz"), **r)
    a, b = oma_pairs(S, clf)
    r = expand_and_score(S, G, clf, a, b, np.ones(len(a)))
    meta["oma_ortholog"] = dict(protein_pairs=len(a), site_pairs=len(r["a"]),
                                classifier_classes=dict(zip(CLASS_NAMES, np.bincount(r["cls"], minlength=8).tolist())))
    log("oma", meta["oma_ortholog"])
    np.savez(os.path.join(LARGE, "strat_oma_ortholog.npz"), **r)
    a, b, w, T = remote_key_sample(S, clf)
    r = expand_and_score(S, G, clf, a, b, w)
    keep = r["cls"] == CLASS_NAMES.index("remote_homolog")
    meta["remote_key"] = dict(draws=len(a), site_pairs=len(keep), kept_remote_site_pairs=int(keep.sum()),
                              T_pairs_sharing_key=T,
                              classes=dict(zip(CLASS_NAMES, np.bincount(r["cls"], minlength=8).tolist())))
    log("remote_key", meta["remote_key"])
    np.savez(os.path.join(LARGE, "strat_remote_key.npz"), **{k: v[keep] for k, v in r.items()})
    write_json({"mode": MODE, "banner": BANNER, "family_cap": FAMILY_CAP, "seed": SEED_TAU, **meta},
               os.path.join(RES, "stratified_samples_summary.json"))


if __name__ == "__main__":
    main()
