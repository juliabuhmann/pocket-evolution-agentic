"""A3 step 3: E3 (PREREG E3 + Addendum A.3) on experimental-label site pairs, plus sensitivities and controls.

Universe  : unrelated cross-protein site pairs, both sites with >= 1 experimental non-generic ligand class
            (data/large/a3/pairs_exp.npz). Unrelated pairs in the high cells (cos >= tau) were rechecked with pairwise
            Foldseek (02_foldseek_recheck.py; PREREG A.6): E < FOLDSEEK_EVALUE -> remote homolog, TM (proxy, see 02)
            >= 0.5 -> same-fold-unclear (same precedence as scripts/orthology/classify.py: remote > fold > unrelated).
Primary   : exposure cos >= TAU_PRIMARY, outcome = share >= 1 non-generic class, MH OR over 90 strata,
            permutation p (1,000, seed 0, labels permuted among sites within volume-quintile x burrow-tertile cells),
            cluster-bootstrap CI (1,000, seed 0; cluster = pocket-domain CATH superfamily else Ancestra root family).
Also      : size-only OR (A.3), per-class ORs (BH), homologous classes, expected vs observed, tau 99 / 99.99,
            outcome excluding the catch-all 'other' class, shuffled-label negative control, inferred-label sensitivity.
Outputs   : results/a3/e3_*.tsv, e3_summary.json, e3_forest.png
Status: first attempt.
"""
import numpy as np
import pandas as pd

from common_a3 import (A2, CLASS_NAMES, LARGE, N_BOOT, N_PERM, RES, SEED, U, L, Labels, burrow_tertiles, load_tau,
                       log, torch_setup, write_json)

FS_CACHE = f"{LARGE}/foldseek_recheck.parquet"
FOLDSEEK_EVALUE = float(A2.PREREG["FOLDSEEK_EVALUE"])
SAME_FOLD_TM = 0.5  # PREREG A.6 / A.14
DEV = "cuda"
MACROMOLECULE_CLASSES = ("nucleic_acid", "peptide")  # macromolecular partners (surface patches, not small-molecule pockets)
NONSPECIFIC = ("other",)


def recheck(cls, a, b, acc, fs, sel):
    """Apply pairwise Foldseek results to pairs in `sel` (bool) whose class is unrelated. Returns (cls, checked)."""
    cls = cls.copy()
    x, y = acc[a[sel]], acc[b[sel]]
    sw = x > y
    k = pd.DataFrame({"acc_a": np.where(sw, y, x), "acc_b": np.where(sw, x, y)})
    m = k.merge(fs[["acc_a", "acc_b", "evalue", "tm_max"]], how="left", on=["acc_a", "acc_b"])
    checked = np.zeros(len(cls), bool)
    idx = np.flatnonzero(sel)
    has = m.evalue.notna().to_numpy() | m.tm_max.notna().to_numpy() | k.set_index(["acc_a", "acc_b"]).index.isin(
        fs.set_index(["acc_a", "acc_b"]).index)
    checked[idx] = has
    hom = np.nan_to_num(m.evalue.to_numpy(float), nan=np.inf) < FOLDSEEK_EVALUE
    fold = np.nan_to_num(m.tm_max.to_numpy(float), nan=-1) >= SAME_FOLD_TM
    c = cls[idx]
    isu = c == U
    c[isu & fold] = CLASS_NAMES.index("same_fold_unclear")
    c[isu & hom] = CLASS_NAMES.index("remote_homolog")
    cls[idx] = c
    return cls, checked


class Universe:
    def __init__(self, a, b, st, cluster, mask, site_cell):
        sites = np.unique(np.r_[a, b])
        self.la, self.lb = np.searchsorted(sites, a), np.searchsorted(sites, b)
        cl, self.ccode = np.unique(cluster[sites], return_inverse=True)
        self.K = len(cl)
        self.ca, self.cb = self.ccode[self.la], self.ccode[self.lb]
        self.mask = mask[sites]
        self.cell = site_cell[sites]
        self.st = st.astype(np.int64)
        self.sites = sites

    def outcome(self, mask=None, bits=None):
        m = self.mask if mask is None else mask
        if bits is not None:
            m = m & bits
        return (m[self.la] & m[self.lb]) != 0

    def stats(self, exposed, outcome, boot=True, w=None, seed=SEED):
        T = L.tables(self.st, exposed, outcome, w)
        r = {"mh_or": float(L.mh_or(T)), "crude_or": float(L.crude_or(T)), "n_pairs": float(T.sum()),
             "n_exposed": float(T[:, :2].sum()), "n_exposed_same": float(T[:, 0].sum()),
             "n_unexposed_same": float(T[:, 2].sum())}
        if boot:
            ag = L.Agg2x2(self.ca, self.cb, self.st, exposed, outcome, w)
            bo = ag.boot_or(N_BOOT, seed, device=DEV, K=self.K)
            lo, hi = L.percentile_ci(np.log(bo))
            r.update(ci_lo=float(np.exp(lo)), ci_hi=float(np.exp(hi)), n_boot_finite=int(np.isfinite(bo).sum()))
        return r


def main():
    torch_setup()
    tau = load_tau()
    tc, ts = tau["tau_cosine"], tau["tau_size_similarity_neg_abs_dlogvol"]
    clf = A2.load_classifier()
    S = A2.Sites(clf)
    S.bt = burrow_tertiles()
    acc = S.acc.astype(str)
    Lb = Labels()
    site_cell = S.vq * 3 + S.bt
    e = dict(np.load(f"{LARGE}/pairs_exp.npz"))
    fs = pd.read_parquet(FS_CACHE)
    a, b, cos = e["a"].astype(np.int64), e["b"].astype(np.int64), e["cos"]
    hi_sel = (e["cls"] == U) & (cos >= tc["primary"])
    cls, checked = recheck(e["cls"], a, b, acc, fs, (e["cls"] == U) & (cos >= tc["sens_99"]))
    out = {"tau": tc, "tau_size": ts}
    out["recheck_primary_high"] = {
        "n_unrelated_high_annotation": int(hi_sel.sum()), "n_checked": int(checked[hi_sel].sum()),
        "reclassified": {CLASS_NAMES[k]: int(v) for k, v in
                         zip(*np.unique(cls[hi_sel], return_counts=True))}}
    low = fs.merge(pd.read_parquet(f"{LARGE}/foldseek_recheck_sources.parquet"), on=["acc_a", "acc_b"]) \
        if __import__("os").path.exists(f"{LARGE}/foldseek_recheck_sources.parquet") else None
    if low is not None:
        lw = low[low.src == "exp_low_sample"]
        out["hidden_homology_low_cells_protein_pairs"] = {
            "n": int(len(lw)), "foldseek_hit": float(lw.foldseek_hit.mean()),
            "tm_ge_0.5_no_hit": float(((lw.tm_max >= SAME_FOLD_TM) & ~lw.foldseek_hit).mean())}
    hh = (e["cls"] == U) & (cos >= tc["primary"])
    out["hidden_homology_high_cells_site_pairs"] = float((cls[hh] != U).mean())
    np.save(f"{LARGE}/pairs_exp_cls_rechecked.npy", cls)
    log(out)

    # ----- E3 universe (primary)
    uni = cls == U
    # pairs in the tau_99 band not rechecked stay 'unrelated' only if checked or below tau_99
    Uv = Universe(a[uni], b[uni], e["st"][uni], S.cluster, Lb.exp, site_cell)
    c_u, dl_u = cos[uni], e["dlogv"][uni]
    same = Uv.outcome()
    same_spec = Uv.outcome(bits=~Lb.nonspecific)
    rows = []

    def add(name, exposed, outcome, boot=True, **kw):
        r = Uv.stats(exposed, outcome, boot=boot)
        r.update(analysis=name, **kw)
        rows.append(r)
        log(name, {k: r[k] for k in ("mh_or", "crude_or", "n_exposed", "n_exposed_same") if k in r},
            r.get("ci_lo"), r.get("ci_hi"))
        return r

    ex = c_u >= tc["primary"]
    add("primary", ex, same)
    for k in ("sens_99", "sens_99.99"):
        add(f"tau_{k}", c_u >= tc[k], same, note="pairs between tau_99 and tau rechecked only if --sens ran")
    add("outcome_specific_classes", ex, same_spec)
    # size-only control (A.3): exposure |dlogv| <= size threshold (A2 tau.json; ties at 0)
    size_thr = -ts["primary"]
    add("size_only_A2_threshold", dl_u <= size_thr + 1e-9, same, thr=size_thr)
    # size-only, count-matched: same number of exposed pairs as the cosine exposure (ties broken at random, seed 0)
    rng = np.random.default_rng(SEED)
    order = np.lexsort((rng.random(len(dl_u)), dl_u))
    exs = np.zeros(len(dl_u), bool); exs[order[:int(ex.sum())]] = True
    add("size_only_count_matched", exs, same)
    # shuffled-label negative control (global shuffle of label sets among universe sites, seed 0)
    shuf = Uv.mask[np.random.default_rng(SEED).permutation(len(Uv.mask))]
    add("negative_shuffled_labels", ex, Uv.outcome(mask=shuf))
    # ----- permutation tests (primary, size count-matched) + per-class
    bits = list(range(len(Lb.classes)))
    pt = L.perm_test(Uv.la, Uv.lb, Uv.mask, Uv.cell, Uv.st, ex, N_PERM, SEED, device=DEV, class_bits=bits)
    rows[0]["perm_p"] = float(pt["p"][0])
    rows[0]["perm_or_median"] = float(np.median(pt["or_perm"][:, 0]))
    rows[0]["perm_or_95"] = [float(x) for x in np.percentile(pt["or_perm"][:, 0], [2.5, 97.5])]
    np.save(f"{LARGE}/perm_or_primary.npy", pt["or_perm"])
    ps = L.perm_test(Uv.la, Uv.lb, Uv.mask, Uv.cell, Uv.st, exs, N_PERM, SEED, device=DEV)
    for r in rows:
        if r["analysis"] == "size_only_count_matched":
            r["perm_p"] = float(ps["p"][0])
    # ----- small-molecule restriction (added after seeing that nucleic_acid dominates the high cells; not in PREREG)
    sm_bits = np.int64(0)
    for c in Lb.classes:
        if c not in MACROMOLECULE_CLASSES + NONSPECIFIC:
            sm_bits |= np.int64(1) << Lb.bit[c]
    add("outcome_small_molecule_classes", ex, Uv.outcome(bits=sm_bits))
    m_sm = uni & ((Lb.exp[a] & sm_bits) != 0) & ((Lb.exp[b] & sm_bits) != 0)
    Us = Universe(a[m_sm], b[m_sm], e["st"][m_sm], S.cluster, Lb.exp & sm_bits, site_cell)
    ex_s = cos[m_sm] >= tc["primary"]
    r = Us.stats(ex_s, Us.outcome()); r.update(analysis="small_molecule_universe"); rows.append(r); log(r)
    pts = L.perm_test(Us.la, Us.lb, Us.mask, Us.cell, Us.st, ex_s, N_PERM, SEED, device=DEV)
    r["perm_p"] = float(pts["p"][0])
    dls = e["dlogv"][m_sm]
    o2 = np.lexsort((np.random.default_rng(SEED).random(len(dls)), dls))
    exs2 = np.zeros(len(dls), bool); exs2[o2[:int(ex_s.sum())]] = True
    r = Us.stats(exs2, Us.outcome()); r.update(analysis="small_molecule_universe_size_only_count_matched")
    rows.append(r); log(r)
    for k in ("sens_99", "sens_99.99"):
        r = Us.stats(cos[m_sm] >= tc[k], Us.outcome()); r.update(analysis=f"small_molecule_universe_tau_{k}")
        rows.append(r); log(r)
    pd.DataFrame(rows).to_csv(f"{RES}/e3_main.tsv", sep="\t", index=False)

    # ----- per-class ORs (outcome: both sites carry class L, among pairs where >= 1 side carries L)
    pc = []
    for i, cname in enumerate(Lb.classes):
        bit = np.int64(1) << i
        ha, hb = (Uv.mask[Uv.la] & bit) != 0, (Uv.mask[Uv.lb] & bit) != 0
        sel = ha | hb
        if sel.sum() == 0:
            continue
        T = L.tables(Uv.st[sel], ex[sel], (ha & hb)[sel])
        ag = L.Agg2x2(Uv.ca[sel], Uv.cb[sel], Uv.st[sel], ex[sel], (ha & hb)[sel])
        bo = ag.boot_or(N_BOOT, SEED, device=DEV, K=Uv.K)
        lo, hi = L.percentile_ci(np.log(bo))
        ee = L.expected_same(Uv.st[sel], ex[sel], (ha & hb)[sel])
        pc.append(dict(ligand_class=cname, n_pairs=int(sel.sum()), n_high=int(ex[sel].sum()),
                       obs_high_both=ee["observed"], exp_high_both_strat=ee["expected_strat"],
                       mh_or=float(L.mh_or(T)), ci_lo=float(np.exp(lo)), ci_hi=float(np.exp(hi)),
                       perm_p=float(pt["p"][1 + i])))
    pc = pd.DataFrame(pc)
    pc["bh_q"] = L.bh(pc.perm_p.to_numpy())
    pc.to_csv(f"{RES}/e3_per_class.tsv", sep="\t", index=False)
    log("per class\n", pc.to_string())

    # ----- expected vs observed among unrelated high pairs
    eo = L.expected_same(Uv.st, ex, same)
    eo_spec = L.expected_same(Uv.st, ex, same_spec)
    out["expected_vs_observed"] = {"any_class": eo, "specific_classes": eo_spec}

    # ----- homologous classes (same estimator, same tau; no Foldseek recheck needed)
    hom = []
    for k, cn in enumerate(CLASS_NAMES):
        if cn == "same_protein":
            continue
        m = cls == k
        if m.sum() < 100:
            continue
        Uc = Universe(a[m], b[m], e["st"][m], S.cluster, Lb.exp, site_cell)
        exc = cos[m] >= tc["primary"]
        r = Uc.stats(exc, Uc.outcome())
        r.update(rel_class=cn, p_high=float(exc.mean()), p_same=float(Uc.outcome().mean()),
                 p_same_given_high=float(Uc.outcome()[exc].mean()) if exc.any() else np.nan)
        hom.append(r)
        log(cn, r["mh_or"], r.get("ci_lo"), r.get("ci_hi"))
    pd.DataFrame(hom).to_csv(f"{RES}/e3_by_relationship_class.tsv", sep="\t", index=False)

    # ----- inferred-label sensitivity (all labels, exp | inf): exact high pairs + weighted random sample
    h = np.load(f"{LARGE}/pairs_inf_high.npz"); smp = np.load(f"{LARGE}/pairs_inf_sample.npz")
    w0 = float(smp["w"])
    inf_rows = []
    for k in ("primary", "sens_99", "sens_99.99"):
        t = tc[k]
        mh = (h["cls"] == U) & (h["cos"] >= t)
        ms = (smp["cls"] == U) & (smp["cos"] < t)
        aa = np.r_[h["a"][mh], smp["a"][ms]].astype(np.int64)
        bb = np.r_[h["b"][mh], smp["b"][ms]].astype(np.int64)
        st = np.r_[h["st"][mh], smp["st"][ms]]
        ww = np.r_[np.ones(mh.sum()), np.full(ms.sum(), w0)]
        exi = np.r_[np.ones(mh.sum(), bool), np.zeros(ms.sum(), bool)]
        Ui = Universe(aa, bb, st, S.cluster, Lb.any, site_cell)
        r = Ui.stats(exi, Ui.outcome(), w=ww)
        r.update(analysis=f"inferred_labels_tau_{k}", note="annotation-based unrelated; high cells not Foldseek-rechecked")
        inf_rows.append(r)
        log(r)
    pd.DataFrame(inf_rows).to_csv(f"{RES}/e3_inferred_sensitivity.tsv", sep="\t", index=False)
    write_json(out, f"{RES}/e3_summary.json")

    # ----- forest plot
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    main_df = pd.DataFrame(rows)
    fig, axes = plt.subplots(1, 2, figsize=(12, 6))
    for ax, df, lab in ((axes[0], main_df, "analysis"), (axes[1], pd.DataFrame(hom), "rel_class")):
        y = np.arange(len(df))
        ax.errorbar(df.mh_or, y, xerr=[df.mh_or - df.ci_lo, df.ci_hi - df.mh_or], fmt="o", color="#3b6ea5")
        ax.axvline(1, color="grey", lw=1, ls="--")
        ax.set_yticks(y); ax.set_yticklabels(df[lab]); ax.set_xscale("log"); ax.set_xlabel("MH odds ratio (95% cluster-bootstrap CI)")
        ax.invert_yaxis()
    axes[0].set_title("E3 among unrelated pairs (experimental labels)")
    axes[1].set_title("Same estimator by relationship class (tau primary)")
    fig.tight_layout(); fig.savefig(f"{RES}/e3_forest.png", dpi=150)
    fig, ax = plt.subplots(figsize=(7, 7))
    pcs = pc.sort_values("mh_or")
    y = np.arange(len(pcs))
    ok = np.isfinite(pcs.mh_or)
    ax.errorbar(pcs.mh_or[ok], y[ok], xerr=[(pcs.mh_or - pcs.ci_lo)[ok].clip(lower=0), (pcs.ci_hi - pcs.mh_or)[ok].clip(lower=0)],
                fmt="o", color="#3b6ea5")
    for yy, q in zip(y, pcs.bh_q):
        if q < 0.05:
            ax.text(ax.get_xlim()[1] if False else 1.02, yy, "*", transform=ax.get_yaxis_transform(), va="center")
    ax.axvline(1, color="grey", lw=1, ls="--"); ax.set_xscale("log")
    ax.set_yticks(y); ax.set_yticklabels(pcs.ligand_class)
    ax.set_xlabel("MH OR (both sites carry class | >= 1 does), cos >= tau vs < tau; * BH q < 0.05")
    ax.set_title("E3 per ligand class, unrelated pairs")
    fig.tight_layout(); fig.savefig(f"{RES}/e3_per_class.png", dpi=150)


if __name__ == "__main__":
    main()
