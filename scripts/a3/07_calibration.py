"""A3 step 7: calibration split (DESIGN A3). Ancestra root families of the experimental-label sites are split in half
(seed 0). Precision-of-shared-ligand curves P(share ligand class | cosine) are fitted on unrelated site pairs with both
sites in half A (binned rates -> isotonic, i.e. monotone non-decreasing, fit weighted by bin counts) and evaluated on
pairs with both sites in half B (pairs spanning halves are not used). Outcomes: any non-generic class (E3 outcome),
specific classes ('other' excluded), small-molecule classes (nucleic_acid / peptide / other excluded).
Outputs: results/a3/calibration.tsv, calibration.json, calibration.png
Status: first attempt.
"""
import numpy as np
import pandas as pd

from common_a3 import A2, LARGE, RES, SEED, U, Labels, load_tau, log, write_json

EDGES = np.r_[-1.0, np.arange(0.40, 0.951, 0.025), 1.0001]  # cosine bins (below 0.40 pooled)
MACRO = ("nucleic_acid", "peptide")


def isotonic(y, w):
    """Pool-adjacent-violators, non-decreasing, weighted; nan bins (w = 0) carried through."""
    ok = w > 0
    yy, ww = list(y[ok].astype(float)), list(w[ok].astype(float))
    blocks = [[v, wt, 1] for v, wt in zip(yy, ww)]
    i = 0
    while i < len(blocks) - 1:
        if blocks[i][0] > blocks[i + 1][0]:
            v = (blocks[i][0] * blocks[i][1] + blocks[i + 1][0] * blocks[i + 1][1]) / (blocks[i][1] + blocks[i + 1][1])
            blocks[i] = [v, blocks[i][1] + blocks[i + 1][1], blocks[i][2] + blocks[i + 1][2]]
            del blocks[i + 1]
            i = max(i - 1, 0)
        else:
            i += 1
    fit = np.concatenate([[v] * n for v, _, n in blocks]) if blocks else np.zeros(0)
    out = np.full(len(y), np.nan)
    out[ok] = fit
    return out


def main():
    tau = load_tau()["tau_cosine"]
    clf = A2.load_classifier()
    S = A2.Sites(clf)
    Lb = Labels()
    e = np.load(f"{LARGE}/pairs_exp.npz")
    cls = np.load(f"{LARGE}/pairs_exp_cls_rechecked.npy")
    m = cls == U
    a, b, cos = e["a"][m].astype(np.int64), e["b"][m].astype(np.int64), e["cos"][m]
    fam = S.root_family
    fams = np.unique(fam[np.r_[a, b]])
    rng = np.random.default_rng(SEED)
    half_a = set(rng.permutation(fams)[: len(fams) // 2].tolist())
    ina = np.isin(fam, list(half_a))
    fit_sel = ina[a] & ina[b]
    rep_sel = ~ina[a] & ~ina[b]
    sm = np.int64(0); spec = ~Lb.nonspecific
    for c in Lb.classes:
        if c not in MACRO and c not in ("other",):
            sm |= np.int64(1) << Lb.bit[c]
    outcomes = {"any_class": (Lb.exp[a] & Lb.exp[b]) != 0,
                "specific_class": (Lb.exp[a] & Lb.exp[b] & spec) != 0,
                "small_molecule_class": (Lb.exp[a] & Lb.exp[b] & sm) != 0}
    k = np.clip(np.searchsorted(EDGES, cos, side="right") - 1, 0, len(EDGES) - 2)
    rows, js = [], {"tau": tau, "n_families": int(len(fams)), "n_pairs_fit": int(fit_sel.sum()),
                    "n_pairs_report": int(rep_sel.sum())}
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5))
    mid = np.r_[0.375, (EDGES[1:-1] + EDGES[2:]) / 2]
    for ax, (name, y) in zip(axes, outcomes.items()):
        nA = np.bincount(k[fit_sel], minlength=len(EDGES) - 1).astype(float)
        hA = np.bincount(k[fit_sel], weights=y[fit_sel].astype(float), minlength=len(EDGES) - 1)
        nB = np.bincount(k[rep_sel], minlength=len(EDGES) - 1).astype(float)
        hB = np.bincount(k[rep_sel], weights=y[rep_sel].astype(float), minlength=len(EDGES) - 1)
        pA = np.divide(hA, nA, out=np.full(len(nA), np.nan), where=nA > 0)
        pB = np.divide(hB, nB, out=np.full(len(nB), np.nan), where=nB > 0)
        fit = isotonic(pA, nA)
        # carry the fit forward into bins with no fit data (monotone extension)
        fit = pd.Series(fit).ffill().bfill().to_numpy()
        okb = nB > 0
        cal_err = float(np.nansum(nB[okb] * np.abs(fit[okb] - pB[okb])) / nB[okb].sum())
        hiA, hiB = fit_sel & (cos >= tau["primary"]), rep_sel & (cos >= tau["primary"])
        pred_hi = float(np.sum(fit[k[hiB]]) / max(hiB.sum(), 1))
        obs_hi = float(y[hiB].mean()) if hiB.any() else np.nan
        js[name] = {"precision_at_tau_fit_half": float(y[hiA].mean()) if hiA.any() else None,
                    "precision_at_tau_report_half_observed": obs_hi,
                    "precision_at_tau_report_half_predicted": pred_hi, "n_high_fit": int(hiA.sum()),
                    "n_high_report": int(hiB.sum()), "base_rate_report": float(y[rep_sel].mean()),
                    "weighted_abs_calibration_error_report": cal_err}
        for i in range(len(nA)):
            rows.append(dict(outcome=name, bin_lo=EDGES[i], bin_hi=EDGES[i + 1], n_fit=nA[i], p_fit=pA[i],
                             iso_fit=fit[i], n_report=nB[i], p_report=pB[i]))
        ax.plot(mid, fit, "-", color="#3b6ea5", label="isotonic fit (half A)")
        ax.scatter(mid[okb], pB[okb], s=np.clip(np.sqrt(nB[okb]), 4, 80), color="#b5523b", label="observed (half B)")
        ax.axvline(tau["primary"], color="k", ls="--", lw=1)
        ax.set_yscale("log"); ax.set_xlabel("cosine"); ax.set_ylabel("P(shared ligand class)")
        ax.set_title(name); ax.legend(fontsize=8)
        log(name, js[name])
    fig.tight_layout(); fig.savefig(f"{RES}/calibration.png", dpi=150)
    pd.DataFrame(rows).to_csv(f"{RES}/calibration.tsv", sep="\t", index=False)
    write_json(js, f"{RES}/calibration.json")


if __name__ == "__main__":
    main()
