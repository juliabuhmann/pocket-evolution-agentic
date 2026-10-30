"""A2 step 1: random cross-protein site-pair null samples (PREREG NULL_SAMPLE, TAU_PRIMARY, A.2).

For seeds 0 and 1: NULL_SAMPLE_N uniform unordered cross-protein site pairs -> relationship class (classify.py,
MODE-dependent, see common_a2.py), fp32 cosine of representative fingerprints (GPU), |delta log site volume|,
volume-quintile cell. Saved to data/large/a2/<mode>/null_seed{s}.npz.
TAU_* = percentiles (99.9 primary; 99, 99.99 sensitivity) of seed-0 *unrelated* cosines -> <RES>/tau.json.
Size-only baseline (DESIGN A2): size similarity = -|delta log volume|, thresholds at the same percentiles.

Status: first attempt.
"""
import os

import numpy as np

from common_a2 import (BANNER, CLASS_NAMES, LARGE, MODE, NULL_SAMPLE_N, RES, SEED_PU, SEED_TAU, TAU_PCTS,
                       GPUFingerprints, Sites, classify, load_classifier, log, random_cross_protein_pairs,
                       write_json)
from a2lib import cell_index


def main():
    log(BANNER)
    clf = load_classifier()
    S = Sites(clf)
    G = GPUFingerprints(S)
    U = CLASS_NAMES.index("unrelated")
    summary = {"mode": MODE, "banner": BANNER, "n_sites": S.n, "N_total_cross_protein_site_pairs": S.n_total_cross_protein()}
    for seed in (SEED_TAU, SEED_PU):
        out = os.path.join(LARGE, f"null_seed{seed}.npz")
        a, b = random_cross_protein_pairs(S, NULL_SAMPLE_N, seed)
        log("seed", seed, "pairs", len(a))
        c = classify(clf, a, b)
        cos = G.cos(a, b)
        dlv = np.abs(S.logv[a] - S.logv[b]).astype(np.float32)
        cell = cell_index(S.vq[a], S.vq[b]).astype(np.int8)
        np.savez(out, a=a.astype(np.int32), b=b.astype(np.int32), cls=c, cos=cos, dlogv=dlv, cell=cell)
        cnt = np.bincount(c, minlength=len(CLASS_NAMES))
        summary[f"seed{seed}_class_counts"] = dict(zip(CLASS_NAMES, cnt.tolist()))
        log("seed", seed, dict(zip(CLASS_NAMES, cnt.tolist())))
        if seed == SEED_TAU:
            cu = cos[c == U].astype(np.float64)
            su = -dlv[c == U].astype(np.float64)
            tau = {k: float(np.percentile(cu, q)) for k, q in TAU_PCTS.items()}
            tau_size = {k: float(np.percentile(su, q)) for k, q in TAU_PCTS.items()}
    write_json({"mode": MODE, "banner": BANNER, "source": "seed-0 random cross-protein site pairs, class unrelated",
                "n_unrelated_seed0": int((np.load(os.path.join(LARGE, f"null_seed{SEED_TAU}.npz"))["cls"] == U).sum()),
                "percentiles": TAU_PCTS, "tau_cosine": tau,
                "tau_size_similarity_neg_abs_dlogvol": tau_size}, os.path.join(RES, "tau.json"))
    write_json(summary, os.path.join(RES, "null_samples_summary.json"))
    log("tau", tau, "tau_size", tau_size)


if __name__ == "__main__":
    main()
