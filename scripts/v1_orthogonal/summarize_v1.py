"""Write results/v1_orthogonal/SUMMARY.txt from the V1 tables (run after run_v1.py and sensitivity_v1.py).

Status: first attempt, not independently verified. All numbers are read from the result tables, none typed here.
"""
import json
import os

import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
OUT = os.path.join(ROOT, "results", "v1_orthogonal")
R = lambda f: pd.read_csv(os.path.join(OUT, f), sep="\t")  # noqa: E731


def main():
    st, cor = R("stats.tsv"), R("correlation_S_vs_cosine.tsv")
    sz, idt, unt = R("sensitivity_size.tsv"), R("sensitivity_identity.tsv"), R("sensitivity_untyped.tsv")
    sm = json.load(open(os.path.join(OUT, "summary.json")))
    toy = open(os.path.join(OUT, "toy_tests.txt")).read().strip()
    L = ["V1 - orthogonal (fingerprint-independent) pocket similarity, PREREG.md Addendum B",
         "STATUS: first attempt, NOT independently verified. Post hoc relative to the original pre-registration.",
         "Scripts: scripts/v1_orthogonal/ (test_pocketsim -> run_v1 -> sensitivity_v1 -> summarize_v1); seed 0.",
         "Primary score S_sup (typed CA + side-chain-centroid superposition, iterative Kabsch + Hungarian, multi-seed,",
         "normalised by the larger pocket); secondary S_pm (PocketMatch-like). Declared in README.md before real data.",
         "", "SAMPLE"]
    for _, r in st[st.score == "S_sup"].iterrows():
        L.append(f"  {r.set}: eligible {r.n_eligible:,} (A2Y task-2 records), sampled {r.n_queries:,}; "
                 f"V1a pairs scored {r.V1a_n:,}; V1b pairs scored {r.V1b_n:,}")
    L.append(f"  queries without an unrelated volume-matched random comparator: {sm['n_missing_random']}")
    L += ["", "FROZEN TESTS (primary S_sup)"]
    for _, r in st.iterrows():
        tag = "PRIMARY" if r.primary else "secondary"
        L.append(f"  [{tag}] {r.score} {r.set}: V1a P(S_NN > S_RAND) = {r.V1a_P:.3f} [exact 95% CI {r.V1a_CI_lo:.3f}, "
                 f"{r.V1a_CI_hi:.3f}] (+{r.V1a_pos}/-{r.V1a_neg}, ties {r.V1a_ties}; cluster-boot CI "
                 f"{r.V1a_clusterboot_lo:.3f}-{r.V1a_clusterboot_hi:.3f}); V1b frac S_ORTH > S_NN = {r.V1b_frac:.3f} "
                 f"[{r.V1b_CI_lo:.3f}, {r.V1b_CI_hi:.3f}] (ties {r.V1b_ties}, {r.V1b_clusters} clusters)")
        L.append(f"      median S: NN {r.median_NN:.3f}  ORTH {r.median_ORTH:.3f}  RAND {r.median_RAND:.3f}; "
                 f"frac S_ORTH > S_RAND {r.frac_ORTH_gt_RAND:.3f}")
    L += ["", "FROZEN INTERPRETATION RULE (applied verbatim to the primary score, set U):",
          f"  V1a: {sm['verdict_V1a']}", f"  V1b: {sm['verdict_V1b']}",
          "", "CORRELATION of S with fingerprint cosine (Spearman)"]
    for _, r in cor.iterrows():
        L.append(f"  {r.score} {r.set} {r.comparator}: rho {r.spearman_rho:.3f} (n {r.n})")
    L += ["", "EXPLORATORY SENSITIVITY (post hoc, added after seeing the results; not part of the frozen tests)"]
    for _, r in sz.iterrows():
        L.append(f"  size: {r.set} {r.variant}: V1a {r.V1a_P:.3f} [{r.V1a_CI_lo:.3f}, {r.V1a_CI_hi:.3f}] n {r.V1a_n}; "
                 f"V1b {r.V1b_frac:.3f} n {r.V1b_n}")
    for _, r in unt.iterrows():
        L.append(f"  untyped geometry-only S: {r.set}: V1a {r.V1a_P:.3f} [{r.V1a_CI_lo:.3f}, {r.V1a_CI_hi:.3f}]; "
                 f"V1b {r.V1b_frac:.3f}; medians NN {r.median_NN:.3f} ORTH {r.median_ORTH:.3f} RAND {r.median_RAND:.3f}")
    for _, r in idt.iterrows():
        L.append(f"  identity {r.ident_bin} {r.set} (n {r.n}): V1a {r.V1a_P:.3f}; V1b {r.V1b_frac:.3f}")
    L += ["", "CAVEATS",
          "  - S_sup is not sequence-free in a strict sense: the side-chain term requires equal coarse residue type, so",
          "    conserved residue identity raises S for close orthologs. Without types (geometry only) V1b falls into the",
          "    'mixed' range and at query-ortholog identity < 0.3 typed V1b is also < 0.8 (tables above). The frozen",
          "    V1b attribution to 'fingerprint resolution' therefore rests partly on residue-type conservation.",
          "  - V1a effect is modest in absolute terms (median S NN vs RAND above); NN pockets are closer in residue count",
          "    to the query than the volume-quintile-matched random sites; re-normalising by the smaller pocket or",
          "    restricting to near-equal sizes leaves V1a > 0.5 (sensitivity_size.tsv).",
          "  - The superposition optimum is heuristic (finite seeds); S_pm fails the toy 'random -> low' criterion.",
          "  - A PCA-seed handedness bug was found on the first real-data run (some pairs got no seed, S = 0); fixed,",
          "    regression toy test added, everything rerun (DEVIATIONS.md). Reported numbers are from the fixed run.",
          "  - Queries from the A2Y task-2 sample (one 1:1 ortholog per site); bootstrap clusters = query Ancestra root",
          "    family; random comparator = first 'unrelated' (frozen A2 fallback classifier) among seed-0 draws in the NN's",
          "    site-volume quintile; pockets on representative AFDB v6 models (pLDDT-filtered atlas pockets).",
          "", "TOY TESTS (results/v1_orthogonal/toy_tests.txt)", toy]
    open(os.path.join(OUT, "SUMMARY.txt"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
