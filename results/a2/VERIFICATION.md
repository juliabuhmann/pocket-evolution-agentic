# A2 — independent verification (2026-10-28)

Verdict: **CONFIRMED.** All headline numbers reproduce within sampling error, and no implementation errors were found.
One minor note on pocket rows vs representative rows is listed below.

Method: re-implemented without reading or importing scripts/a2. I used the shared classifier scripts/orthology/classify.py
in fallback mode: no all-vs-all hit file exists, and in_foldseek = Foldseek-DB membership. Scripts and logs are in
results/a2/verification/: verify_a2.py (log verify.log, output verify_a2.json), spotcheck_a2.py (spot.log) and
nn_member_rows.py (nn_member_rows.log). GPU 3, peak memory under 6 GB.
My samples:
- 10 M uniform cross-protein site pairs each for seed 0 and seed 1 (A2 used 20 M each).
- 5 M uniform same-root-family cross-protein site pairs (seed 0), used for the Ancestra classes. This sample is
  uncapped, whereas A2 caps at ≤ 2,000 pairs per family with IPW.
- All 1.78 M sites for the NN view.

## Integrity checks
- **Pocket→site mapping:** each of the 1,788,750 pocket rows belongs to exactly one site. rep_pocket_id equals
  pocket_meta[rep_row] for 100 % of sites. Accessions agree for every member row.
- **N_total** = 1,586,687,340,358 cross-protein unordered site pairs, identical to A2.
- **Same-protein leakage:** none.
  - No query's own row appears in its kNN list.
  - Every top-1 neighbour has a different accession (asserted in code).
  - same_protein = 0 in all samples.
- **kNN exactness:** I ran a brute-force GPU search over all pocket rows for 20,000 seed-0 queries. The top-1
  cross-protein site agreed with the kNN-derived top-1 in 20,000 / 20,000 cases (class agreement 1.000).
- **fp16 vs fp32:** maximum |fp16 dot − fp32 normalised cosine| = 3.1e-4 over about 1.5 M unrelated pairs. This is
  negligible for τ.
- **Class precedence and labels:** I hand-coded the rule from the raw tables (ortholog_pairs, hog_table root family and
  species, homology_labels layers, site_domains CATH, UniProt-annotation and Pfam/CATH eligibility, Foldseek-DB
  membership). It agreed with the classifier on 49 / 49 stratified pairs, 7 per class (same_protein has none).
- **Denominators:**
  - Ordered same-family cross-protein site pairs / 2 = 1.3312e10. This equals A2's
    N_ortholog + N_para_same + N_para_between (1.326e8 + 9.496e8 + 1.223e10).
  - My N_c: ortholog 1.320e8, para_same 9.47e8, para_between 1.223e10, remote 3.68e10, same_fold 1.25e10,
    undetermined 3.05e11, unrelated 1.220e12. All match A2.
  - Σ N_c / N_total = 0.99997.

## Headline numbers (A2 claim → mine)
| quantity | A2 | verifier |
|---|---:|---:|
| τ primary (99.9 pct, seed-0 unrelated, fp32) | 0.7826 | 0.7833 |
| τ 99 / 99.99 | 0.6325 / 0.8610 | 0.6328 / 0.8611 |
| seed-0 class shares (unrelated / undetermined / remote) | 0.769 / 0.192 / 0.0232 | 0.769 / 0.192 / 0.0232 |
| p_unrelated(τ) (seed 1) | ≈ 0.001 | 9.72e-4 |
| p_ortholog(τ) | 0.021 [0.019, 0.024] | 0.0201 |
| RR_ortholog primary / 99 / 99.99 | 20.82 / 7.57 / 65.83 | 20.65 / 7.47 / 62.45 |
| RR_paralog (pooled) | 3.19 | 3.16 |
| RR_para_same / RR_para_between | 6.73 / 2.91 | 6.79 / 2.88 |
| RR_remote (A2 IPW-stratified; mine random-only) | 1.43 (random-only 1.56) | 1.49 |
| RR_same_fold / RR_undetermined | 0.94 / 1.41 | 0.77 / 1.48 |
| E2 A_desc / A_unclear / B (primary τ) | 0.027 / 0.071 / 0.902 | 0.028 / 0.080 / 0.893 |
| E2 at 99 pct (A_desc / A_unclear / B) | 0.019 / 0.050 / 0.931 | 0.019 / 0.054 / 0.927 |
| E2 at 99.99 pct (A_desc / A_unclear / B) | 0.046 / 0.093 / 0.861 | 0.043 / 0.057 / 0.900 |
| NN top-1: ortholog / para_same / para_betw | 0.156 / 0.071 / 0.077 | 0.1561 / 0.0707 / 0.0770 |
| NN top-1: remote / same_fold / unrelated / undet. | 0.041 / 0.008 / 0.507 / 0.141 | 0.0409 / 0.0077 / 0.5067 / 0.1408 |
| NN top-1 restricted to rep-cos ≥ τ: unrelated | 0.495 | 0.4947 |

Notes on the table:
- The NN view is deterministic, so it matches A2 exactly (unrelated share 0.506695 in both).
- All E1 and primary-τ E2 differences fall inside A2's bootstrap CIs.
- The largest gap is A_unclear at 99.99 pct (0.093 vs 0.057). It is driven by the undetermined and same-fold terms,
  which rest on few exceedances in my 2 × 10 M sample. It does not change the reading that ancestry accounts for a
  small share of high-cosine pairs (interval ≈ [0.02, 0.11]).

## Notes (not errors)
1. **Pocket rows vs representative rows.** The NN view ranks neighbours by the query's representative row against
   *all* pocket rows. In contrast, τ, E1 and E2 use rep-vs-rep cosines.
   - For 0.30 % of sites (5,421), the top-1 neighbour site is reached through a non-representative member row.
   - In those cases, knn_sim exceeds the rep-rep cosine by a median of 0.11 (p90 0.31). This explains a maximum
     |knn_sim − rep cos| of 1.03.
   - Effect on the composition: under 0.3 pp. The A2 summary §7 says only "neighbour pocket rows mapped to their
     sites"; it could state this explicitly.
2. **Top-1 neighbours below τ.** 5.5 % of top-1 neighbours have a rep-rep cosine below τ primary, so "top-1" is not
   the same as "similar". A2 already reports a τ-restricted row.
3. **Estimator difference.** My ortholog and paralog p_c is uniform over all same-family site pairs. A2 uses a
   per-family cap with IPW weights. The near-identical values indicate the IPW estimator is not distorting results.
4. **Not re-checked:** the bootstrap CIs, the size-only and size-adjusted variants, the family-weighted NN view, the
   hidden-homology h (Foldseek runs), and the A1 site-equivalence split.
