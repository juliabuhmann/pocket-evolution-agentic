# Pre-registration (frozen 2026-10-28 ~21:20, before any class-by-similarity table)

Any change after this commit goes to DEVIATIONS.md with reason and time; the original values stay reported.

## Seeds
`SEEDS = [0, 1, 2, 3, 4]` — seed 0 for every primary sample; 1–4 for replicate draws / bootstrap streams.

## Fixed parameters
| name | value | origin |
|---|---|---|
| SITE_MERGE_JACCARD | 0.5 | POCKETOME §6.6 (0.3–0.5 suggested; upper end = conservative merging) |
| SITE_EQUIV_JACCARD | 0.3 | lower end of POCKETOME range; chance level measured by shift-by-k control |
| POCKET_DOMAIN_MIN_FRAC | 0.5 | majority of lining residues |
| LIGAND_MIN_RESIDUES | 3 | site labelled with ligand L if ≥ 3 lining residues annotated for L |
| FOLDSEEK_EVALUE | 1e-3 | Foldseek default-range homology call |
| NEAR_IDENTICAL_ID | 0.95 | ceiling set for A1 |
| TAU_PRIMARY | 99.9th percentile of fp32 cosine over the seed-0 random sample of **unrelated** cross-protein site pairs | no validated cutoff exists (POCKETOME §5); percentile of the unrelated null |
| TAU_SENSITIVITY | 99th, 99.99th percentiles | |
| BOOTSTRAP | 1,000 cluster resamples (pocket-domain CATH superfamily, else Ancestra root family), seed 0 | |
| NULL_SAMPLE | ≥ 20 M random cross-protein site pairs, seed 0 | |

## Primary estimands / hypotheses
- **H1 (Q1)**: site-equivalence rate of sites in one-to-one orthologs > between-species paralogs of the same species pairs,
  in matched sequence-identity bins (10 % bins); Cochran–Mantel–Haenszel test across bins. Reported raw and
  ceiling-normalised, by taxonomic LCA level.
- **E1 (Q4)**: RR_c(TAU_PRIMARY) for c ∈ {ortholog, paralog, remote homolog, same-fold-unclear} vs unrelated, with
  bootstrap CIs. Expectation (not a test target): ortholog ≥ paralog ≥ remote ≥ same-fold ≥ 1.
- **E2 (Q4)**: ancestry-attributable fraction of pairs with cos ≥ TAU_PRIMARY (pair universe), and class composition of
  each site's top-1 cross-protein neighbour (NN view), unrelated share reported raw and hidden-homology-corrected.
- **E3 (Q2/Q3)**: Mantel–Haenszel OR (pooled over ligand classes) of "same ligand class" for cos ≥ TAU_PRIMARY vs below
  among unrelated site pairs with experimental labels on both sides; evidence of analogy if the 95 % CI excludes 1.
  Per-class ORs with BH-FDR 0.05.
- Catalogue unit: independent event = (pocket-domain CATH superfamily or Ancestra family of A, same for B, ligand class).

## AF3 success criteria (deep dives; ≤ 12 jobs)
Ligand counted as "placed in the predicted pocket" if ≥ 50 % of ligand-contacting residues (≤ 4.5 Å heavy-atom) are
BURROW site lining residues, and ligand-chain pair ipTM ≥ 0.5 or ligand mean pLDDT ≥ 70. Each run with the shared ligand
and one decoy ligand of similar size from a different class; result counts as supportive only if the shared ligand passes
and the decoy is worse on the contact criterion.

## Addendum A (2026-10-28 ~21:50, after review round 2; still before any class-by-similarity table)

1. **Primary "how common" answer = nearest-neighbour (NN) view** (R2 PI/stats): for every site, the relationship class
   of its top-1 cross-protein neighbour site (and top-10 as secondary). Pair-universe E2 is secondary: with τ at the
   99.9th percentile of the unrelated null, ~10⁹ unrelated pairs exceed τ, so its ancestry fraction is base-rate-driven.
2. **E2 formula (corrected)**: over pairs with cos ≥ τ, A_desc = Σ_{ortholog,paralog,remote} N_c (p_c − p_u) / N_high,
   A_unclear = Σ_{same-fold, undetermined} N_c (p_c − p_u) / N_high, B = N_total p_u / N_high; A_desc + A_unclear + B = 1.
   Ancestry reported as the interval [A_desc, A_desc + A_unclear]. Ligand-supported analogy is a part of B. p_u is
   estimated on the **seed-1** unrelated sample (seed 0 defines τ). Size-adjusted variant: p_u per site-volume-quintile
   pair cell, applied to each class's cell composition.
3. **E3 stratification**: strata = site-volume quintile pair × burrow_score tertile pair; "same ligand class" = the two
   sites share ≥ 1 non-generic class; MH OR across strata; p-value by permuting ligand-label sets among sites within
   strata (1,000 permutations, seed 0); CI by two-sided (both-ends) cluster bootstrap. **Size-only control**: same OR
   with cosine replaced by size similarity (|Δ log site_volume| ≤ its own 99.9th-percentile-equivalent); the cosine OR
   must exceed the size-only OR (non-overlapping CIs) to claim fingerprint-specific analogy.
4. **H1 unit**: sites of the query protein in one-to-one ortholog pairs; at most one protein pair per (HOG, species
   pair) — the pair with the highest Ancestra score, ties by accession order; primary metric = raw site-equivalence rate.
5. **Remote-homolog site equivalence**: same pocket-domain CATH superfamily, or Jaccard ≥ SITE_EQUIV_JACCARD after
   mapping through the Foldseek alignment of the two structures.
6. **"Unrelated" fallback** if the all-vs-all Foldseek does not finish: every unrelated pair used in E3 / the catalogue /
   the NN view sample gets an exhaustive pairwise Foldseek (E < 1e-3 ⇒ remote homolog) and TM-align (pocket-domain
   TM-score ≥ 0.5 ⇒ same-fold-unclear).
7. **Hidden-homology correction**: h = fraction of a seed-0 random sample of ≤ 20,000 "unrelated" NN pairs that get a
   Foldseek E < 1e-3 / TM ≥ 0.5 in an exhaustive pairwise check; corrected unrelated share = raw × (1 − h).
8. **Independent-origin depth rule**: each side's site is site-equivalent in ≥ 1 ortholog whose species LCA with the
   query is at rank ≥ phylum-level split (e.g. human–fly, yeast–Arabidopsis, E. coli–Mycobacterium).
9. **Per-family cap** in the class-stratified enumeration: ≤ 2,000 protein pairs per Ancestra root family per class,
   uniform seed-0 subsample, with inverse-probability weights.
10. **Ancestra–OMA gate**: if ortholog-pair precision vs OMA groups (shared species) < 0.80, the A1/E1 tables are
    repeated with OMA-group orthologs and both are reported.
11. **Ligand mapping**: data/ligand_classes.tsv as committed at its first commit (hash recorded in DATA.md); metals
    per element; generic ions/phosphate/sulfate/glycerol/crystallisation additives excluded from "same ligand".
12. **Cut now**: site-age analysis, CSLS sensitivity; family-weighted sensitivity for the NN view only; ECOD optional.
13. **Trap QC (R2 evolution)**: known-homolog trap pairs (protein kinase vs ATP-grasp; periplasmic binding protein
    type I vs II; plus any PANTHER-shared pairs when PANTHER is hidden) — the fraction classified "unrelated" is reported
    as a fixed QC number; the classifier rule is not tuned on it.
14. **Same-fold in main path**: pocket-domain TM-score ≥ 0.5 (all contributing domain pairs for multi-domain sites) ⇒
    same-fold-unclear, wherever a structural alignment of the pair is available (not only in the fallback).
15. **Primary positive control** for analogy: class I vs class II aminoacyl-tRNA synthetase active sites (aminoacyl-
    adenylate / ATP), with same-amino-acid vs different-amino-acid contrast; LysRS-I (M. jannaschii) vs LysRS-II as a
    deep-dive case. Panel membership from scripts/controls/check_panel.py (results/controls/panel_members.tsv).
16. Atlas accessions without a UniProt annotation row are "undetermined", never "unrelated".

## Addendum B (2026-10-29 ~08:30, after the v4 report; validation of the "crowded pocket space" claim)

The most novel claim (REPORT §3.2, C-claims on the NN view and A2Y) is that a pocket's top cross-protein match is
usually in an unrelated protein, even when a conserved site-equivalent ortholog exists. Two threats: (i) it is an
artefact of the learned fingerprint's resolution, not geometric degeneracy; (ii) it depends on universe size. Frozen
before any of the computations below.

**V1 – orthogonal pocket similarity (fingerprint-independent).** Seed 0. Sample query sites that have (a) a top-1 NN in
an unrelated protein and (b) a site-equivalent 1:1-ortholog site (A2Y) ranked below it. For each query compute a
non-learned, alignment-based pocket similarity S (sequence-order-independent superposition of typed lining-residue
pseudo-atoms; implementation in scripts/v1_orthogonal/, tested on toy data first) against: the unrelated top-1 NN,
the outranked ortholog site, and a size-matched (same site-volume quintile pair) random unrelated site.
- V1a: P(S_unrelatedNN > S_random) > 0.5 (sign test, 95 % CI excludes 0.5) ⇒ unrelated NN pairs are geometrically
  similar beyond chance by an independent measure ("crowding is real geometry").
- V1b: fraction of queries with S_ortholog > S_unrelatedNN. If ≥ 0.8, the "ortholog outranked" result is attributed
  mainly to fingerprint resolution; if ≤ 0.5, to genuine geometric degeneracy; in between, mixed. Reported as is.
- Same analysis for queries whose top-1 NN is a homolog (positive reference).

**V2 – universe-size dependence (rarefaction).** Seed 0, 10 random proteome subsets per size k ∈ {5, 10, 20, 30, 46}
(subsets must contain ≥ 2 proteomes of the query's domain where possible; reported with and without this rule). For
each subset, top-1 cross-protein NN within the subset from the existing top-200 kNN lists (queries whose top-200
contains no in-subset neighbour reported as missing), classified with the frozen classifier. Prediction: the
homologous NN share decreases with k. Reported: share vs k with across-subset spread, and a log-linear fit
(exploratory extrapolation only).

Both are post hoc relative to the original pre-registration; they test, and can only weaken or support, an existing
claim. Thresholds above are not to be changed after results.

## Addendum C (2026-10-29 ~08:45, after V1/V2 results; exploratory)

V1 found that an independent superposition score S_sup prefers the conserved ortholog site over the fingerprint's
unrelated top-1 in 86 % of eligible queries (geometry-only 67 %); V2 found the homologous NN share rises with proteome
count. **V3 (exploratory, labelled as such):** for a seed-0 random sample of ≤ 1,000 query sites (all sites, not
conditioned on A2Y eligibility), re-rank the fingerprint top-200 cross-protein candidates (site level) by S_sup
(frozen implementation from V1, plus the untyped geometry-only variant) and report the relationship-class composition
of the S-ranked top-1 vs the fingerprint top-1 on the same queries. Re-ranking within the fingerprint top-200 is a
lower bound on any change (true S-nearest neighbours outside the top-200 are not seen). No threshold; reported as is.

## Addendum D (2026-10-29 ~09:25, after V3 verification; exploratory)

The V3 verifier's independent geometry scorers (all-heavy-atom; backbone + Cβ, no residue identity) shifted the top-1
composition toward homologs on 120 queries (+0.11, +0.15), unlike V3's S_geo (+0.03). **V3b:** run both verifier scorers
(scripts/verification_independent/v3_check.py, unchanged scoring functions) on all 999 V3 queries; report top-1 class
composition with cluster-bootstrap CIs and the homologous-share change vs fingerprint. Interpretation fixed now: if the
backbone + Cβ change has a 95 % CI excluding 0, "residue-type circularity" cannot explain the shift, and the unrelated-
majority NN share is attributed in part to descriptor resolution; if the CI includes 0, V3's S_geo reading stands.
