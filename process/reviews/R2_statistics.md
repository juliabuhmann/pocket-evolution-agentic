# R2 — Statistics review of DESIGN v2 + PREREG.md (2026-10-28)
Verdict: E1 well defined. E2 has an accounting error. E3/H1 leave forking paths. Changes ranked; all cheap.

## 1. E2 formula does not add up (fix before freezing)
With N_high = Σ_c N_c p_c over all classes, the draft gives:
  ancestry = Σ_hom N_c(p_c − p_u)/N_high and background = N_total·p_u/N_high.
These sum to 1 only if p_samefold = p_undet = p_u. The missing term is R = Σ_{c∈{same-fold, undetermined}} N_c(p_c − p_u)/N_high.
Freeze an explicit **three-part identity** (plus same-protein, if included in N_total, or exclude it from N_total):
  1 = A_desc + A_unclear + B, where A_desc = Σ_{orth,para,remote} N_c(p_c−p_u)/N_high,
  A_unclear = Σ_{same-fold,undet} N_c(p_c−p_u)/N_high, and B = N_total·p_u/N_high.
- Report A_desc with bounds [A_desc, A_desc + A_unclear]. E3's ligand-supported analogy is a **subset of B**, not an additive term.
- p_u must be estimated on a sample independent of the one that defines τ (seed 1). Otherwise p_u(TAU_PRIMARY) is exactly
  0.001 with zero variance by construction.
- Size confound: homologs have similar pocket volumes, so N_c(p_c − p_u) partly counts size. Freeze a **size-standardised
  p_u,c** = Σ_s w_c(s)·p_u(s), where s = unordered pair of site_volume deciles and w_c(s) = class c's distribution over s.
  Use it in A_desc (primary or co-primary). The unadjusted version becomes sensitivity.
- "Unrelated" is an annotated, well-studied subset: report p_u for annotated vs unannotated random pairs as a check.

## 2. E3: freeze the stratification, the outcome and the uncertainty method
- Outcome = "share ≥ 1 ligand class". Ligand-class MH strata fail: a pair with two classes falls in two strata. Freeze
  **strata = site_volume-decile pair × burrow-score tercile pair**, with a null from **within-stratum permutation of site labels**
  (seed 0, 1,000 perms). Per-class ORs (≥ 1 site has L) are exploratory, with BH.
- **Size is the obvious confound:** big ligands (heme, FAD, NAD) need big pockets, and high cosine correlates with size. The size
  strata above handle it. Also report the same OR with the size-only similarity. The decision rule is OR_cos CI excludes 1 **and** OR_cos > OR_size (the CI of the ratio from the bootstrap excludes 1).
- MH Wald CIs assume independent pairs, which is false (dyadic and clustered labels). Freeze the 95 % CI as the **multiway (pigeonhole)
  cluster bootstrap**: Poisson(1) weight per cluster, pair weight = w_a·w_b. Apply the same to E1/E2. Say "dyadic" in PREREG,
  since "two-sided cluster bootstrap" is ambiguous.
- Freeze the ligand-class mapping as a committed script/table (ChEBI → class) before E3. Freeze the crystallisation-additive
  exclusion (BioLiP artefact list) and the metal-ion handling (separate class, excluded from the primary OR).
- A3 "expected vs observed" lacks size matching: use the same strata as the OR.

## 3. H1: unit and dependence
- Freeze the unit: per site of A (both directions pooled, each unordered protein pair counted once), at most 1 protein pair per
  (HOG, species pair). Otherwise sample uniformly with a seed. CMH over identity bins, stratified also by LCA level (bins × levels),
  with p from a cluster bootstrap over HOGs. The pooled CMH is the one test. Per-level results are descriptive.
- Primary metric: raw (suggested); ceiling-normalised is descriptive, since the ceiling has its own error.

## 4. Remaining forking paths to freeze in PREREG (values, not just names)
- Per-family enumeration cap (number of pairs) and the strata of the unrelated/same-fold sample.
- Primary NN view: top-1 (suggested); top-10 is sensitivity.
- Hidden-homology correction: the exact formula (suggested: reassign fraction h of unrelated high pairs to remote, h from
  the 20k Foldseek/HMM audit with a binomial CI, and propagate h to p_u as well as N_high,u). Do not apply h only to the numerator.
- Pair-weighted primary is fine; family-weighted is sensitivity; a disagreement is reported, not resolved post hoc.
- Site representative = max burrow_score pocket (primary); max-over-members sensitivity uses the same max in the null.

## 5. Toy test additions
- E2 toy with known p_c incl. a non-null same-fold class: A_desc + A_unclear + B = 1, planted values recovered.
- E3 toy with a size-only confound (no real signal): the size-stratified OR_MH must be ≈ 1 and the naive OR > 1.

Changes needed: items 1 (E2 identity + size standardisation + independent p_u), 2 (E3 strata/bootstrap), 4 (freeze values).
