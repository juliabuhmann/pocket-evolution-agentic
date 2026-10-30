# R1 — Statistics review of DESIGN.md draft v1 (A2 decomposition, A1, A3 calibration)

Reviewer: statistician (comparative genomics, non-independent data), 2026-10-28. Inputs: PROMPT, DESIGN v1, knn mix, TOOLS/POCKETOME caveats.
Verdict: the design is sound in spirit (relationship tiers, ligand evidence, undetermined class, cluster CIs), but
**A2 as written is not identified**: its "convergence fraction" is mostly null-expected false-positive mass, fixed by
the choice of pair universe and threshold. Changes are ranked; all fit 16 h (1.8 M × 10^4 dot products ≈ 1 min on a 4090).
## 1. Core problem: the A2 estimand as drafted
- Base rate. ~1.6×10^12 cross-protein pocket pairs, of which homologous pairs are a tiny fraction (roughly Σ_f n_f²,
  ≲10^9–10^10). Any per-pair threshold on a 0.70-AUC score therefore admits ~α·1.6×10^12 unrelated pairs. The share of
  "unrelated" among high-similarity pairs is driven by N_unrelated·FPR. It says nothing about convergence. The explore file already shows
  this: even at rank 1, 47.5 % of neighbours are `no_shared_pfam` (median cos 0.86), 24 % unannotated.
- Circular null. The random-pair background *is* the unrelated distribution (and it contains any true convergent pairs).
  So "unrelated pairs above the p99.99 of random pairs" contains ≈ 0.01 % of unrelated pairs by construction, and excess ≈ 0.
  Similarity alone cannot separate convergence from coincidence. Only an independent label (ligand) can.
- The DESIGN formula "ligand-supported fraction = unrelated∧shared-ligand / all labelled high pairs" has no base-rate
  subtraction. Common classes (adenine nucleotides, metals, heme) share by chance at high rates.
- kNN top-200 truncation: the pair universe is defined by the outcome (similarity), so P(class | high) depends on k,
  on family size (big families saturate their own top-200), and on proteome composition. P(S>t | class) cannot be
  estimated from kNN lists, because the lower tail of each class is missing.
## 2. Proposed estimands (replace A2's "fractions" with these; report each as a curve over threshold t)
Notation: s_ij = cosine of the representative pockets of sites i,j (different proteins). The primary score is the
**per-query empirical percentile** q_ij = P(s_i· ≥ s_ij) against M = 10^4 random *unrelated*, size-matched partners
(site_volume decile × burrow_score tercile × mean-pLDDT tercile; partners exclude any same-family/superfamily site).
Classes c ∈ {ortholog, paralog, remote homolog, unrelated, undetermined} as in DESIGN §3.
- **E1 per-pair rate (ancestry effect):** ρ_c(t) = P(q > t | c), estimated by **class-stratified sampling**: all ortholog
  matched-site pairs (from A1), and uniform samples of paralog, remote-homolog and unrelated site pairs drawn from exact class
  enumerations. Exact class sizes N_c come combinatorially from HOG/CATH tables, so no sampling is needed for denominators.
  Report the rate ratio RR_c = ρ_c/ρ_unrel, with t over a grid (q ≥ 0.99, 0.999, 0.9999).
- **E2 ancestry-attributable share of excess similarity (answers Q4, ligand-free):**
  X_c(t) = N_c·(ρ_c(t) − ρ_0(t)), where ρ_0(t) = 1 − t is the null rate (by construction of q).
  π_anc(t) = Σ_{c∈hom} X_c / Σ_{c≠undet} X_c. The unrelated term X_unrel is "similarity in excess of a size-matched unrelated
  null among unrelated pairs". It is ≈ 0 by construction, and that is the honest statement: **without ligand labels, the
  convergent fraction is not identifiable from pocket similarity alone.** Also report the query-centred version, which
  is less sensitive to N_c: for query i, the top-k (k = 10) cross-protein neighbours give f_hom,i minus the expected value under
  independence (n_hom,i/N_i). Average this with family-equalised weights (see §4).
- **E3 convergence (ligand-supported) excess — primary for Q2/Q3:** restricted to pairs where both sites carry an
  *experimental* ligand-class label (ECO:0000269 / BioLiP). Within ligand class L and stratum c:
  C_c,L(t) = #{pairs in c, both bind L, q>t} − #{pairs in c, both bind L}·P(q>t | c, ligand-discordant, same size stratum).
  Convergence fraction among ligand-explained similarity: π_conv(t) = Σ_L C_unrel,L / Σ_L Σ_{c≠undet} C_c,L.
  Also report, per L, the odds ratio OR_L = odds(shared L | q>t, unrel) / odds(shared L | q≤t, unrel). Pool with
  Mantel–Haenszel across L and size strata. This is the calibration curve of A3 turned into a number.
- State explicitly that E2/E3 are **conditional on the 46-proteome sample, BURROW detection and AF apo models**. They are not
  universal constants. The more interpretable deliverable is π_anc and RR_c **per species pair vs divergence time** (e.g.
  human vs mouse/zebrafish/fly/yeast/Arabidopsis/E. coli/archaeon), which also sidesteps the uneven-sampling problem.
## 3. Null models, hubness, thresholds
- Use per-query percentile q, not a z-score. Tails are non-normal, and z ≥ 4 has no defined error rate. With M = 10^4 the minimum q
  is 10^-4. Above q = 0.9999, treat pairs as ranked candidates, not tests.
- The size-matched null must exclude homologs. Otherwise queries from large families get inflated null distributions.
- **CSLS is biased against homologs here:** r_a is the mean of the top-10, which is homolog-dominated for large families. That
  subtracts more from exactly the pairs whose similarity we attribute to ancestry. If CSLS is used (sensitivity only),
  compute r from the top-10 *unrelated* neighbours. Report hubness: in-degree skew before/after, and the share of the unrelated
  high-q catalogue contributed by the top 1 % in-degree sites (cap each site at ≤ 5 catalogue pairs).
- Thresholds: no validated cutoff exists (POCKETOME §5). Pre-register one primary operating point (q ≥ 0.999, k = 10) and
  show all estimands as curves over t. The 3 definitions × 3 weightings × several k in DESIGN A2 are sensitivity analyses only.
- Size-only baseline through the same E1–E3 pipeline; **pLDDT/taxon-matched null** as sensitivity (same_taxon = 5–11 % of kNN hits).
- "Site = max over member pockets" (sensitivity) inflates the similarity of multi-pocket sites. Apply the same max operation in the null.
## 4. Weighting, dependence, uncertainty
- Pair counts scale with n_f² (plant paralog blow-ups). Primary weighting: **each query site weighted 1/(number of sites
  in its root family × species)**, then equal weight per root family. The species-pair stratification (§2) is the second primary view.
- **Dyadic dependence:** a pair belongs to two clusters. The bootstrap over root families must resample both endpoints.
  Use a pigeonhole/multiway bootstrap: draw Poisson(1) weights per cluster and weight each pair by w_a·w_b. Precompute counts per
  cluster pair, so that each resample is a sparse matrix product and 1,000 resamples take minutes.
- Cluster definition: Ancestra root families miss remote homology (TreeFam TPR 0.58). Use the **CATH superfamily /
  Foldseek cluster of the pocket domain** as the bootstrap cluster (fallback: Ancestra family; singletons are their own cluster).
  Otherwise one Rossmann superfamily counts as hundreds of independent units.
- Ligand labels are clustered: one PDB structure plus homology transfer labels a whole family. Effective n for E3 is the number of
  independently labelled families, not the number of pairs. Report it.
## 5. Multiple comparisons and selection
- One primary hypothesis per question: (Q1) RR_ortholog > RR_paralog at matched identity; (Q2) MH-pooled OR > 1
  among unrelated experimentally labelled pairs; (Q4) π_anc(primary t). Everything else is exploratory, labelled as such.
- Per-ligand-class ORs: Benjamini–Hochberg across classes (q = 0.05).
- Catalogue pairs: report an **empirical FDR** per bin. Expected nulls = n_tested·P(q>t, shared L | label-shuffled within
  class × size stratum). Report it as "N observed vs N expected". Never as a count of convergent pairs without that subtraction.
- A4 deep dives are selected on extreme scores (winner's curse): illustrative, not evidence for rates. Fix all seeds in a committed list.
## 6. A1 ortholog-vs-paralog comparison
- Matching on identity alone is insufficient (cf. the ortholog-conjecture artefacts: Nehrt 2011 vs Altenhoff 2012, Stamboulian 2020). Also match:
  **species pair** (compare orthologs with *between-species* out-paralogs of the same species pair, which removes taxon/model
  effects; exclude same-species paralogs from the primary contrast), alignment coverage (≥ 80 % of the site region aligned),
  identical pocket-domain architecture (TED/CATH string), and pLDDT tercile. Use CMH across identity bins (5 % wide), or a
  logistic GLMM (random effect = HOG). Sample ≤ 1 pair per HOG per species pair, or weight 1/n.
- Chance-corrected positional conservation: proteins with many pockets match "by chance". Null = the same mapping after a
  circular shift of A's site along the alignment (≥ 30 residues), or a random site of B in the same size bin. Report
  conservation − chance. The Jaccard 0.3 cutoff gets a sensitivity sweep (0.2/0.3/0.5).
- Normalise by the empirical ceiling (≥ 95 % identity pairs; recall ~0.7 per side attenuates everything): report conservation/ceiling.
- Divergence time: species pairs share branches; fit trends on per-species-pair summaries (≈45 vs human), not all 1,035 pairs.
## 7. Ligand labels: calibration and circularity
- Primary E3 uses experimental evidence only (ECO:0000269, BioLiP/PDB). "By similarity" (ECO:0000250) and rule-based
  (ECO:0000255/0000256, UniRule/ARBA) labels are themselves *homology-inferred*. They inflate shared-ligand rates among homologs
  and propagate clustered labels. Use them in sensitivity only.
- BioLiP: drop crystallisation additives (GOL, SO4, PEG, EDO, ACT, CL, …), using BioLiP's own artefact list via a script
  (not a hand list). Treat generic metal ions as a separate class, or exclude them (cofactors are stripped from
  fingerprints; "metal" spans many site types).
- **Training leakage:** pocketcompare was trained/selected on PDB ligand sites. Flag proteins (UniProt) that appear in its
  training/validation sets and report E3/OR_L with and without them. Calibration on training proteins is optimistic.
- Labels are missing not at random (well-studied, model organisms): report E3 as conditional; compare labelled vs unlabelled sites.
- Classifier error moves homologs into "unrelated", which inflates convergence. For every unrelated pair in the E3 numerator,
  run Foldseek (pocket domain, plus full chain as fallback) and MMseqs2 profile search. Report how many are reclassified.
  Estimate the residual miss rate from the pairs that share a CATH superfamily but sit in different HOGs.
## 8. Toy / planted tests (must pass before real numbers are trusted)
1. **Planted universe** (`tests/toy_decomposition.py`, seeds fixed): Zipf family sizes, 384-d vectors = family centroid +
   noise, a size covariate correlated with norm/similarity, 1 % hub vectors, a known planted fraction of convergent pairs
   (unrelated families, shared ligand, raised similarity). Check that the E1–E3 estimators recover the planted RR_c, π_anc and
   C_unrel within their CIs. Check that **planted convergence = 0 gives E3 ≈ 0** (negative control). Check that hubs do not
   create spurious convergence.
2. **Bootstrap coverage:** 100 toy replicates, so that the 95 % multiway-bootstrap CI covers the truth in ~95 % (accept 90–98 %).
3. **Label shuffle on real data:** permute ligand labels within (class frequency × size stratum). E3 excess → 0 and OR → 1.
4. **Real positive controls:** E2 within a known family (e.g. kinases, Rossmann) should give π_anc ≈ 1. Pairs that share a CATH
   superfamily but sit in different HOGs must not appear as convergent after the homology screen. M-CSA / Omelchenko
   analog recall, reported as q-percentiles (as planned).
5. **A1 toy:** synthetic alignments with known site maps; the circular-shift null gives ≈ 0 conservation on unrelated pairs.
## 9. Ranked changes
1. Replace A2's "fraction" definitions with E1–E3 (§2). Compute class rates from class-stratified samples with exact N_c,
   not from kNN lists. State in the report that the ligand-free convergent fraction is not identifiable.
2. Make E3 (experimental labels only, base-rate subtracted, MH-pooled OR) the primary convergence evidence.
3. Per-query percentile vs a homolog-free, size/pLDDT-matched null; CSLS only with an unrelated-neighbour r, as sensitivity.
4. Multiway (dyadic) bootstrap clustered on pocket-domain superfamily; family-equalised weights; species-pair curves.
5. A1: match species pair + architecture + coverage, chance-corrected conservation, ceiling normalisation, CMH/GLMM.
6. Pre-register primary operating point and hypotheses; BH across ligand classes; empirical FDR for the catalogue.
7. Ligand hygiene: additive/metal handling, pocketcompare-training-set flag, Foldseek/MMseqs2 rescreen of E3 numerator.
8. Toy planted-universe and bootstrap-coverage tests (§8) before any real A2/A3 numbers are reported.
