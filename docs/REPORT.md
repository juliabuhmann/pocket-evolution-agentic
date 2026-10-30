# Pockets descend by orthology; a pocket's closest fingerprint match is often in an unrelated protein, in part because of descriptor resolution and sparse sampling; ligand-supported analogy outside the ribosome is small

Status: version 5 (2026-10-29; v5 adds the §3.6 stress test of the crowding result and revises the title, abstract and discussion accordingly), written by an AI agent from the project's result summaries, verification reports, three round-3 reviews (reviews/R3_*.txt; responses in Appendix B) and a release audit (reviews/RELEASE_AUDIT.txt). Every number comes from a results file named in the text or in CLAIMS.md (C1–C22), or is marked as derived. Independent re-implementation by a second agent covers the A1 and A2 point estimates, the A3 headline counts and ORs, the A3 catalogue counts (including lineage-merged events), A2X (cosine and taxonomy tables), A3Y, A2Y, the catalytic-triad control, the Foldseek NN check, V2, V3b, and V1 and V3 (partly: V1 direction confirmed with method-dependent magnitude; V3 numbers reproduced, geometry-only reading not). Not independently verified: the A3X moiety check, AF3 co-folding, the per-class E3 ORs, the calibration split and the named control panels; this is noted where they appear. No human has checked the analyses or this text. Each number's status is marked: **pre-registered** (PREREG.md), **post hoc** (added after seeing results) or **exploratory** (not pre-registered).

> **File locations in this repository:** the process documents named in this report (PREREG.md, DEVIATIONS.md, CLAIMS.md, DESIGN.md, RESEARCH_TREE.md, LESSONS.md, LITERATURE.md, reviews/) are in `process/`; DATA.md is in `docs/`. REPRODUCE.md at the repository root supersedes the rerun order in §5. Run logs are not included.

## Abstract

We studied how ligand-binding pockets evolve across 1,781,400 pocket sites on 453,269 AlphaFold DB proteins from 46 reference proteomes. Sites come from BURROW pocket calls and are compared with learned pocketcompare fingerprints. Each pair is classed with Ancestra orthology, OMA and annotation-based homology layers, and ligands come from experimental labels.

**Pockets clearly descend by orthology.** In 1:1 orthologs, 37.5 % of sites are found at the aligned position, against < 1 % for controls. Even ≥ 95 %-identical orthologs reach only 64 %, because pocket detection itself is noisy. Matched sites keep their shape (median cosine 0.70 vs 0.12 null). Ortholog site pairs are 21× more likely than unrelated pairs to be highly similar. When a pocket's nearest neighbour is homologous, it is the same aligned site 75–95 % of the time (exploratory) (pre-registered unless marked).

**Is pocket space crowded? Less than the fingerprint suggests (exploratory).** For a typical pocket, the single most similar pocket in another protein by fingerprint lies more often in an unrelated protein (51 %) than in a homolog (35 %). A conserved, site-equivalent ortholog site is the top match only 9 % of the time (exploratory). Four stress tests added on 29 Oct qualify this; they are post hoc relative to the original pre-registration, and the last two are exploratory.
- *Independent superposition score.* The fingerprint's unrelated top matches are only marginally closer than random. The conserved ortholog site scores higher than the unrelated top match in 86 % of comparisons with the primary score (frozen ≥ 0.8 rule met) and 67–79 % with untyped or independent scores (frozen "mixed" band).
- *More proteomes.* Contrary to our prediction of a fall, the homologous share rises as proteomes are added (26 % with 5, 35 % with 46), mainly because orthologs become available.
- *Re-ranking the fingerprint's top 200 by pocket superposition.* Three of four fingerprint-independent scores raise the homologous top-1 share from 36 % to 46–51 % (exploratory). This includes a backbone + Cβ score that uses no residue identity (+14 points [11, 16]). Only the coarsest score leaves the share unchanged.

The 51 % unrelated share therefore reflects, in part, the descriptor and taxon sampling, and descent organises pocket similarity somewhat more strongly than the learned fingerprint shows. Re-ranked top matches remain 37–42 % unrelated, and the re-ranking only searches within the fingerprint top-200.

**Analogy is real but small.** Among small-molecule-labelled pocket pairs in unrelated proteins, high similarity raises the odds of sharing a ligand class 6.8-fold [3.6, 13.1] (post hoc); size-only similarity and shuffled labels show no effect. The pre-registered all-ligand odds ratio (15.5) comes 84 % from ribosomal-protein rRNA-contact surfaces, which reflect one shared RNA partner rather than independent pocket origins. Ligand-supported analogy explains about 5 % of labelled sites' nearest similarity outside the ribosome (exploratory). Five deep dives found no evidence of homology, but each case is a known type of cofactor-binding analogy. The fingerprint does not capture textbook functional convergence (aminoacyl-tRNA synthetase classes, Ser-His-Asp triads): the active sites converge in reaction or catalytic residues, not in pocket geometry.

## 1 Introduction

The project brief (PROMPT.md) poses four questions:
- **Q1.** Do pockets descend by orthology?
- **Q2.** Is there convergence?
- **Q3.** To what extent do pockets from different families converge on similar pockets?
- **Q4.** Across the dataset, what fraction of pocket similarity is explained by shared ancestry, and what fraction points to convergence?

**Descent within families.** Binding and catalytic residues are among the most conserved positions in a family (Panchenko et al. 2004; Capra & Singh 2007; Ribeiro et al. 2020). Structure diverges more slowly than sequence (Chothia & Lesk 1986; Illergård et al. 2009). Function transfer becomes unreliable below family-specific identity thresholds (Todd et al. 2001; Rost 2002; Tian & Skolnick 2003). Paralogs often keep a binding site while changing its specificity (Khersonsky & Tawfik 2010; Medvedev et al. 2019). The ortholog conjecture holds that orthologs are more functionally similar than paralogs. It has been contested; after annotation biases are corrected, orthologs appear weakly but significantly more similar (Nehrt et al. 2011; Altenhoff et al. 2012; Chen & Zhang 2012; Stamboulian et al. 2020). To our knowledge, no study measures pocket retention along orthology across many families, or tests the ortholog conjecture at the pocket level (LITERATURE.md, "Gaps").

**Convergence and analogy.** Doolittle (1994) asked that analogy and convergence be named explicitly. Convergent enzyme active sites are well documented:
- Gherardini et al. (2007) found mechanistic analogues in 26 of 169 three-digit EC groups.
- Omelchenko et al. (2010) list 185 EC nodes with ≥ 2 structurally unrelated enzyme forms.
- Riziotis et al. (2024) curate 34 convergent pairs or triplets over 23 EC numbers.
- The Ser-His-Asp triad recurs on unrelated protease folds (Buller & Townsend 2013).

The same ligand does not imply a similar pocket. Kahraman et al. (2007) found pocket shape more variable than ligand shape, and Barelier et al. (2015) found similar binding environments in only 19 of 62 fold-unrelated pairs that share a ligand. Benchmarks such as TOUGH-M1 (Govindaraj & Brylinski 2018) and ProSPECCTs (Ehrt et al. 2018) nevertheless contain many fold-unrelated pocket pairs with similar ligands, which is prior evidence for the kind of analogy we test.

Pocket space is small: about 400–1,300 representative shapes cover native pockets, and artificial compact structures already match most of them (Skolnick & Gao 2013; Gao & Skolnick 2013). Similarity between unrelated pockets is therefore expected from geometry alone, and analogy claims need a null model and ligand evidence. Remote homology can also mimic convergence; Rossmann and P-loop nucleotide sites share an ancient βαβ ancestor (Lupas et al. 2001; Alva et al. 2015; Laurino et al. 2016; Longo et al. 2020; Cheng et al. 2008).

**Pocket atlases.** Zillmer & Walther (2025) compared about 100k pockets from 223,091 AFDB structures in 11 species and found that unique pockets grow sub-linearly with unique folds. This predicts many generic cross-fold matches. Comajuncosa-Creus et al. (2024) compared more than 32,000 human pockets. Neither study uses orthology or separates ancestry from analogy. Here we combine a proteome-scale pocket atlas with explicit orthology, graded homology evidence, base-rate-aware estimands and ligand labels.

## 2 Data and methods

Agent reviewers reviewed the design (DESIGN.md v2) in two rounds. Thresholds and estimands were frozen in PREREG.md before any class-by-similarity table was computed, and DEVIATIONS.md lists every later change.

**Pocket atlas and sites.**
- **Atlas.** Tier 1 of the AFDB pocket atlas: 46 AFDB v6 reference proteomes (bacteria, one archaeon, fungi, protists, plants, animals). It holds 1,788,750 BURROW pockets (AF mode; score ≥ 0.03; mean lining pLDDT ≥ 70) on 453,269 proteins, each with a 384-d pocketcompare fingerprint; similarity is the cosine.
- **Sites.** Pockets of one protein with lining-residue Jaccard ≥ 0.5 were merged into 1,781,400 sites (scripts/sites/; results/sites/summary.md).
- **Audits.** 0 of 43,263 residue letters mismatched the v6 models.
- **Domains.** 72.7 % of sites have a pocket-bearing TED domain; 54.3 % have a CATH label.
- **kNN.** An exact top-200 cosine kNN of all pockets (scripts/build_knn.py) was checked against brute force: 0 of 200 failures.

**Ligand labels.**
- A site carries ligand class L if ≥ 3 lining residues are annotated for L.
- **Experimental tier (primary):** BioLiP2 via SIFTS, and UniProt binding features with ECO:0000269/0007744.
- **Inferred tier:** by-similarity and rule-based labels, used only in sensitivity analyses because they are circular for ancestry questions.
- Classes come from a scripted ChEBI/CCD mapping (data/ligand_classes.tsv). Generic ions, phosphate, sulfate, glycerol and additives are excluded.
- 8,743 sites (0.49 %) carry an experimental non-generic label.

**Orthology.**
- Ancestra (`accurate` mode) on 552,810 proteins gave 6,546,851 ortholog pairs (scripts/build_ancestra_inputs.py, scripts/orthology/; counts from logs/orthology_tables.log and RESEARCH_TREE.md item 6b). It is high-precision but has lower recall than OrthoFinder (docs/TOOLS.md).
- The pre-registered OMA gate failed: precision 0.129 against OMA groups (1:1 pairs 0.51; human–mouse 1:1 0.93); results/orthology/oma_gate.md. The reference is pessimistic: OMA groups hold ≤ 1 protein per species, and 98.5 % of OMA pairs fall in one Ancestra root family.
- As pre-registered, A1 and E1 are reported with both Ancestra and OMA-group orthologs.

**Relationship classes** (scripts/orthology/classify.py; first match wins):
- **ortholog:** same Ancestra HOG at the species' LCA.
- **paralog:** same Ancestra root family but not ortholog; split into same-species and between-species.
- **remote homolog:** sharing any of PANTHER family, eggNOG COG/KOG, Pfam clan, SUPFAM, Gene3D, ECOD H-group, pocket-domain CATH superfamily or AFDB cluster, or having a Foldseek hit.
- **same fold, unclear:** shared CATH topology or ECOD X-group, or TM ≥ 0.5.
- **unrelated:** none of the above, with both proteins annotated.
- **undetermined:** annotation missing.

The Foldseek all-vs-all was abandoned (about 19 h estimated; DEVIATIONS 23:37), so "unrelated" uses the pre-registered annotation-based fallback (A.6). Unrelated pairs used in E3, the catalogue and hidden-homology checks were rechecked with pairwise Foldseek: E < 1e-3 makes a pair a remote homolog, and whole-chain TM ≥ 0.5 makes it same fold.

**A1: descent (pre-registered H1; scripts/a1/).**
- Pairs were aligned with parasail NW (BLOSUM62) and lining residues mapped through the alignment. A site is site-equivalent if its best Jaccard with a partner site is ≥ 0.3.
- Pair sets: Ancestra 1:1 orthologs (≤ 1 pair per HOG and species pair; a compute-capped uniform sample of 250,000 of 830,556 units), OMA-group orthologs, and between-species paralogs (≤ 1 per root family and species pair).
- Controls: alignment shifted ±20 residues; length-matched unrelated proteins. Ceiling: 1:1 orthologs with ≥ 95 % identity.
- H1 is the MH OR across 10 % identity bins. CIs come from a 1,000-resample bootstrap over Ancestra root families. PREREG named pocket-domain CATH superfamily as the first-choice cluster; this change and the compute caps on pair sets are documented in results/a1/A1_summary.md but are not logged in DEVIATIONS.md.

**A2: how common (E1, E2, NN view; scripts/a2/).**
- **τ:** the 99.9th percentile of cosine among 15.4 M random unrelated site pairs, 0.7826 (sensitivity: 99th 0.6325, 99.99th 0.8610). It was chosen to control false analogy calls, so it is strict for descent (§3.2).
- **E1:** RR_c = P(cos ≥ τ | class c) / P(cos ≥ τ | unrelated), from family-capped, inverse-probability-weighted class samples. CIs: two-way cluster bootstrap over pocket-domain CATH superfamily, else root family.
- **E2 (secondary):** the share of all 1.59 × 10¹² cross-protein site pairs above τ attributable to ancestry (formula in Appendix A).
- **NN view (primary for Q4, PREREG A.1):** the class of each site's top-1 (and top-10) neighbour in another protein. CIs cluster on the query site only and ignore dependence between neighbours, so they are likely too narrow.
- **Baselines:** size-only similarity and random partners.

**A3: analogy (E3; scripts/a3/).**
- **E3:** among unrelated pairs of experimentally labelled sites (34.7 M pairs), the MH OR of sharing ≥ 1 ligand class for cos ≥ τ vs < τ. Strata are site-volume quintile × burrow-score tertile.
- **Inference:** 1,000-resample cluster bootstrap. Permutation p values permute labels within strata, ignore family clustering and are anti-conservative; they are reported only as p ≤ 1/1001.
- **Controls:** size-only similarity, shuffled labels, and a named panel of convergent (positive), same-cofactor-different-mechanism (negative) and known-homolog (trap) pairs.
- **Calibration** (specified in DESIGN.md, not in PREREG.md): precision is fitted on half of the root families and evaluated on the other half.
- **Catalogue:** unrelated ∧ cos ≥ τ ∧ shared specific ligand class. Each side is labelled by its pocket-domain CATH superfamily (else its Ancestra root family), and an event is (side A, side B, ligand class) — the pre-registered unit. **Lineage-merged events** (conservative): a union-find links each experimental-catalogue site's CATH superfamily with its Ancestra root family over all experimental catalogue sites (small-molecule and macromolecular), and events are counted over the merged lineages.
- **Deep-conservation tier:** each side's site is also site-equivalent in an ortholog that split at phylum level or deeper. This shows both sites are old in their own lineages. It is consistent with, but does not prove, independent origin.

**Exploratory and post-hoc analyses** (not pre-registered):
- **A2X:** NN composition by cosine, taxon and site property.
- **A2Y:** whether homologous NNs are the same aligned site, and the rank of a site-equivalent ortholog site among a site's neighbours.
- **A3Y:** NN split of labelled sites into descent, ligand-supported analogy and unexplained.
- **A3X:** ligand-moiety concordance of the catalogue.
- **Triad control:** Ser-His-Asp/Glu protease folds.
- **Foldseek NN check:** all unrelated NN pairs.
- **Deep dives (A4) and AF3 co-folding.**

**Verification.**
- Toy tests with known answers (scripts/*/tests).
- Independent re-implementation of A1, A2 (point estimates), the A3 headline, A2X, A3Y and A2Y (results/*/VERIFICATION*); the catalogue counts (results/a3/VERIFICATION_catalogue.txt); the triad control (results/controls/VERIFICATION_triad.txt); and the Foldseek NN check (results/a2/nn_foldseek_check/VERIFICATION.txt).
- Independent structural review of A4 (results/a4/REVIEW.md).
- A claims ledger (CLAIMS.md).

## 3 Results

### 3.1 Pockets descend by orthology (A1, pre-registered)

Sites are retained at the aligned position in orthologs far above chance (Fig. 1; results/a1/A1_summary.md; verified).

| set | site-equivalence rate |
|---|---|
| Ancestra 1:1 orthologs | 0.375 [0.368, 0.382] |
| OMA-group orthologs | 0.435 [0.427, 0.441] |
| shifted-alignment control | 0.0063 |
| length-matched unrelated proteins | 0.0028 |
| ceiling: 1:1 orthologs ≥ 95 % identity | 0.642 [0.633, 0.651] |

**The detection ceiling is low.** The same human sequence modelled in two overlapping AFDB fragments re-detects only 0.546 of pockets. Non-retention is already 36 % among near-identical orthologs, against 62.5 % overall, so a large part of non-retention comes from pocket calling on independent models, not from evolution. Normalised to the ceiling, 1:1 orthologs retain 0.58 of sites and between-species paralogs 0.18.

**Retention decays with divergence** (Fig. 1a, c).
- By identity: from 0.049 (10–20 %) to 0.622 (90–100 %).
- By split rank: from 0.54 (genus) to 0.31 (kingdom and domain), i.e. 0.84 → 0.48 of the ceiling. Rank effects are mostly identity effects.
- Across bacteria and eukaryotes, ~31 % of sites stay at the equivalent position. This figure carries survivorship bias, because only identifiable, conserved orthologs enter that bin.

**Shape is retained with position.**
- Matched ortholog sites have median cosine 0.704 (IQR 0.542–0.826), against a null median of 0.120.
- The matched site is the partner's most similar site in 82.0 % of cases (26.0 % expected).
- Matched cosine falls from 0.84 at ≥ 90 % identity to ~0.65 across phyla. Paralog matches are lower (0.599).

**Ligand-bound sites are more conserved.** Sites with experimental labels are site-equivalent in 0.594 [0.577, 0.611] of cases vs 0.360 for unlabelled sites (MH OR 2.17 [2.03, 2.32]), consistent with conservation of functional sites (Panchenko et al. 2004; Capra & Singh 2007). Labelled proteins often have PDB templates and better-scored pockets, which may contribute (§4 Limitations).

**Orthologs vs paralogs (H1).** At matched identity, 1:1 orthologs retain sites more often than between-species paralogs: MH OR 2.57 [2.35, 2.81] (OMA orthologs 3.29 [2.99, 3.59]). Three qualifications apply:
1. **Length (post hoc).** Restricting to length ratio ≥ 0.8 gives OR 1.26 [1.19, 1.33]. The length difference is partly biological: domain gain or loss after duplication.
2. **Sampler.** A protein-uniform paralog sampler (verifier) gives a paralog rate of 0.052 instead of 0.116, OR 5.59, and a length-matched OR of 1.87. The direction is robust; the magnitude is not (C2).
3. **Scope.** Site presence at an aligned position tests pocket retention, not functional equivalence. Paralogs often keep the pocket and change specificity, so this is not a test of the functional ortholog conjecture.

![Figure 1](../figures/fig1_descent.png)

*Figure 1. Site equivalence in orthologs and paralogs. (a) By identity bin, all pairs (pre-registered H1 strata); bands are 95 % family-bootstrap CIs. Dashed: ceiling (orthologs ≥ 95 % identity). Dotted and dash-dot: shift and unrelated controls. (b) Length ratio ≥ 0.8 (post hoc). (c) By the rank at which the species pair split. Paralogs here are the family-capped sample (PREREG A.9).*

### 3.2 How common are shared-ancestry and ancestry-independent similarity? (A2)

**τ is strict, so threshold-based counts understate descent.** Matched, site-equivalent ortholog sites have median cosine 0.704, below τ = 0.783. E1 gives P(cos ≥ τ | ortholog) = 0.021, so about 98 % of ortholog site pairs fall below τ, including about two-thirds of site-equivalent ones. Counts of "similar pairs above τ" (E1 numerators, E2, the E3 exposure) capture only the most similar tail of descent. The threshold-free NN view is therefore the primary answer, as pre-registered.

**Nearest-neighbour view (primary, pre-registered; verified).** Each site's most similar site in another protein (Fig. 2a; results/a2/A2_summary.md §5):

| class of the top-1 neighbour | share of sites | same aligned site (A2Y, exploratory) |
|---|---|---|
| ortholog | 15.6 % | 95 % [94, 95] |
| paralog, same species | 7.1 % | 91 % [88, 93] |
| paralog, between species | 7.7 % | 75–78 % |
| remote homolog | 4.1 % | 9–29 % |
| same fold, unclear | 0.8 % | – |
| unrelated | 50.7 % [49.0, 52.1] | – |
| undetermined | 14.1 % | – |

- **Enrichment.** Homologous neighbours make up 34.5 %, about 11× the 3.2 % share of homologs among random partners (76.9 % of random partners are unrelated).
- **Same-site check (A2Y, exploratory, post hoc; independently verified).** Homologous neighbours were aligned to test whether they are the same site. Ortholog and paralog neighbours are almost always the same aligned site; remote-homolog neighbours mostly are not. About 28 % of all sites (0.27–0.29 by alignment method; shift control 0.0005) have a site-equivalent homolog as their nearest pocket.
- **Family weighting** (pre-registered sensitivity): homologous 6.9 % vs unrelated 45.7 %, with undetermined 46 %. The 35 % comes mostly from large families.
- **Top-10 neighbours:** unrelated 60.9 %.
- **Hidden homology.** Pairwise Foldseek on all 814,600 unrelated top-1 protein pairs finds hits in 0.051 % (C13), so the corrected unrelated share is 50.6 % (§3.5). Whole-chain Foldseek confirms only 35 % of remote-homolog NN pairs, so this is a lower bound on hidden homology.
- **Undetermined neighbours (exploratory, post hoc; results/a2z/A2Z_summary.txt, not independently verified).** The 14.1 % undetermined top-1 pairs are all cross-family pairs where one protein lacks a UniProt row (7.05 %) or Pfam/CATH annotation (7.04 %). Pairwise Foldseek on all 225,881 such pairs finds hits in only 0.57 %. Resolving them structurally therefore moves the homologous share from 34.5 % to 34.6 % (family-weighted 7.0 % → 7.1 %), and the unrelated-or-no-detectable-homology share to 64.7 % (family-weighted 91.2 %). The ceiling, if every undetermined pair were homologous, is 48.6 %. A Foldseek miss does not prove absence of homology.

**Why the nearest pocket is usually unrelated: a crowded shape space.** Each top-1 neighbour is a maximum over ~1.8 M candidates, 77 % of them unrelated. With p_unrelated ≈ 0.1 % above τ by construction, each site has on the order of 1,400 unrelated partners above τ (derived: 1.22 × 10¹² unrelated pairs × p_u 0.00101 × 2 / 1.78 M sites ≈ 1,383). Most of the 51 % unrelated share is therefore the expected upper tail of the null, reflecting fingerprint resolution and pocket-space degeneracy (Skolnick & Gao 2013; Zillmer & Walther 2025). It is not a separate evolutionary process. A2Y (exploratory, post hoc; verified) makes this concrete for 20,000 sites with a site-equivalent 1:1 ortholog (Fig. 5e):
- The ortholog site is the top-1 neighbour for only 9.0 % [8.5, 9.5] (verifier 10 %, with a random rather than the A1 ortholog partner), and is in the top 10 for 22 %.
- It is outside the top 200 for 62 % of such sites (91 % below 30 % identity). Its median cosine is 0.707, while the site's actual top-1 has 0.872.
- Such sites still have an unrelated top-1 in 40 % of cases.

Within the ortholog protein, however, the equivalent site is the most similar site in 82 % of cases (A1). The fingerprint ranks well locally but is outranked by null-tail matches globally.

**Exploratory stratification (A2X; cosine and taxonomy tables verified, the latter after a taxid fix; site-property strata not verified; Fig. 5a–b).**
- *By neighbour cosine:* the homologous share is flat at 0.09–0.11 below τ, then rises to 0.16, 0.36 and 0.63 (≥ 0.9).
- *By taxonomic relation:* 0.73 (same species, mostly paralogs), 0.57 (same kingdom), 0.13 (cross-kingdom), 0.11 (cross-domain).
- *By site property:* higher for high burrow score (0.49 vs 0.23), high pLDDT (0.44 vs 0.23) and experimental ligand labels (0.69 vs 0.34). These strata are correlated with annotation coverage.

**E1 rate ratios (pre-registered; point estimates verified, CIs not re-checked).** RR vs unrelated at τ (Fig. 2b):

| class | RR at τ [95 % CI] |
|---|---|
| Ancestra orthologs | 20.8 [15.5, 29.8] |
| OMA orthologs | 39.1 [28.7, 56.6] |
| paralogs, same species | 6.7 [4.1, 10.4] |
| paralogs, between species | 2.9 [2.0, 3.9] |
| remote homologs | 1.43 [0.89, 2.06] |
| same fold, unclear | 0.94 [0.43, 2.75] |
| undetermined | 1.41 [1.23, 1.70] |

The ordering follows the pre-registered expectation, and enrichment grows with stricter τ (orthologs 7.6 at τ99, 65.8 at τ99.99). The verifier obtained the same values within CIs (same-fold RR 0.77 vs 0.94). Size-only similarity gives no enrichment (orthologs 1.09; not re-checked). Its threshold ties at |Δ log V| = 0, so its exceedance rate is ~0.2 %, not 0.1 %. Beyond family level, the fingerprint sees little shared ancestry.

**E2 pair-universe decomposition (secondary, pre-registered; point estimates verified).** Of all site pairs above τ, ancestry accounts for 2.7 % [1.1, 4.4] (A_desc). This rises to at most 9.8 % (verifier 10.8 %) if all excess similarity among undetermined pairs is ancestral; the undetermined term is 0.0716, and the remote-homolog term's CI includes 0. Background is 0.90. This is a base-rate effect. Unrelated site pairs (1.22 × 10¹²) outnumber all homologous ones (ortholog 1.3 × 10⁸, paralog 1.3 × 10¹⁰, remote 3.7 × 10¹⁰; ~5.0 × 10¹⁰ in total) about 24:1. With p_u ≈ 0.1 % by construction, they contribute ~1.2 × 10⁹ high pairs, about 13× the ~9.7 × 10⁷ homologous high pairs (derived from N_c × p_c in results/a2/e1_rates.tsv). E2 answers a pair-counting question; the NN view answers the per-pocket question.

![Figure 2](../figures/fig2_how_common.png)

*Figure 2. (a) Class of each site's most similar site in another protein (top-1, top-1 with cos ≥ τ, top-10, family-weighted top-1) vs random and size-matched random partners. (b) E1 rate ratios with 95 % two-way cluster-bootstrap CIs at three thresholds (log scale).*

### 3.3 Analogy among unrelated pockets (A3)

**Small-molecule pockets: the analogy headline (post hoc; verified).** Restricted to sites with small-molecule labels, 2,232 unrelated pairs exceed τ. 976 of these share a ligand class, against 225 expected (MH OR 6.84 [3.63, 13.13]); the count-matched size-only control gives 0.93 [0.74, 1.18]. Excluding ribosomal proteins from the full universe gives OR 3.22 (verifier; no CI).

**Pre-registered E3 and the ribosome (verified).**
- Among 34,685,908 unrelated labelled pairs, 15,519 exceed τ, and 12,288 of those share a ligand class against 3,253 expected. MH OR 15.5 [9.7, 24.5]; permutation p ≤ 1/1001 (the floor, anti-conservative); size-only 1.01 [0.94, 1.08]; shuffled labels 0.93 [0.80, 1.09]. The OR rises with τ (4.3 at τ99, 31.3 at τ99.99).
- 10,304 of the 12,288 shared pairs (84 %) involve ribosomal proteins sharing the nucleic-acid class. These are rRNA-contact surfaces of different ribosomal proteins, effectively ~43 families (inverse Simpson over the 10,378 nucleic-acid pairs).
- **We do not count these as pocket analogy.**
  - Ribosomal proteins belong to one machine that arose once. They bind a single shared RNA partner.
  - Their surfaces look like cavities only in AFDB monomer models.
  - Their shared "nucleic acid" label is near-certain.
  - Several ribosomal folds may be ancient homologs that the annotation layers miss (Alva et al. 2015).
- The 15.5 stays as the pre-registered number. The biological signal for analogy is the small-molecule and no-ribosome result.
- Outside nucleic acids, the full-universe outcome "shares a non-nucleic-acid class" gives OR 1.10 (verifier). Small-molecule enrichment appears only once the universe is restricted to small-molecule-labelled sites.

**Per ligand class** (Fig. 3b; e3_per_class.tsv; not independently re-implemented). Per-class permutation p values ignore family clustering, so inference rests on the cluster-bootstrap CI. Many classes have few effective clusters, and the bootstrap CIs are unstable (e.g. Fe–S upper bound 7,557).
- *BH q < 0.05 and CI > 1:* Fe–S clusters (207 observed vs 11.2 expected high pairs), nucleic acid, heme (276 vs 10.7), Ca²⁺ (109 vs 6.1), SAM/SAH, Zn²⁺, PLP, Mn²⁺, lipid, adenine nucleotides.
- *BH q < 0.05 but CI covering 1:* FAD/FMN, Fe, Mg, NAD(P), carbohydrate and the catch-all "other"; peptide is depleted (OR 0.63, CI 0.15–1.42).
- *q ≥ 0.05:* other nucleotides, CoA. Not testable: Cu, Co, ThDP.

Rigid, compact cofactors and metals dominate. For these, similar pockets on unrelated folds most plausibly reflect binding physics, with no evidence of selection for pocket similarity. Adenine-nucleotide, FAD and NAD(P) pairs between Rossmann-like and P-loop folds are remote-homology candidates, not analogy (Laurino et al. 2016; Longo et al. 2020).

**Exploratory NN split of labelled sites (A3Y; verified; Fig. 5c).** This is the direct per-pocket answer to Q4 for the 8,743 experimentally labelled sites. Each labelled site's nearest labelled neighbour in another protein is classified as:
- **descent:** a homologous neighbour;
- **ligand-supported analogy:** an unrelated neighbour sharing a ligand class, counted only in excess of the chance rate among volume-matched random unrelated labelled partners;
- **unexplained:** the remaining unrelated neighbours.

CIs cluster by query root family with the expected rates held fixed, so they are optimistic.

| view | n | descent | ligand-supported analogy | unexplained | undetermined |
|---|---|---|---|---|---|
| labelled-only NN, without ribosomal proteins | 7,259 | 0.465 | **0.049 [0.040, 0.058]** (≈ 356 sites, derived as share × n) | 0.450 | 0.035 |
| labelled-only NN, small-molecule queries | 4,817 | 0.508 | **0.047 [0.037, 0.059]** | 0.406 | 0.039 |
| labelled-only NN, all labelled sites | 8,743 | 0.438 [0.406, 0.475] | 0.097 [0.084, 0.112] (≈ 848 sites, derived) | 0.433 | 0.031 |
| NN among all 1.78 M sites, all labelled | 8,743 | 0.693 [0.672, 0.714] | 0.001 | 0.263 | 0.043 |

- Ribosomal pairs make up about 58 % of the all-site analogy count (848 vs 356 sites). The "without" row drops queries whose query or neighbour is ribosomal, so it conditions on the outcome.
- Descent here means a homologous neighbour. In this labelled-only view, A1 confirms site equivalence for 5 % of queries (4.5 % without ribosomal proteins; 15 % in the all-sites view). Mapped pairs are almost always equivalent, but most pairs are not covered by an A1 pair set.
- When the neighbour may be any site, labelled sites have a homologous nearest neighbour 69 % of the time. Their unrelated neighbours are almost never labelled, so ligand support cannot be assessed in that view.

**Calibration** (design-specified, not pre-registered; not independently verified). Precision for "same small-molecule class" at τ is 0.037 in the fitting half of root families and 0.080 in the held-out half (base rate 0.031). The 2× swing shows that precision is family-dependent, not calibrated. High similarity between unrelated pockets is weakly informative for small molecules.

**Controls: textbook functional convergence is not geometric convergence** (Fig. 4; named panels not independently re-implemented).
- **aaRS class I vs II (pre-registered primary positive control):** 0 of 1,122 pairs above τ (median 87th percentile of the null).
- **PLP fold I vs IV:** 92nd percentile.
- **Catalase vs KatG:** 85th percentile.
- **Negative controls:** dPGM vs iPGM 74th; IPP isomerase I vs II 58th.
- **Same cofactor, different folds:** few pairs reach τ. The highest is cytochrome b5 vs globin (7.3 %, but only 11 % of these pairs are classed unrelated), then catalase vs other peroxidases (2.0 %) and catalase vs cytochrome b5 (1.0 %); all others are ≤ 0.2 %.
- **Trap QC:** known remote homologs leak into "unrelated". In the A3 control panel (one active site per protein), the leak is 16 % for protein kinase vs ATP-grasp and 50 % for periplasmic binding proteins I vs II. In the pre-registered trap QC (PREREG A.13; results/orthology/trap_qc.tsv; 20,000 protein pairs, assuming annotation-undetermined pairs pass the Foldseek check), it is 25 % and 85 %.

The deep dive explains the aaRS failure (§3.4.7). A **post-hoc catalytic-triad control** (results/controls/triad_control.txt; independently verified, results/controls/VERIFICATION_triad.txt) points the same way:
- Chymotrypsin-fold vs subtilisin active sites (Ser-His-Asp on different folds) sit at the 89.5th percentile median, with 0.3 % of pairs above τ.
- Within-family S1–S1 pairs reach the 96.4th percentile and 1.7 % above τ.
- Cross-fold pairs involving α/β-hydrolase or SGNH triad sites sit at the 46th–61st percentile medians (≤ 0.1 % above τ), i.e. no more similar than random pairs. Within-fold α/β–α/β and SGNH–SGNH pairs reach only the 64th–68th percentile (0.3–0.6 % above τ), so these sites are diverse even within a fold.
- Many cross-fold triad pairs are not classed "unrelated" (unrelated share 0.08–0.26 for pairs with subtilisin, α/β-hydrolase or SGNH sides) because they share broad annotation labels.

The shape descriptor does not capture catalytic-residue convergence. Convergent catalytic machinery on different scaffolds sits in pockets of different overall shape. This is a limitation of pocket-shape descriptors, and also a finding: functional convergence without geometric pocket convergence.

**Catalogue (pre-registered unit; counts independently verified, results/a3/VERIFICATION_catalogue.txt; the site-equivalence underlying the deep-conservation tier was not re-derived).** Unrelated ∧ cos ≥ τ ∧ shared specific class, with experimental labels on both sides:
- 430 small-molecule events, 119 after lineage merging (~30 effective families); heme and Fe–S make up about half the rows.
- In the deep-conservation tier: 229 small-molecule events, 70 lineage-merged.
- 3,295 macromolecular events (374 lineage-merged), dominated by ribosomal rRNA surfaces.
- The lineage-merged counts depend on the site set used for the union-find. Merging over small-molecule sites only gives 130 events (75 in the deep tier).

Events are family-pair counts, not independent origins. One globin–cytochrome-c analogy, for instance, appears 79 times. The recheck found no Foldseek hit (E < 1e-3), no TM ≥ 0.5 and no shared annotation. Foldseek confirms only 12 % of random annotation remote-homolog pairs, however, so the catalogue lists analogy candidates. A post-hoc ligand-moiety check (A3X; Appendix A) found 84 of 94 assessable lineage-merged events concordant, but the filter is weak.

![Figure 3](../figures/fig3_e3.png)

*Figure 3. (a) E3 MH odds ratios (log) with 95 % cluster-bootstrap CIs. Blue: pre-registered primary and τ sensitivities, 84 % ribosomal. Green: post-hoc small-molecule and no-ribosome restrictions; the no-ribosome value has no CI. Grey: controls. (b) Per-class ORs; text gives observed / expected same-class high pairs.*

![Figure 4](../figures/fig4_controls.png)

*Figure 4. Named control panels: each pair's cosine as a percentile of the random unrelated null, with τ99 and primary τ lines. Text: number of pairs, share ≥ τ, maximum percentile.*

![Figure 5](../figures/fig5_exploratory_nn.png)

*Figure 5 (exploratory). (a, b) Class of each site's top-1 neighbour by neighbour cosine and taxonomic relation (A2X). (c) A3Y split of labelled sites. (d) Share of homologous top-1 neighbours that are the same aligned site, by class and alignment method, with the shift control (A2Y). (e) Rank of the site-equivalent 1:1 ortholog site among the query's cross-protein neighbours, by identity bin (A2Y; exploratory, post hoc; independently verified).*

### 3.4 Deep dives (A4)

Five catalogue events from the deep-conservation, small-molecule shortlist were examined: one per ligand class (results/a4/DEEP_DIVES.md v2, after independent structural review in results/a4/REVIEW.md; scripts/a4/). The reviewer reproduced all TM-scores, PDB identities, residue numbers and metal shells.

| case (ligand) | cos | TM full / pocket domain | Foldseek E min | ligand contacts in site (A / B) | verdict (confidence) |
|---|---|---|---|---|---|
| BCAT2 human vs cysM M. tuberculosis (PLP) | 0.877 | 0.25 / 0.38 | 1.4 | 0.94 / 0.33 | same cofactor, two PLP folds, mirrored Lys; match mostly cysM substrate cleft (low–moderate) |
| end M. tuberculosis vs HAGH human (Zn) | 0.880 | 0.34 / 0.33 | 0.29 | 1.0 / 7 of 8 | generic His/carboxylate-bridged Zn hydrolytic centres (moderate) |
| CKX7 Arabidopsis vs dauA P. aeruginosa (FAD) | 0.911 | 0.30 / n.a. | 0.37 | 0.58 / 0.36 | different FAD sub-sites → largely geometric coincidence (moderate) |
| ccpA P. aeruginosa vs HBB human (heme) | 0.885 | 0.35 / 0.41 | 1.6 | 1.0 / 1.0 | heme in all-α hydrophobic pockets; axial ligands differ (moderate) |
| PLEKHA8 vs SPHK1, human (lipid) | 0.860 | 0.24 / 0.26 | 3.4 | 0.91–0.97 (by chain copy) / 1.0 | shape/hydrophobicity-driven sphingolipid tunnel (low–moderate) |

We found no evidence of homology in any case: no shared annotation or Ancestra family, TM < 0.5, Foldseek E ≫ 1e-3. This does not prove independent origin (heme, for instance, involves two all-α folds). Limits: one site pair and one structure per side; ortholog depth includes 1:m/m:m pairs, and two nematode proteomes (Brugia, Trichuris) are contamination-prone (results/a4/DEEP_DIVES.md).

**3.4.1 PLP.** Fold type IV (BCAT2) vs fold type II (cysM). Superposing the cofactor (RMSD 0.62 Å) aligns the Schiff-base Lys NZ, an O3 donor and a phosphate-binding helix N-terminus. The Lys, however, approaches the ring from opposite faces (Cα 8.8 Å apart), so the equivalence holds only at NZ. This is the clearest mechanistic analogy among the five. The cysM atlas site holds only 5 of 15 PLP contacts and is mostly the substrate cleft; the monomer model may truncate this dimeric-enzyme site.

**3.4.2 Zn.** Endonuclease IV (TIM barrel, trinuclear Zn) vs glyoxalase II (metallo-β-lactamase, binuclear Zn). Both have His-rich lining with a carboxylate bridging a Zn pair at ~3.3 Å. This is a known generic convergence of hydrolytic metal centres.

**3.4.3 FAD.** CKX7 (PCMH/VAO) vs dauA (GR2/DAAO Rossmann-like). The atlas sites hold different parts of FAD: adenosine and diphosphate in CKX7, ribityl and isoalloxazine in dauA. The match is a largely geometric coincidence between generic Gly/Ser/Thr-rich dinucleotide pockets.

**3.4.4 Heme.** Cytochrome-c domain vs β-globin: both bury heme in an all-α hydrophobic pocket (porphyrin fit 0.20 Å). The axial ligands differ (His + Met with thioether attachment, vs proximal His with distal CO/His). This is a known analogy.

**3.4.5 Lipid.** The PLEKHA8 GLTP-like all-α domain (glucosylceramide, PDB 5kdi) and the SPHK1 β-sandwich lipid domain (sphingosine, 3vzb) both form large hydrophobic tunnels with head-group recognition at one end. The similarity is shape-driven. (The 6S8 → lipid mapping was added for this case only; A3 labels were frozen; DEVIATIONS 23:50.)

#### 3.4.6 AF3 co-folding

Twelve AF3 jobs were run (the PREREG cap; results/a4/af3/AF3_SUMMARY.md; first pass, not independently checked; scripts/af3/): three cases × two proteins × {shared ligand, decoy of similar size}, each with 2 seeds × 5 samples. The PREREG criteria require the shared ligand to be placed in the BURROW site (≥ 50 % of contacts, and ipTM ≥ 0.5 or pLDDT ≥ 70) and the decoy to do worse.

| case | shared ligand placed | decoy | verdict |
|---|---|---|---|
| lipid (sphingosine vs glutathione) | PLEKHA8 0.78, SPHK1 1.00 in site; 10/10 samples each | not placed (0 site contacts) | supportive on both proteins |
| PLP (PLP vs thiamine) | BCAT2 passes (0.89; 10/10). cysM fails (0.44): AF3 puts PLP in the crystallographic cofactor pocket (1.1 Å from PDB 3DWI), but the BURROW site lines the adjacent substrate cavity | thiamine passes in cysM only via ipTM, at pLDDT 46 | partial (BCAT2 only); exposes the site-definition issue and a weak "ipTM or pLDDT" clause |
| Zn (Zn vs Mg) | both proteins, ions within 0.1–0.2 Å of PDB positions | Mg placed identically | uninformative: an ion decoy cannot separate metal classes |

**Caveats.**
- Every comparison structure predates the AF3 training cutoff, so agreement with PDB poses may reflect memorisation rather than independent prediction.
- The M. tuberculosis proteins had no templates and a different MSA source.
- ipTM for single small ligands is high even off-site.

AF3 therefore adds support only for the lipid case and does not test analogy independently of known structures.

#### 3.4.7 Why the aaRS positive control fails

From scripts/a4/06_aars_failure.py (738 class I and 735 class II proteins):
- **Detection is not the main loss.** A median of 100 % (class I) and 78 % (class II) of annotated active-site residues lie in a BURROW site, usually a single one.
- **The descriptor is insensitive for large clefts.** These sites are large (~84th–90th volume percentile). Even same-amino-acid homologs reach τ in only 12 % (I) and 30 % (II) of pairs with the annotated-site metric.
- **Class I and II sites differ in shape.** With the best-site metric, same-amino-acid homologs reach τ in 41 % (I–I) and 58 % (II–II) of pairs, but class I vs II only 0.17 %, below random protein pairs (1.1 %).

This failure was foreseeable. The two classes are the textbook case of reaction-level convergence on different architectures, with different ATP conformations and opposite approaches to the adenylate (literature listed in results/a4, not Crossref-checked here). Because the 0.17 % comes from the descriptor under test, we rest the "different geometry" reading mainly on that literature. aaRS I/II, like the triad control, is functional convergence without geometric pocket convergence, and an ill-posed positive control for a shape descriptor.

### 3.5 Robustness: Foldseek check of unrelated nearest neighbours

The Foldseek all-vs-all was abandoned (DEVIATIONS 23:37). It was replaced by pairwise Foldseek (3Di+AA, whole chains, E < 1e-3) on all unique top-1 NN protein pairs (results/a2/nn_foldseek_check/SUMMARY.txt; hit rates independently verified, results/a2/nn_foldseek_check/VERIFICATION.txt).

| top-1 class | protein pairs | Foldseek hits |
|---|---|---|
| unrelated | 814,600 | 0.051 % |
| same fold, unclear | 12,381 | 0.33 % |
| remote homolog | 64,970 | 34.7 % |
| ortholog (sample) | 50,000 | 99.9 % |

Hidden homology among unrelated NN pairs is below detection by whole-chain Foldseek. The detector misses deep homology, though: remote-homolog calls mostly rest on one broad superfamily-level label (ECOD H-group alone for 30 % of random remote pairs), and such pairs are confirmed in only ~4 %. Pairs that share PANTHER, COG or an AFDB cluster are confirmed in 62–94 %. The classification is therefore conservative toward analogy (broad labels pull pairs out of "unrelated"). Hidden homology among the remaining unrelated pairs is bounded from below only.

### 3.6 Stress test of the crowding result (V1–V3b; PREREG Addenda B–D, added 29 Oct)

The NN view and A2Y were the most novel results and the most exposed to one alternative: that "crowding" is a property of the learned fingerprint rather than of pocket geometry. Two checks were frozen before computation (Addendum B, post hoc relative to the original pre-registration), and a third, exploratory one after them (Addendum C).

**V1, fingerprint-independent similarity (results/v1_orthogonal/SUMMARY.txt; independent re-implementation results/v1_orthogonal/VERIFICATION.txt).** For 2,000 sites whose top-1 neighbour is unrelated but which have a site-equivalent 1:1-ortholog site ranked lower, a non-learned, sequence-order-independent superposition score S (typed CA + side-chain pseudo-atoms, Kabsch + Hungarian matching) was computed against the unrelated top-1, the outranked ortholog site and a volume-matched random unrelated site.
- *V1a (is the unrelated top-1 geometrically similar beyond chance?):* yes, but weakly. P(S_NN > S_random) = 0.694 [0.673, 0.714]. Median S 0.24 vs 0.20. The verifier's three variants (element-typed and untyped heavy atoms, backbone + Cβ) give 0.61–0.62, with medians 0.01–0.02 apart. For comparison, homologous top-1 neighbours beat random in 0.95.
- *V1b (does the outranked ortholog site look more similar than the unrelated top-1?):* in most queries, yes. Primary score 0.857 [0.842, 0.871], above the frozen 0.8 bound ("mainly fingerprint resolution"). Without residue types 0.67; verifier variants 0.71 (untyped atoms), 0.78 (element-typed) and 0.79 (backbone + Cβ). These sit in the frozen "mixed" band. Below 30 % query–ortholog identity, the primary V1b is 0.73.
- *Agreement with the fingerprint.* Spearman ρ(S, cosine) is 0.73 over homolog-NN triples but 0.25 over unrelated-NN triples, and 0.20 within unrelated top-1 pairs. Unrelated top-1 pairs mostly sit at cosine ≈ 0.85 with S near the random level (results/v1_orthogonal/v1_scores.png).

**V2, universe size (results/v2_rarefaction/SUMMARY.txt; independently verified, VERIFICATION.txt).** The post hoc prediction (Addendum B), that the homologous NN share falls as proteomes are added, is **not supported**. It rises from 0.26 ± 0.05 (k = 5 proteomes, unconstrained subsets; constrained 0.28) to 0.30–0.32 (k = 20–30) and 0.353 (k = 46). The unrelated share falls from 0.61 to 0.51, and top-200 truncation is negligible (missing ≤ 0.07 % in any subset). The verifier traced the rise mainly to orthologs (+0.12 from k = 5 to 46), with a smaller gain in between-species paralogs (+0.05) and a fall in same-species paralogs (−0.06). The rise reflects ortholog availability. "Homologous" in V2 includes same-fold-unclear, as in the A2 NN view; in V3 it excludes it. The two differ by ≤ 0.01.

**V3, re-ranking by geometry (exploratory, Addendum C; results/v3_rerank/SUMMARY.txt; numbers reproduced exactly by results/v3_rerank/VERIFICATION.txt, verdict PARTLY: see V3b).** For 999 random query sites, the fingerprint top-200 cross-protein candidate sites were re-ranked by S. With the typed score S_sup, the top-1 composition moves from unrelated 0.489 [0.454, 0.523] / homologous 0.363 [0.327, 0.397] (fingerprint, same queries) to unrelated 0.380 [0.347, 0.415] / homologous 0.514 [0.475, 0.549]; orthologs rise from 0.161 to 0.234. With the untyped, geometry-only score S_geo it barely moves: unrelated 0.483, homologous 0.389. Where the fingerprint top-1 is unrelated, the S_sup top-1 is homologous in 0.32, and the S_geo top-1 in 0.20. The S-ranked top-1 has median fingerprint rank 49 (S_sup) and 66 (S_geo). Re-ranking only within the fingerprint top-200 bounds the change from below.

**V3b, independent geometry scorers at full scale (exploratory, Addendum D, frozen after the V3 verification; results/v3b_geometry_rerank/SUMMARY.txt; verification: results/v3b_geometry_rerank/VERIFICATION.txt).** The V3 verifier's two scorers re-ranked the same 999 queries' top-200: an all-heavy-atom superposition, and a backbone + Cβ superposition that uses no residue identity. Both moved the top-1 toward homologs. The homologous share became 0.459 [0.420, 0.491] (+0.096 [0.073, 0.119]) and 0.504 [0.462, 0.539] (+0.140 [0.113, 0.164]), and the unrelated share 0.416 and 0.373. V3's S_geo gave +0.026 [−0.001, +0.051]. Where the fingerprint top-1 is unrelated, the backbone + Cβ top-1 is homologous in 0.30. Each scorer picks the fingerprint's top-1 in only 12 % of queries. Under the Addendum D rule (backbone + Cβ CI excludes 0), residue-type circularity cannot explain the shift, and the unrelated-majority NN share is attributed in part to descriptor resolution. S_geo, with two points per residue, is the outlier. It is probably too coarse to resolve pockets: the verifier's heavy-atom score correlates with it at ρ 0.88 on random pairs but agrees on the top-1 in only 32 % of queries.

![Figure 6](../figures/fig6_crowding_stress_test.png)

*Figure 6. Stress test of the crowding result. (a) V1: typed superposition score S of the fingerprint top-1 neighbour, the conserved site-equivalent ortholog site and a volume-matched random unrelated site, for queries whose top-1 is unrelated (left) or homologous (right). (b) V2: top-1 class shares vs number of proteomes (unconstrained random subsets, 10 per k). (c) V3/V3b: top-1 composition of 999 random queries by fingerprint, and after re-ranking the fingerprint top-200 by four superposition scores: CA + side chain typed (S_sup) and untyped (S_geo), all heavy atoms untyped, and backbone + Cβ only (V3b). Scripts: scripts/report/make_fig6_validation.py.*

**Reading.**
- *Part of the unrelated share is fingerprint resolution.* The fingerprint's unrelated top-1 hits are only marginally closer than random by superposition: median 0.24 vs 0.20, the verifier's medians 0.01–0.02 apart, ρ(S, cosine) 0.20 within these pairs. The outranked conserved ortholog site scores higher in 67–86 % of comparisons (frozen rule: primary met; alternatives "mixed").
- *Fingerprint-independent re-ranking favours homologs.* Re-ranking each pocket's top-200 makes homologs the largest top-1 class for three of four scores (46–51 %). This includes a residue-identity-free backbone + Cβ score, so it is not merely sequence identity. Only the coarsest score is flat. Re-ranking within the top-200 bounds the change from below.
- *Sampling matters.* The homologous share also rises with proteome count (V2).
- *Some degeneracy is real.* Even after re-ranking, 37–42 % of top matches are unrelated.

So the A2Y statement that a conserved ortholog site is rarely the top match (9 %) mainly describes the fingerprint. The 51 % unrelated NN share depends on the descriptor and on taxon sampling. Within the fingerprint top-200, three of four geometry scores make homologs the largest class of top match. The heavy-atom score's homolog and unrelated CIs overlap, and no analysis combines re-ranking with denser sampling. Status: V1 and V2 are post hoc (Addendum B, frozen before computation). V1 is partly confirmed by an independent re-implementation: the direction holds, and the V1b magnitude depends on the method. V2 is independently confirmed. V3 is exploratory; its numbers were reproduced, but its geometry-only reading was not. V3b is exploratory (Addendum D). It was run by the V3 verifier with its own scorers and confirmed by a further independent check (exact recompute, no leakage of residue or fingerprint information, own scorer ρ 0.75–0.79).

## 4 Discussion

**Answers to the four questions.**
- **Q1, do pockets descend by orthology?** Yes. 37.5 % of sites are retained at the aligned position in 1:1 orthologs (58 % of the detection ceiling), with shape largely preserved (median cosine 0.70). Homologous nearest neighbours are the same aligned site for 75–95 % of ortholog and paralog neighbours (pre-registered; same-site check exploratory).
- **Q2, is there convergence?** There is analogy: unrelated small-molecule pockets that are highly similar share a ligand class 6.8× more often than chance (post hoc; pre-registered all-ligand OR 15.5 is 84 % ribosomal). Five deep dives found known types of cofactor-binding analogy, not new convergent evolution. Strict convergent evolution was not tested.
- **Q3, to what extent?** Limited. 119 lineage-merged small-molecule events (~30 effective families) are concentrated in rigid cofactors and metals (pre-registered catalogue; counts independently verified). Textbook catalytic convergence (aaRS, Ser-His-Asp triads) is invisible to the shape descriptor (pre-registered and post-hoc controls).
- **Q4, how common is each?** By fingerprint, a pocket's closest match in another protein is homologous in 35 % of cases (about 11× random; 69 % for ligand-bound sites, exploratory) and unrelated in 51 % (pre-registered NN view). This split overstates unrelated matches. Re-ranking by fingerprint-independent superposition, including a residue-identity-free score, raises the homologous share to 46–51 % (exploratory V3/V3b), and it also rises with proteome count (V2). Ligand-supported analogy accounts for ~5 % of labelled sites' nearest similarity outside the ribosome (exploratory A3Y). By superposition, most unrelated nearest matches are only marginally more similar than random pockets, so they are not evidence of convergence.

**Descent.** Pockets clearly descend by orthology. Sites persist at the aligned position far above chance, retention decays steadily with divergence, and matched sites keep their shape. Ligand-bound sites are retained more often (OR 2.17) and have homologous nearest neighbours 69 % of the time, against 35 % for all sites. These are the cleanest evidence that functional pockets descend. Much apparent loss is detection noise: near-identical sequences re-detect only 64 % of sites. Orthologs retain sites more than between-species paralogs, but for proteins of similar length the advantage is small (OR 1.26–1.87 depending on the sampler). Because this measures pocket retention rather than function, it agrees with the "weak but real" reading of the ortholog conjecture (Altenhoff et al. 2012) without testing it directly (Chen & Zhang 2012).

**Why descent does not dominate the fingerprint nearest-neighbour view.** Homologs are strongly enriched among a pocket's nearest neighbours (orthologs 21× by E1; homologous neighbours 11× random). Yet for a typical pocket the single best fingerprint match is more often in an unrelated protein, and only 9 % of sites with a site-equivalent ortholog have it as their top match (exploratory). The stress tests (§3.6) show this is in part a descriptor effect (exploratory). By independent superposition, the unrelated top matches are only marginally closer than random, and the outranked ortholog site usually scores higher. Re-ranking each pocket's top-200 by fingerprint-independent geometry, including a backbone + Cβ score without residue identity, makes homologs the largest class of top match (46–51 %; exploratory). Sampling matters as well: the homologous share rises with proteome count. Some degeneracy remains, since 37–42 % of re-ranked top matches are unrelated, in line with Skolnick & Gao (2013) and Zillmer & Walther (2025). The learned fingerprint was trained with homologs masked (docs/TOOLS.md). It may therefore under-weight the fine geometry that descended pockets share, which could explain why it ranks unrelated pockets that are barely closer than random above conserved ortholog sites. The 51 % figure is specific to this descriptor and these 46 proteomes, and it is not a rate of convergence.

**Analogy, not convergent evolution.** Among unrelated proteins with small-molecule labels, high pocket similarity predicts a shared ligand class (OR 6.8, post hoc), concentrated in heme, Fe–S, Ca²⁺, Zn²⁺, SAM and PLP. This is analogy, or independent recruitment of the same cofactor in Doolittle's (1994) sense. Strict convergent evolution would require showing lineages becoming more similar over time (Stayton 2015), and we did not reconstruct ancestral pockets. The "unrelated" call also cannot exclude ancient homology: whole-chain Foldseek confirms only a minority of annotated remote homologs, and trap pairs leak. The deep-conservation tier shows both sites are old in their own lineages; it does not prove independent origin. The deep dives show the analogies are real but chemically unsurprising. For rigid cofactors, similar pockets on unrelated folds most plausibly follow from binding physics.

**Functional convergence without geometric convergence.** The fingerprint does not recover classical convergent active sites: aaRS I vs II, PLP fold I vs IV, catalase vs KatG and the Ser-His-Asp triad folds. For aaRS, the class I vs II active sites are less similar than random pairs. Convergence documented at the level of reaction or catalytic residues (Gherardini et al. 2007; Riziotis et al. 2024; Buller & Townsend 2013) evidently does not imply convergent pocket shape. A residue-constellation method would be needed to detect it. This matches Barelier et al. (2015): shared ligands usually do not mean shared environments.

**What is new, to our knowledge.**
1. A proteome-scale, site-level measure of pocket retention along orthology, normalised by a measured detection ceiling and tested against paralogs at matched identity.
2. A base-rate-aware partition of pocket similarity by relationship class (E1, E2, NN view), showing why homology is enriched yet a minority among nearest neighbours.
3. A null-controlled test of ligand-supported analogy with size-only and shuffled controls, which identifies the ribosome as the source of most of the pre-registered signal.
4. Evidence, from two control families, that textbook functional convergence is not geometric pocket convergence.
5. Residue-level deep dives grading analogy candidates, and an exploratory NN-level split of labelled pockets.
6. A stress test of the nearest-neighbour result (exploratory) showing that a learned pocket fingerprint over-ranks unrelated pockets that are barely closer than random: fingerprint-independent superposition (including a residue-identity-free score) and denser proteome sampling both shift nearest pockets toward homologs.

**Limitations.**
- **Detection.** BURROW recall is ~70 % (DESIGN.md §8), and only 64 % of sites are re-found in near-identical orthologs.
- **Fingerprint.**
  - Low early precision (hit@100 0.078) and modest discrimination of fold-unrelated ligand-sharing pairs (TOUGH-M1 ROC-AUC 0.699; both from the pocketcompare validation, docs/TOOLS.md).
  - Insensitive for large catalytic clefts.
  - Trained with homologs masked and with AF-dimer interface pairs, which may reward interface-like basic surfaces (relevant to the ribosomal signal).
  - Recall for convergent catalytic geometry is untested beyond the panels used here.
- **Threshold.** τ is strict, so all above-τ counts understate descent.
- **Labels.** Only 0.49 % of sites have experimental labels, biased toward model organisms and structurally studied complexes.
- **"Unrelated".** The call is annotation-based. Pairwise Foldseek confirms only 12 % of random and 35 % of NN annotation remote homologs, and trap pairs leak (16–50 %). Hidden homology is a lower bound, and TM was computed on whole chains.
- **Orthology.** Ancestra failed the pessimistic OMA gate. A1 and E1 agree in direction between Ancestra and OMA, and OMA gives larger effects.
- **Sampler dependence.** H1 magnitude changes about 2× between PREREG-compliant paralog samplers.
- **Structures.**
  - AFDB monomers in apo form: interface sites (dimeric PLP, NAD(P) and FAD enzymes) are truncated, and cryptic sites are missed; AF models also lack cofactors (cf. Hekkelman et al. 2023).
  - Ortholog models share MSAs and templates and may memorise PDB site geometry. This can inflate retention and shape similarity, and it confounds labelled-vs-unlabelled contrasts, since labelled proteins have template-quality models.
  - Ribosomal proteins fold properly only in the ribosome.
- **Taxon sampling.** 46 proteomes with one archaeon and paralog-rich plants.
- **Inference.** Permutation p values ignore clustering. NN and A3Y CIs are optimistic. Per-class ORs rest on few effective families.
- **Status of results.** Post-hoc and exploratory results are labelled throughout. A3X, AF3, the per-class E3 ORs, the calibration split and the named control panels are not independently verified. AF3 agreement may reflect memorisation.
- **Process.** AI agents planned, ran, verified and wrote the project within the ~24 h budget set in PROMPT.md. No human has reviewed the code, data joins or this text, and literature numbers marked *(summary)* in LITERATURE.md were read through automated summaries.

## 5 Reproducibility

- **Data.** DATA.md lists the source, version, checksum and licence of every dataset. Restricted and large data are not committed; data/ligand_classes.tsv is committed.
- **Seeds.** `SEEDS = [0, 1, 2, 3, 4]` (PREREG.md). Seed 0 is used for primary samples, the τ null and bootstraps; seed 1 for the p_unrelated sample.
- **Rerun order** (project root, `.venv/bin/python`):
  1. Inputs: scripts/00–05, fetch_taxdump.sh; kNN: scripts/build_knn.py.
  2. Sites and labels: scripts/sites/01–06.
  3. Orthology: scripts/build_ancestra_inputs.py, scripts/run_ancestra_tier1.sh accurate 32, scripts/orthology/run_all.sh. Homology: scripts/homology/build_homology_labels.py, foldseek_build_db.sh.
  4. A1: scripts/a1/build_pairs.py → run_a1.py → fragment_ceiling.py → analyze_a1.py.
  5. A2: `bash scripts/a2/run_a2.sh`. A3: `bash scripts/a3/run_a3.sh`. Controls: scripts/controls/check_panel.py, triad_control.py.
  6. Exploratory and robustness: scripts/a2x/, scripts/a2y/01–03, scripts/a3y/, scripts/a3x/01–03, scripts/homology/nn_foldseek_check.py. Deep dives: scripts/a4/01–07. AF3: scripts/af3/ (a4_jobs.tsv → a4_build_inputs.sh → run_af3.sh → a4_evaluate.py, a4_pdb_compare.py).
  7. Verification: results/*/verification*; results/a2x, a2y, a3y/VERIFICATION.txt; results/a3/VERIFICATION_catalogue.txt; results/controls/VERIFICATION_triad.txt; results/a2/nn_foldseek_check/VERIFICATION.txt (some verifier code is not committed); results/a4/REVIEW.md. Toy tests: scripts/*/tests.
  8. Figures: `.venv/bin/python scripts/report/make_figures.py` writes figures/fig1–5 at 150 dpi from the results tables.
- **Reproduction check** (reviews/REPRO_CHECK.txt, agent-run). All 10 toy and unit test files pass. A rerun of the A2 and A3 pipelines and the figure script reproduced 274 files byte-identically and 4 within ≤ 1e-14; Foldseek alignments were read from cache. The check lists remaining documentation gaps (e.g. BioLiP and cached-MSA licences unconfirmed).
- **Setup.** README.md and REPRODUCE.md give the entry point. requirements.lock.txt pins the Python environment.
- **Claims.** CLAIMS.md (C1–C22) maps headline numbers to files, scripts and verifiers.

## Appendix A: supplementary details

**E2 formula.** A_desc = Σ_{ortholog, paralog, remote} N_c(p_c − p_u)/N_high. A_unclear is the same sum over same-fold and undetermined pairs. B = N_total·p_u/N_high, so A_desc + A_unclear + B = 1.

Terms at τ:
- ortholog 0.0015 (two-thirds from site-equivalent pairs);
- same-species paralogs 0.0031;
- between-species paralogs 0.013;
- remote 0.0089 [−0.0024, 0.0217];
- undetermined 0.0716.

Verifier: 0.028 / 0.080 / 0.893.

**Effective sample sizes.**
- Ribosomal nucleic-acid E3 pairs: ~43 effective families.
- Small-molecule catalogue: ~29.5 effective families.

**A3X (exploratory, post hoc, unverified).** Ligand atoms contacted by each atlas site were taken from PDB complexes of the same protein, and pairs with atom-name Jaccard ≥ 0.5 were called concordant.
- 84 of 94 assessable lineage-merged small-molecule events are concordant (76 at J ≥ 0.7); excluding metals, 37 of 47.
- The filter is weak: the FAD pair the deep dive called non-equivalent passes at J 0.52. "Concordant" means "not excluded".

**A2X site-property strata** (not independently verified). Homologous NN share by proteome ranges 0.18–0.54, highest for Enterobacteriaceae and rodents (many close relatives in the set).

## Appendix B: response to round-3 reviews

Must-fix items were adopted:
- **Title, abstract and Discussion reframed.** Descent is enriched but a minority among nearest neighbours; it dominates only for ligand-bound pockets and at high similarity.
- **Ribosomal signal demoted.** It is not counted as pocket analogy; the analogy headline is small-molecule OR 6.8, the no-ribosome results and A3Y 4.9 %.
- **Exploratory and post-hoc labels** added wherever a number carries a conclusion.
- **Per-class E3 lists** corrected against e3_per_class.tsv, with a note that permutation p values are anti-conservative; the headline p is reported as ≤ 1/1001.
- **One-sentence answers** to Q1–Q4 open the Discussion.

Should-fix items, by reviewer:
- *PI 3 (51 % = null tail):* adopted, with the derived per-site count and A2Y ranks.
- *PI 4 / E6 (site equivalence of NNs):* run as A2Y (exploratory, post hoc), independently verified and reported.
- *PI 5:* "confirm unrelated" changed to "found no evidence of homology"; C13 wording as "below detection" in text (CLAIMS.md itself not edited).
- *PI 6:* AF3 reported against the PREREG criteria, with a memorisation caveat.
- *PI 7:* TOUGH-M1, ProSPECCTs and "to our knowledge" added. Pocketome (Kufareva 2012) and ConSurf are not in the Crossref-checked LITERATURE.md and were not cited.
- *PI 8, Stats 11:* one corrected unrelated share (50.6 %, full Foldseek check); the larger-sample Foldseek recalls (35 %, 12.4 %) used throughout.
- *PI 9:* E2 algebra, effective sizes and A3X moved to Appendix A. The abstract still carries ~20 numbers because the coordinator asked for key numbers.
- *Stats 4–10, 13:* NN and A3Y CI scope stated; E2 range explained; base-rate arithmetic corrected (24:1, ~12×); calibration halves reported; effective-family wording fixed; A3Y counts given; size-only small-molecule OR taken from e3_main.tsv (0.93); E1 CIs and size-only tie added.
- *Stats 12:* A3Y_summary.md now records its verification; results/a3/A3_summary.md and A2X_summary.md headers still say "not independently verified" (stale for the parts since verified).
- *Struct-evo 1:* adopted. Whether ribosomal pairs are the same universal RP family split by annotation was not checked (no time).
- *Struct-evo 2:* "analogy" used throughout; "independent-origin" renamed "deep-conservation tier"; Doolittle 1994 cited.
- *Struct-evo 3–4:* the heme 79× inflation is carried into the text. The triad control was added (post hoc). Jansonius 1998, Eriani 1990 and Arnez & Moras 1997 are not in LITERATURE.md, so they are referred to without citation.
- *Struct-evo 5–8:* scope of H1, survivorship bias and Panchenko/Chen & Zhang adopted; structure caveats added (Saldaño 2022 not in LITERATURE.md, so AlphaFill is cited instead); Rossmann/P-loop pairs flagged; degeneracy framing adopted.

## References

All DOIs were Crossref-checked in LITERATURE.md.

- Altenhoff AM, Studer RA, Robinson-Rechavi M, Dessimoz C (2012) *PLoS Comput Biol* 8:e1002514. doi:10.1371/journal.pcbi.1002514
- Alva V, Söding J, Lupas AN (2015) *eLife* 4:e09410. doi:10.7554/eLife.09410
- Barelier S, Sterling T, O'Meara MJ, Shoichet BK (2015) *ACS Chem Biol* 10:2772–2784. doi:10.1021/acschembio.5b00683
- Buller AR, Townsend CA (2013) *PNAS*. doi:10.1073/pnas.1221050110
- Capra JA, Singh M (2007) *Bioinformatics* 23:1875–1882. doi:10.1093/bioinformatics/btm270
- Chen X, Zhang J (2012) *PLoS Comput Biol* 8:e1002784. doi:10.1371/journal.pcbi.1002784
- Cheng H, Kim BH, Grishin NV (2008) *J Mol Biol*. doi:10.1016/j.jmb.2007.12.076
- Chothia C, Lesk AM (1986) *EMBO J* 5:823–826. doi:10.1002/j.1460-2075.1986.tb04288.x
- Comajuncosa-Creus A, Jorba G, Barril X, Aloy P (2024) *Nat Commun* 15:7917. doi:10.1038/s41467-024-52146-3
- Doolittle RF (1994) *Trends Biochem Sci* 19:15–18. doi:10.1016/0968-0004(94)90167-8
- Ehrt C, Brinkjost T, Koch O (2018) *PLoS Comput Biol* 14:e1006483. doi:10.1371/journal.pcbi.1006483
- Gao M, Skolnick J (2013) *PLoS Comput Biol* 9:e1003302. doi:10.1371/journal.pcbi.1003302
- Gherardini PF, Wass MN, Helmer-Citterich M, Sternberg MJE (2007) *J Mol Biol* 372:817–845. doi:10.1016/j.jmb.2007.06.017
- Govindaraj RG, Brylinski M (2018) *BMC Bioinformatics*. doi:10.1186/s12859-018-2109-2
- Hekkelman ML, de Vries I, Joosten RP, Perrakis A (2023) *Nat Methods* 20:205–213. doi:10.1038/s41592-022-01685-y
- Illergård K, Ardell DH, Elofsson A (2009) *Proteins*. doi:10.1002/prot.22458
- Kahraman A, Morris RJ, Laskowski RA, Thornton JM (2007) *J Mol Biol* 368:283–301. doi:10.1016/j.jmb.2007.01.086
- Khersonsky O, Tawfik DS (2010) *Annu Rev Biochem* 79:471–505. doi:10.1146/annurev-biochem-030409-143718
- Laurino P et al. (2016) *PLoS Biol*. doi:10.1371/journal.pbio.1002396
- Longo LM et al. (2020) *eLife* 9:e64415. doi:10.7554/eLife.64415
- Lupas AN, Ponting CP, Russell RB (2001) *J Struct Biol* 134:191–203. doi:10.1006/jsbi.2001.4393
- Medvedev KE, Kinch LN, Schaeffer RD, Grishin NV (2019) *PLoS Comput Biol* 15:e1007569. doi:10.1371/journal.pcbi.1007569
- Nehrt NL, Clark WT, Radivojac P, Hahn MW (2011) *PLoS Comput Biol* 7:e1002073. doi:10.1371/journal.pcbi.1002073
- Omelchenko MV, Galperin MY, Wolf YI, Koonin EV (2010) *Biol Direct* 5:31. doi:10.1186/1745-6150-5-31
- Panchenko AR, Kondrashov F, Bryant S (2004) *Protein Sci* 13:884–892. doi:10.1110/ps.03465504
- Ribeiro AJM et al. (2020) *J Biol Chem*. doi:10.1074/jbc.REV119.006289
- Riziotis IG, Kafas JC, Ong G, Borkakoti N, Ribeiro AJM, Thornton JM (2024) *FEBS J* 292:537–555. doi:10.1111/febs.17332
- Rost B (2002) *J Mol Biol* 318:595–608. doi:10.1016/S0022-2836(02)00016-5
- Skolnick J, Gao M (2013) *PNAS* 110:9344–9349. doi:10.1073/pnas.1300011110
- Stamboulian M, Guerrero RF, Hahn MW, Radivojac P (2020) *Bioinformatics* 36:i219–i226. doi:10.1093/bioinformatics/btaa468
- Stayton CT (2015) *Evolution* 69:2140–2153. doi:10.1111/evo.12729
- Tian W, Skolnick J (2003) *J Mol Biol* 333:863–882. doi:10.1016/j.jmb.2003.08.057
- Todd AE, Orengo CA, Thornton JM (2001) *J Mol Biol* 307:1113–1143. doi:10.1006/jmbi.2001.4513
- Zillmer H, Walther D (2025) *PLoS Comput Biol* 21:e1013298. doi:10.1371/journal.pcbi.1013298
