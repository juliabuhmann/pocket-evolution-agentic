# A1 — Do pockets descend by orthology? (Q1, PREREG H1)

Status: first pass, 2026-10-28. Numbers come from the scripts listed below and have not been checked independently.
Nothing is committed.

Pipeline (rerun in this order with `.venv/bin/python`):
`scripts/a1/build_pairs.py` → `scripts/a1/run_a1.py` (≈ 28 min, 30 processes) → `scripts/a1/fragment_ceiling.py` →
`scripts/a1/analyze_a1.py`. Toy tests: `scripts/a1/tests/test_a1_core.py` (6/6 pass: known N-terminal offset,
internal insertion/deletion, gap dropping, shift, Jaccard rule, end-to-end site recovery).

## Method (as implemented)
- Alignment: parasail global NW, BLOSUM62, gap open 10 / extend 1, on AFDB v6 sequences (model numbering; 0 site
  residues were beyond the sequence end). Identity is identical aligned positions divided by the shorter length.
- Each site's lining residues are mapped A→B; residues that fall in gaps are dropped. The Jaccard of the mapped set
  is then computed against each B site. A site is **site-equivalent** if its best Jaccard is ≥ SITE_EQUIV_JACCARD = 0.3.
  Every pair is queried in both directions. Unit = query site.
- Pair sets (`pair_set_sizes.tsv`). Seed 0 is used for all sampling. The available set was subsampled uniformly to a
  compute cap where it was larger:

| set | definition | units available | used |
|---|---|---|---|
| orth11 | Ancestra 1:1, ≤ 1 pair per (HOG, species pair), highest bits (PREREG A.4) | 830,556 | 250,000 |
| oma_orth | same OMA group, different species (A.10 branch) | 209,184 | 150,000 |
| orth_all | Ancestra 1:1+1:m+m:m, same unit rule | 1,476,016 | 120,000 |
| para | between-species paralogs from the item-9 sampler, same species pairs as orth11, ≤ 1 per (root family, species pair) | 175,530 | 175,530 |
| unrel | orth11 subsample with B replaced by a same-species, ±5 %-length, different-family protein | 49,999 | 49,999 |

  The site queries were 2.06 M (orth11), 1.26 M (oma_orth), 1.42 M (para) and 0.21 M (unrel).
- CIs are 95 % cluster bootstraps over the query protein's Ancestra root family (1,000 resamples, seed 0). PREREG
  names the pocket-domain CATH superfamily as the first-choice cluster. I used the root family for every site to keep
  this pass simple. CMH p-values treat sites as independent, so they are anti-conservative. The bootstrap CI is the
  uncertainty to rely on.

## Controls and ceiling (`overview_controls.tsv`, `ceiling.tsv`, `fragment_ceiling.tsv`)
| quantity | rate [95 % CI] |
|---|---|
| orth11, all identities | 0.375 [0.368, 0.382] |
| oma_orth | 0.435 [0.427, 0.441] |
| orth_all | 0.351 [0.343, 0.358] |
| para (between-species) | 0.116 [0.107, 0.126] |
| shift ±20 aa (either offset hits), orth11 | 0.0063 [0.0057, 0.0069] (+20: 0.0032, −20: 0.0032) |
| unrelated, length-matched (floor) | 0.0028 [0.0025, 0.0031] |
| **ceiling**: orth11 with identity ≥ 0.95 | **0.642** [0.633, 0.651] (n = 60,979 sites) |
| ceiling: human overlapping-fragment pocket re-detection (209 proteins, pockets inside the partner window ±50 aa) | 0.546 (13,019 / 23,856) |

Chance equivalence is below 1 %. Even with near-identical sequences only about 64 % of sites are re-found. That
limit comes from pocket detection (BURROW pocket calls on independent models), not from evolution: the same sequence
modelled in a different fragment window re-detects only 55 % of pockets.

## H1 — orthologs vs between-species paralogs at matched identity (`h1_cmh.tsv`, `h1_bins_*.tsv`)
| comparison | MH OR [family bootstrap 95 % CI] | CMH χ² (p) | identity-standardised rate difference [CI] |
|---|---|---|---|
| **H1 primary**: Ancestra 1:1 vs paralogs (9 bins) | **2.57 [2.35, 2.81]** | 87,483 (p < 1e-300) | +0.129 [0.120, 0.138] |
| H1 with OMA-group orthologs (A.10) | 3.29 [2.99, 3.59] | 116,632 (p < 1e-300) | +0.186 [0.177, 0.195] |
| Ancestra all ortholog types vs paralogs | 2.47 [2.26, 2.69] | 62,648 | +0.121 [0.112, 0.129] |
| *post hoc*: 1:1 vs paralogs, length ratio ≥ 0.8 | 1.26 [1.19, 1.33] | 2,806 | +0.048 [0.038, 0.057] |
| *post hoc*: 1:1 vs paralogs, strata = identity bin × length-ratio bin (0.2) | 1.41 [1.32, 1.49] | 9,803 | +0.057 [0.051, 0.063] |
| *post hoc*: OMA vs paralogs, length ratio ≥ 0.8 | 1.38 [1.30, 1.46] | 4,933 | +0.084 [0.074, 0.093] |

The pre-registered H1 holds: one-to-one orthologs keep their sites more often than between-species paralogs of the
same species pairs at matched identity. Every bootstrap replicate gave OR > 1.

**The size of the effect is mostly a length / architecture confound.** I added this analysis after seeing the bin
table, so it is not pre-registered. High-identity paralogs have a median length ratio of 0.40–0.53, which points to
shared domains inside different architectures. Sites outside the shared region cannot be equivalent, so the paralog
rate falls in the 0.8–1.0 identity bins. When both proteins have similar length, ortholog and paralog curves overlap
from 30 % identity upward (see the table and the right panel of Figure 1). A small ortholog excess remains only below
30 % identity (0.200 vs 0.130 in the 0.2–0.3 bin). This should go to DEVIATIONS.md as a post-hoc sensitivity analysis.

Site-equivalence rate by identity bin, all pairs [CI] (n sites). Bins 0.0–0.1 are empty.

| identity | Ancestra 1:1 | OMA-group | paralogs |
|---|---|---|---|
| 0.1–0.2 | 0.049 [0.042, 0.057] (12,767) | 0.110 [0.082, 0.135] (803) | 0.019 [0.015, 0.023] (65,138) |
| 0.2–0.3 | 0.174 [0.168, 0.180] (432,538) | 0.238 [0.231, 0.245] | 0.080 [0.072, 0.088] (750,012) |
| 0.3–0.4 | 0.313 [0.307, 0.319] | 0.364 [0.357, 0.370] | 0.127 [0.115, 0.140] |
| 0.4–0.5 | 0.412 [0.405, 0.419] | 0.450 [0.443, 0.457] | 0.213 [0.189, 0.237] |
| 0.5–0.6 | 0.478 [0.469, 0.485] | 0.507 [0.498, 0.516] | 0.337 [0.306, 0.363] |
| 0.6–0.7 | 0.519 [0.510, 0.527] | 0.550 [0.539, 0.561] | 0.433 [0.403, 0.458] |
| 0.7–0.8 | 0.545 [0.535, 0.554] | 0.570 [0.559, 0.580] | 0.448 [0.404, 0.486] (8,700) |
| 0.8–0.9 | 0.573 [0.565, 0.581] | 0.587 [0.576, 0.597] | 0.348 [0.305, 0.391] (4,055) |
| 0.9–1.0 | 0.622 [0.612, 0.630] | 0.629 [0.618, 0.640] | 0.293 [0.250, 0.336] (2,663) |

The same table restricted to length ratio ≥ 0.8 (`rate_by_identity_bin_lenratio.tsv`):

| identity | Ancestra 1:1 | paralogs |
|---|---|---|
| 0.2–0.3 | 0.200 [0.193, 0.207] | 0.130 [0.119, 0.143] |
| 0.3–0.4 | 0.356 [0.349, 0.362] | 0.335 [0.318, 0.352] |
| 0.5–0.6 | 0.500 [0.492, 0.508] | 0.497 [0.479, 0.514] |
| 0.7–0.8 | 0.566 [0.557, 0.574] | 0.577 [0.542, 0.601] |
| 0.9–1.0 | 0.643 [0.634, 0.651] | 0.602 [0.538, 0.657] (653) |

Ceiling-normalised rates are each raw rate divided by 0.642. For example, orth11 overall is 0.58 and paralogs are
0.18. The per-bin and per-rank values are in the `rate_ceiling_norm` column.

![conservation vs identity](fig1_conservation_vs_identity.png)

## Divergence (rank at which the species pair split; `rate_by_lca_rank.tsv`, `h1_cmh_by_lca_rank.tsv`)
| split rank | orth11 rate (median id) | paralog rate (median id) | MH OR within rank [boot CI] |
|---|---|---|---|
| species | 0.529 (0.73) | 0.165 (0.30) | 2.21 [1.68, 3.02] |
| genus | 0.537 (0.86) | 0.206 (0.34) | 1.80 [1.69, 1.91] |
| family | 0.395 (0.50) | 0.135 (0.30) | 2.20 [1.98, 2.45] |
| order | 0.509 (0.66) | 0.223 (0.34) | 1.61 [1.51, 1.71] |
| class | 0.411 (0.46) | 0.171 (0.30) | 1.81 [1.68, 1.95] |
| phylum | 0.327 (0.35) | 0.103 (0.28) | 2.84 [2.54, 3.16] |
| kingdom | 0.307 (0.34) | 0.094 (0.28) | 3.12 [2.75, 3.54] |
| domain | 0.307 (0.33) | 0.092 (0.28) | 3.35 [2.71, 4.24] |

Ortholog site retention declines with divergence: 0.54 at genus, 0.31 at kingdom/domain, or 0.84 → 0.48 of the
ceiling. The ranks are not monotone in identity because the 46 species are sampled unevenly: median identity at the "family" rank
is only 0.50, against 0.66 at "order". Identity explains most of the trend. Even across domains (bacteria vs eukaryotes or
archaea), about 31 % of sites remain at the alignment-equivalent position. These rank-level ORs are not
length-adjusted.

![conservation vs LCA rank](fig2_conservation_vs_lca_rank.png)

## How much pocket shape is retained (`matched_cosine.tsv`, `cosine_null.tsv`)
- Null: the cosine between a site and a random site of an unrelated, length-matched protein has median 0.120,
  q95 0.492 and q99 0.630 (n = 205,136). A random non-matched site in the same ortholog has median 0.261.
- Equivalent sites in 1:1 orthologs: median matched cosine **0.704** (IQR 0.542–0.826). 80.5 % exceed the null q95
  and 62.9 % exceed the null q99. The matched site is B's most similar site by fingerprint in 82.0 % of cases,
  against 26.0 % expected by chance. OMA orthologs give nearly the same values (0.703, 81.7 % rank 1). Paralogs are
  lower: 0.599, 66.6 % > q95, 72.0 % rank 1.
- Matched cosine rises with identity: 0.515 at 10–20 %, 0.621 at 30–40 %, 0.717 at 50–60 % and 0.841 at 90–100 %.
  It falls with divergence: 0.805 at genus, 0.709 at class and 0.650–0.659 at phylum, kingdom and domain. Even
  ≥ 90 %-identical orthologs reach only 0.84, which is a fingerprint-noise ceiling analogous to the detection ceiling.

![matched cosine vs null](fig3_matched_cosine_vs_null.png)

## Functional sites (`functional_sites.tsv`, `functional_sites_cmh.tsv`; query sites in 1:1 orthologs)
| label | n sites | equivalence rate [CI] |
|---|---|---|
| experimental ligand label | 20,022 | 0.594 [0.577, 0.611] |
| inferred-only label (circular; sensitivity only) | 89,588 | 0.650 [0.633, 0.664] |
| unlabelled | 1,948,795 | 0.360 [0.354, 0.366] |

Experimental vs unlabelled, CMH across identity bins: MH OR 2.17 [2.03, 2.32], standardised difference +0.19
[0.17, 0.21]. Ligand-bound pockets are conserved much more often than the average pocket call. Part of the
unlabelled set is probably shallow, non-functional pockets that are detected inconsistently. Labelled proteins come
mostly from model organisms, and the analysis is not adjusted for pocket size or burrow_score.

## Caveats
- Proteins are length-capped and domain-shuffled, so global alignment can misplace domains in multi-domain pairs. A
  local or domain-wise alignment sensitivity was not run.
- Jaccard counts mapped residues only. Gapped residues are dropped, which is lenient for indel-rich pairs. The share
  of sites with no mapped residue is 1.2 % for orth11 and 5.0 % for paralogs.
- The paralog unit picks one random pair per (root family, species pair) because paralog pairs have no Ancestra
  score. 1,493 paralog pairs that share an OMA group were excluded from the OMA comparison only.
- Site age (A1 last bullet) is cut, as PREREG A.12 specifies.
