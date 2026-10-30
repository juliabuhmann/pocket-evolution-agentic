# A2X - NN-view stratification (EXPLORATORY, not pre-registered)

Status: exploratory extension of A2, first attempt, not independently verified; no CIs (raw per-query-site shares). Code: scripts/a2x/. Input: data/large/a2/fallback/nn_pairs.npz (A2 top-1/top-10 + classes, fallback mode). Classes as in A2 (same_fold_unclear shown only in tables/*.tsv). strict_hom = ortholog + paralog(2) + remote_homolog. tau = 0.7826. Figures: a2x_fig1_cosine_taxonomy.png, a2x_fig2_species_properties.png.

**1. Top-1 composition vs neighbour cosine**
| cos bin | n | ortholog | paralog_same_species | paralog_between_species | remote_homolog | unrelated | undetermined | strict_hom |
|---|---|---|---|---|---|---|---|---|
| <0.7 | 3,512 | 0.010 | 0.022 | 0.017 | 0.058 | 0.758 | 0.131 | 0.107 |
| 0.7-0.75 | 19,073 | 0.018 | 0.011 | 0.021 | 0.037 | 0.725 | 0.181 | 0.086 |
| 0.75-0.783 | 71,760 | 0.025 | 0.012 | 0.022 | 0.037 | 0.710 | 0.184 | 0.097 |
| 0.783-0.85 | 658,896 | 0.051 | 0.024 | 0.036 | 0.044 | 0.669 | 0.166 | 0.155 |
| 0.85-0.9 | 525,810 | 0.151 | 0.071 | 0.085 | 0.049 | 0.499 | 0.137 | 0.357 |
| >=0.9 | 502,349 | 0.324 | 0.143 | 0.133 | 0.029 | 0.263 | 0.104 | 0.628 |

**2. By taxonomic relation of the top-1 partner** (NCBI taxdump; same species = same taxid)
| relation | n | ortholog | paralog_same_species | paralog_between_species | remote_homolog | unrelated | undetermined | strict_hom |
|---|---|---|---|---|---|---|---|---|
| same species | 180,166 | 0.000 | 0.699 | 0.000 | 0.027 | 0.203 | 0.068 | 0.726 |
| same kingdom, other species | 632,573 | 0.382 | 0.000 | 0.152 | 0.034 | 0.326 | 0.102 | 0.569 |
| cross-kingdom (same domain) | 740,102 | 0.039 | 0.000 | 0.044 | 0.051 | 0.663 | 0.194 | 0.134 |
| cross-domain | 228,559 | 0.031 | 0.000 | 0.036 | 0.041 | 0.741 | 0.135 | 0.108 |

Other-species-only (first top-10 partner with a different taxid; same queries, n=1,775,393 of 1,781,400):
| set | n | ortholog | paralog_same_species | paralog_between_species | remote_homolog | unrelated | undetermined | strict_hom |
|---|---|---|---|---|---|---|---|---|
| top-1 (same queries) | 1,775,393 | 0.157 | 0.068 | 0.077 | 0.041 | 0.508 | 0.141 | 0.343 |
| first other-species partner in top-10 | 1,775,393 | 0.169 | 0.000 | 0.095 | 0.043 | 0.536 | 0.149 | 0.307 |

| relation (other-sp) | n | ortholog | paralog_same_species | paralog_between_species | remote_homolog | unrelated | undetermined | strict_hom |
|---|---|---|---|---|---|---|---|---|
| cross-domain | 244,808 | 0.031 | 0.000 | 0.036 | 0.041 | 0.740 | 0.136 | 0.108 |
| cross-kingdom (same domain) | 821,264 | 0.039 | 0.000 | 0.044 | 0.052 | 0.663 | 0.193 | 0.134 |
| same kingdom, other species | 709,321 | 0.367 | 0.000 | 0.174 | 0.035 | 0.319 | 0.101 | 0.576 |

**3. By query proteome** (46 species; top 4/bottom 3 by strict_hom, outliers |z|>2 flagged; full: a2x_3_species.tsv)
| species | n | ortholog | paralog_same_species | remote_homolog | unrelated | strict_hom | frac_partner_same_species |
|---|---|---|---|---|---|---|---|
| Shigella dysenteriae Sd197 * | 13,794 | 0.421 | 0.062 | 0.022 | 0.385 | 0.539 | 0.066 |
| Mus musculus * | 82,321 | 0.304 | 0.078 | 0.033 | 0.393 | 0.525 | 0.102 |
| Escherichia coli K-12 * | 16,105 | 0.415 | 0.018 | 0.027 | 0.430 | 0.504 | 0.026 |
| Rattus norvegicus * | 81,261 | 0.303 | 0.055 | 0.029 | 0.368 | 0.497 | 0.080 |
| Staphylococcus aureus subsp. a | 8,685 | 0.084 | 0.014 | 0.038 | 0.658 | 0.188 | 0.022 |
| Nocardia brasiliensis ATCC 700 | 30,387 | 0.063 | 0.025 | 0.051 | 0.671 | 0.186 | 0.065 |
| Methanocaldococcus jannaschii  | 4,864 | 0.056 | 0.015 | 0.074 | 0.683 | 0.177 | 0.027 |

**4. By site property** (top-1 composition)
| burrow | n | ortholog | paralog_same_species | paralog_between_species | remote_homolog | unrelated | undetermined | strict_hom |
|---|---|---|---|---|---|---|---|---|
| T1(low) | 593,800 | 0.093 | 0.049 | 0.048 | 0.037 | 0.586 | 0.180 | 0.226 |
| T2 | 593,800 | 0.141 | 0.070 | 0.064 | 0.039 | 0.531 | 0.148 | 0.314 |
| T3(high) | 593,800 | 0.235 | 0.094 | 0.119 | 0.047 | 0.403 | 0.094 | 0.495 |
| volume | n | ortholog | paralog_same_species | paralog_between_species | remote_homolog | unrelated | undetermined | strict_hom |
|---|---|---|---|---|---|---|---|---|
| Q1 | 358,540 | 0.122 | 0.062 | 0.063 | 0.033 | 0.500 | 0.210 | 0.280 |
| Q2 | 354,361 | 0.147 | 0.071 | 0.078 | 0.036 | 0.518 | 0.143 | 0.332 |
| Q3 | 359,035 | 0.169 | 0.079 | 0.083 | 0.038 | 0.500 | 0.123 | 0.370 |
| Q4 | 353,980 | 0.176 | 0.077 | 0.083 | 0.043 | 0.498 | 0.115 | 0.379 |
| Q5 | 355,484 | 0.168 | 0.063 | 0.078 | 0.054 | 0.518 | 0.113 | 0.363 |
| pLDDT | n | ortholog | paralog_same_species | paralog_between_species | remote_homolog | unrelated | undetermined | strict_hom |
|---|---|---|---|---|---|---|---|---|
| T1(low) | 593,800 | 0.087 | 0.051 | 0.049 | 0.042 | 0.571 | 0.193 | 0.229 |
| T2 | 593,802 | 0.162 | 0.076 | 0.083 | 0.043 | 0.501 | 0.127 | 0.364 |
| T3(high) | 593,798 | 0.219 | 0.085 | 0.099 | 0.037 | 0.448 | 0.103 | 0.441 |
| ligand | n | ortholog | paralog_same_species | paralog_between_species | remote_homolog | unrelated | undetermined | strict_hom |
|---|---|---|---|---|---|---|---|---|
| exp. ligand label | 8,743 | 0.461 | 0.039 | 0.156 | 0.037 | 0.264 | 0.035 | 0.693 |
| no exp. label | 1,772,657 | 0.155 | 0.071 | 0.077 | 0.041 | 0.508 | 0.141 | 0.343 |

**Findings (exploratory; descriptive, no causal claim)**
1. Homologous share rises with cosine but is flat below tau: strict_hom 0.11/0.09/0.10 for cos<0.783, then 0.16, 0.36, 0.63; even at cos>=0.9, 0.26 of top-1 partners are classified unrelated.
2. Taxonomic relation matters more than cosine bin (homologous share keeps falling from cross-kingdom to cross-domain): strict_hom 0.73 (same species), 0.57 (same kingdom), 0.13 (cross-kingdom), 0.11 (cross-domain); the same-species > same-kingdom >> cross-kingdom ordering holds within every cosine bin (fig 1c), so it is not only a cosine effect. Other-species-only partners: strict_hom 0.31 vs 0.34 for top-1 of the same queries (paralog_same_species removed, ortholog 0.17).
3. Proteomes: strict_hom ranges 0.18-0.54; high end = Enterobacteriaceae/rodents (many close relatives in the set -> orthologs); plants and kinetoplastids have inflated same-species paralogs (soybean 0.21, T. cruzi 0.24); * = |z|>2.
4. Site properties: burrow tertile T1->T3 strict_hom 0.23->0.49; pLDDT 0.23->0.44; volume quintile Q1->Q5 0.28->0.36 (non-monotone); exp. ligand label 0.69 vs 0.34 (n=8,743); mean top-1 cosine differs little between strata (0.86-0.89), so this is not just cosine.
5. Caveats: classes come from annotation layers (A2 fallback) so unrelated is inflated where annotation is sparse (undetermined falls with pLDDT/burrow/label); strata are correlated with each other and with taxon; same-species = same taxid (strains count as different species); protists have no NCBI kingdom rank and are grouped by domain.
