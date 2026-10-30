# A1 independent verification (2026-10-28)

I re-implemented the analysis from PREREG H1 + A.4, DESIGN A1 and A1_summary.md only. I did not read `scripts/a1/`.
The code and logs are in `results/a1/verification/`: `verify_a1.py` (pairs, alignment, mapping), `analyze.py`
(estimates), `para_theirs.py` (my code run on the A1 agent's paralog units) and `spotcheck.py`. All sampling uses
seed 0, with 8 processes. Method: parasail NW (BLOSUM62, gap open 10, extend 1) on proteome FASTA sequences. Lining
residues are mapped A→B and gapped residues are dropped. Jaccard = |mapped ∩ B| / |mapped ∪ B| against every B site,
with a site equivalent if its best Jaccard ≥ 0.3. Both query directions are used, and the unit is the query site.
Identity = identical aligned positions / shorter length. CIs come from a root-family cluster bootstrap (300 resamples
for rates, 100 for ORs).
Sample: 25,000 Ancestra 1:1 pairs (205k sites) drawn from 830,556 units, which matches the claimed count.
Paralogs: 12,000 pairs (100k sites), one per (root family, species pair). Each pair is in the same root family and
different species, absent from `ortholog_pairs` under any orth_type, and its species pair also occurs among the 1:1
pairs. I sampled proteins uniformly and then drew a random partner, so the sample is weighted toward large families.

## Results vs claims
| quantity | claimed [CI] | verifier [CI] | verdict |
|---|---|---|---|
| orth11 rate | 0.375 [0.368, 0.382] | 0.374 [0.367, 0.382] | OK |
| shift ±20 (either) | 0.0063 [0.0057, 0.0069] | 0.0055 [0.0048, 0.0063] (+20 0.0027, −20 0.0028) | CIs overlap; chance level < 1 % holds |
| ceiling, id ≥ 0.95 | 0.642 [0.633, 0.651] | 0.638 [0.618, 0.658] (n = 6,638) | OK |
| median matched cosine, orth11 | 0.704 (IQR 0.542–0.826) | 0.704 (IQR 0.541–0.825) | OK |
| no mapped residue, orth/para | 1.2 % / 5.0 % | 1.1 % / 5.7 % | OK |
| orth11 by identity bin, 0.1→1.0 | .049 .174 .313 .412 .478 .519 .545 .573 .622 | .046 .175 .310 .411 .476 .518 .546 .579 .627 | OK |
| orth11 by split rank | genus .537, kingdom .307, domain .307 | genus .549, kingdom .308, domain .303 | OK |
| **paralog rate (my sampler)** | 0.116 [0.107, 0.126] | **0.052 [0.045, 0.062]** | **differs** |
| paralog rate (my code on their units, n = 12k pairs) | 0.116 | 0.117 | computation OK |
| **H1 MH OR, 9 bins (my sampler)** | 2.57 [2.35, 2.81] | **5.59 [4.71, 6.62]** | differs, but H1 direction holds |
| H1 MH OR, my orth vs their paralog units | 2.57 | 2.55 | OK |
| **len-ratio ≥ 0.8 MH OR (my sampler)** | 1.26 [1.19, 1.33] | **1.87 [1.73, 2.10]** | **differs** |
| len-ratio ≥ 0.8 MH OR, their paralog units | 1.26 | 1.265 | OK |
| strict Jaccard (unmapped residues kept in union) | not reported | orth 0.367, para 0.048 | gap-dropping changes the rate by < 0.01 |

Length ratio ≥ 0.8, orth vs para by identity bin (my sampler / their units): 0.3–0.4 0.357 vs 0.306 / 0.344;
0.4–0.5 0.438 vs 0.365 / 0.437; 0.5–0.6 0.497 vs 0.471 / 0.501.

## Methodological audit
- Pair handling: no leakage or double counting found. The 1:1 pairs are already unique per (HOG, species pair), and
  each site is queried once per pair it belongs to. Denominators are query sites, and sites with 0 mapped residues
  count as non-equivalent.
- Their paralog table (`data/derived/a1_pairs.parquet`, para): 175,530 units, 0 in `ortholog_pairs`, all in the same
  family, all between species, all species pairs in orth11, and no duplicate units. The set is valid.
- **Main issue: the paralog estimate depends on how pairs are sampled.** Their set enumerates every (family, species
  pair) unit, with median family size 123. My protein-uniform sample has median family size 4,875. Both obey PREREG,
  which does not set the weighting. The paralog rate and the H1 OR change by about 2×. "Orth/para curves overlap from
  30 % identity upward" holds only for their sampler. Under mine, an ortholog excess persists to 50 % identity. The
  summary should state the weighting and mark the length-confound conclusion as sampler-dependent.
- The H1 direction is robust: OR > 1 under both samplers, both for all pairs and for length-matched pairs.

## Spot check (10 random equivalent orth11 sites; `verification/spot.log`)
I judged 9 of 10 plausible: conserved or similar residues at aligned positions. Examples: Q22018_S1 → Q54GN2_S1
(17/20 identical), A0A8M2BC07_S2 → Q8JZX4_S1 (10/10, J = 1.0) and Q8I3J5_S1 (SATGSSGLA motif kept). The 1-based
numbering matches the FASTA letters. One is weak: A0A5K4F1E7_S3 → Q96NY9_S3 (34 % id). Most letters differ, and one
residue falls in a gap. Whether it is a real equivalence is uncertain.

## Status
The ortholog-side numbers, controls, ceiling and cosine are reproduced within the claimed CIs, except that the shift
control is slightly lower with overlapping CIs. The paralog numbers reproduce only with their unit enumeration. They
depend on the sampler, which needs disclosure. Nothing is committed.
