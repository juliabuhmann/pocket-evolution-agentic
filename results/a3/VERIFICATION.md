# A3 independent verification (E3 + catalogue)

Verifier: independent agent, 2026-10-28. Re-implemented from PREREG E3 / A.3 / A.11 and data tables only; no code in
scripts/a3/ was read or imported (classifier: scripts/orthology/classify.py; A.6 recheck *results* read from
data/large/a3/foldseek_recheck.parquet, not re-run). Scripts + logs: results/a3/verification/ (v1–v6, vlib); large
intermediates in data/large/a3_verification/ (gitignored). Bootstrap and permutation p were not fully re-run (see below).

## Verdict: headline numbers CONFIRMED; interpretation needs the ribosome caveat stated more strongly

| quantity | A3 claim | verifier |
|---|---|---|
| exp-label sites / cross-protein pairs (unordered, i<j) | 8,743 / 38,210,448 | 8,743 / 38,210,448 (5,205 same-protein pairs dropped) |
| unrelated after recheck | 34,685,908 | 34,685,908 (annotation 34,686,015; high-cell recheck 15,545 → 15,519 + 25 SFU + 1 RH) |
| exposed (cos ≥ τ 0.7826) / exposed & share ≥1 class | 15,519 / 12,288 | 15,519 / 12,288 |
| expected (stratum / crude) | 3,253 / 2,746 | 3,252.5 / 2,745.6 |
| MH OR / crude OR, primary | 15.49 / 17.73 | 15.49 / 17.73 |
| τ99 / τ99.99 MH OR | 4.30 / 31.33 | 4.30 / 31.33 (τ99 exposed 345,885 vs 345,884: float tie) |
| specific classes (no 'other') | 31.80, obs 11,364, exp 1,987 | 31.80, 11,364, 1,987.2 |
| small-molecule outcome, full universe | 3.17 (crude 2.38) | 3.17 (2.38) |
| small-molecule universe (pairs / exp / same / MH) | 9,688,074 / 2,232 / 976 / 6.84 | identical; 6.84 (crude 7.13) |
| size-only, \|ΔlogV\| ≤ 0 | 1.02 (54,963 exposed) | 1.02 (54,963) |
| size-only, count-matched | 1.01 | 1.01 (random tie-break: 2,808 vs 2,805 same) |
| shuffled labels | 0.93 [0.80–1.09] | global shuffles seeds 0–4: 1.01, 0.96, 1.06, 1.14, 0.82 |
| cluster-bootstrap CI (primary) | 9.74–24.45 (1,000) | 9.47–22.76 (200 reps, seed 0; my cluster def.) |

Stratum definition matters slightly: quintile/tertile cut points over all 1.78 M atlas sites reproduce A3 exactly;
ranks within the 8,743 exp sites give MH 15.28 (expected 3,263). PREREG A.3 does not say which population; fine either way.
Shuffled control is noisy at the single-seed level (0.82–1.14 across 5 seeds) — A3's one-seed CI is consistent.

## Integrity checks (all passed)
- Double counting: pairs enumerated i<j, no (a,b)/(b,a) reversals among 11,368 catalogue rows (11,364 unique site
  pairs; 4 pairs share 2 classes → the "site pairs" column in the catalogue table sums rows, not pairs).
- Same protein: 0 in universe and catalogue. Same family: catalogue protein pairs share 0 Ancestra root families and
  0 PANTHER / Pfam / Pfam clan / SUPFAM / Gene3D / ECOD-H / COG labels; 0 with Foldseek E < 1e-3 or TM ≥ 0.5; all rechecked.
- Generic-ion leakage: generic classes (generic_ion, metal:K/Na/unknown) and generic=1 rows absent from label sets;
  my sets from site_ligands (exp tier, generic 0) equal site_labels.lig_classes_exp for all 8,743 sites; catalogue has
  no 'other' or generic classes; every catalogue class is present on both sides (11,368/11,368).
- Homology-transferred labels in experimental tier: all 3,846 UniProt exp-tier rows carry ECO:0000269/0007744 on the
  matching ChEBI feature (0 with only ECO:0000250/255/305); BioLiP rows are mapped to the accession by SIFTS (same entry).

## Hand check of catalogue pairs (raw BioLiP / SIFTS / UniProt rows)
- 20 random rows (seed 0): **20/20 are nucleic_acid and 19/20 are ribosomal-protein pairs** (1 U3 snoRNP protein).
  40/40 sides have a BioLiP rna/dna row for that accession whose binding residues overlap the site (median ~0.7).
  All pairs: Foldseek E 23–421, TM ≤ 0.21 → no detectable homology.
- 10 random small-molecule rows: 20/20 sides supported (2 only after SIFTS/mature-numbering offset: Q2G1P3 FAD via
  9iqi; Q14126 Ca via 5erd). Pairs are plausibly unrelated folds (globin vs cyt c1 / CcP / P450 / GAF kinase; actin
  vs RadD / SWI-SNF ATPase). Ligand labels correct.

## Ribosomal / nucleic-acid dominance (main caveat)
- 10,374 of 12,288 shared-ligand high pairs share *only* nucleic_acid; 10,304 of the 10,378 nucleic_acid pairs involve
  a ribosomal protein (8,677 both sides ribosomal; name match "ribosom"). Labels are BioLiP rna (1,063 rows) / dna (128).
- They come from 551 proteins in 140 Ancestra families; effective number (inverse Simpson) = 191 proteins,
  **42.6 families** (698 effective family pairs). Only 886/10,378 pairs co-occur in one PDB entry (most are cross-species
  ribosomes), so it is not literal same-complex double counting, but it is one biological system.
- Excluding ribosomal proteins from the universe: MH OR **3.22** (exposed 4,313, same 1,943, expected 879).
  Outcome "share a non-nucleic_acid class" in the full universe: MH 1.10 (crude 0.88) — i.e. outside nucleic acid
  the full-universe signal disappears unless the universe is restricted to small-molecule-labelled sites (6.84).
- Small-molecule catalogue (978 rows): 581 proteins, 178 families, effective 29.5 families — also concentrated
  (heme and FeS ≈ 50 % of rows).

## Not verified / limits
- Permutation p-values (1,000 within-cell) and the full 1,000-rep bootstrap were not re-run; per-class ORs, calibration,
  controls, IO tier, and the inferred-label sensitivity were not re-implemented.
- A.6 recheck taken as given (parquet); its low sensitivity (8 % on annotation remote homologs) is A3's own caveat.

## Recommendations
1. Report "primary OR 15.5 rests on ribosomal-protein pairs (10,304 of 12,288 shared pairs, 84 %); non-ribosomal OR 3.2" next to the headline.
2. Report effective-family counts (≈ 43 nucleic acid, ≈ 30 small molecule) rather than 3,295 / 430 events alone.
3. State which population defines the volume/burrow quantiles (all atlas sites).
