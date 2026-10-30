# A4 AF3 co-folding deep dives: summary (2026-10-29)

Status: first pass. The numbers come from the scripts listed below. Nobody has checked them independently, and
nobody has looked at the poses by eye beyond the automated PDB comparison.

## What was run
12 jobs (PREREG cap ≤ 12) = 3 cases × 2 proteins × {shared ligand, decoy}. Each job used 2 seeds × 5 diffusion samples.
The primary model is AF3's top-ranked model across all 10 samples. AF3 v3.0.4 ran on Quadro RTX 6000 GPUs 0–3,
using the settings in docs/AF3.md. A 13th process start, a duplicate of `a4_plp_o15382_decoy_vib` caused by a
scheduler hand-off, was killed before it finished inference, and its partial output was deleted. It is not counted.

| case | proteins (BURROW site) | shared | decoy | why this decoy |
|---|---|---|---|---|
| PLP | BCAT2 O15382 (S1), cysM P9WP53 (S1) | PLP (16 heavy atoms) | VIB thiamine (18 heavy atoms) | B-vitamin cofactor with a similar size and an aromatic heterocycle, from a different chemical class (no phosphate, not a pyridoxal). AMP (23) is larger, and FMN is much larger. |
| Zn | HAGH Q16775 (S1), end P9WQ13 (S1) | 2 / 3 × ZN (UniProt: "Binds 2 Zn(2+)" / "Binds 3 Zn(2+)") | same number of MG | Mg²⁺ ionic radius is close to Zn²⁺. No non-metal of comparable size exists, as the brief notes. |
| lipid | PLEKHA8 Q96JA3 (S1), SPHK1 Q9NYA1 (S2) | SQS D-erythro-sphingosine (21 heavy atoms; the SPHK1 ligand in PDB 3VZB, and the sphingoid base of the GlcCer annotated for PLEKHA8) | GSH glutathione (20 heavy atoms) | polar tripeptide (different class) of near-identical size |

Sequences: the AFDB v6 full-length sequence, which make_input.py checks against the proteome FASTA. Site residue numbers are in the same numbering.
MSAs: the human proteins used the shared AF3 cache, with an exact sequence match on the accession file (4 templates each).
The *M. tuberculosis* proteins used the ColabFold MMseqs2 server (`env` mode) with an unpaired MSA only and **no templates**
(P9WP53: 20,866 seqs; P9WQ13: 9,811 seqs; `data/af3_msas/*.a3m.meta.json`). Because of this, the MSA source differs between the two sides of each case.

## Per-job results (top-ranked model; PREREG: placed = frac_in_site ≥ 0.5 AND (ligand ipTM ≥ 0.5 OR ligand pLDDT ≥ 70); contacts ≤ 4.5 Å heavy atom)

| job | ligand | MSA | ranking | lig ipTM | lig pLDDT | contacts in site | frac in site | placed | samples placed (of 10) |
|---|---|---|---|---|---|---|---|---|---|
| BCAT2 | PLP (shared) | cache | 1.01 | 0.98 | 97.0 | 16/18 | 0.89 | PASS | 10 |
| BCAT2 | VIB (decoy) | cache | 0.85 | 0.78 | 66.7 | 2/9 | 0.22 | fail | 2 |
| cysM | PLP (shared) | colabfold | 0.96 | 0.97 | 93.2 | 7/16 | 0.44 | **fail** | 0 |
| cysM | VIB (decoy) | colabfold | 0.65 | 0.60 | 45.6 | 12/15 | 0.80 | PASS (via ipTM) | 10 |
| HAGH | 2 ZN (shared) | cache | 1.01 | 0.98 | 98.3 | 7/8 | 0.88 | PASS | 10 |
| HAGH | 2 MG (decoy) | cache | 1.00 | 0.97 | 96.4 | 7/8 | 0.88 | PASS | 10 |
| end | 3 ZN (shared) | colabfold | 0.97 | 0.98 | 98.7 | 10/10 | 1.00 | PASS | 10 |
| end | 3 MG (decoy) | colabfold | 0.95 | 0.96 | 93.0 | 10/10 | 1.00 | PASS | 10 |
| PLEKHA8 | SQS (shared) | cache | 0.91 | 0.85 | 68.1 | 14/18 | 0.78 | PASS | 10 |
| PLEKHA8 | GSH (decoy) | cache | 0.92 | 0.89 | 72.3 | 0/5 | 0.00 | fail | 1 |
| SPHK1 | SQS (shared) | cache | 0.96 | 0.95 | 88.0 | 25/25 | 1.00 | PASS | 10 |
| SPHK1 | GSH (decoy) | cache | 0.82 | 0.79 | 56.6 | 0/13 | 0.00 | fail | 1 |

## Per-case verdicts (PREREG: supportive only if shared placed AND decoy worse on contacts)

- **Lipid (PLEKHA8 / SPHK1): supportive on both proteins.** Sphingosine goes into the BURROW site in all 10
  samples for each protein. GSH goes elsewhere: the PLEKHA8 PH-domain basic patch (res. 40–69) and the SPHK1 ATP site (contacts 22–24, 54–57, 86, 185, 343 match UniProt ATP-binding positions).
- **PLP (BCAT2 / cysM): partial, BCAT2 only.** BCAT2 passes cleanly. cysM fails, but the reason is the *site
  definition*, not AF3. AF3 places PLP in the experimental cofactor pocket (vs PDB 3DWI chain B: ligand RMSD 1.1 Å,
  contact Jaccard 0.89; Schiff-base K51, glycine loop 182–188, S265). The BURROW site P9WP53_S1 lines the adjacent
  substrate cavity (51, 77–82, 129, 151–152, 184–185, 217–220, 300) and covers only 7/18 of the crystal PLP contacts
  (≈0.39), so even the experimental pose would fail the 50 % rule. The thiamine decoy goes into that substrate cavity
  with low confidence (pLDDT 37–46) and passes only through ipTM 0.51–0.60. This exposes a weakness of the "ipTM OR pLDDT" clause.
- **Zn (HAGH / end): not supportive (uninformative).** Zn is placed correctly (vs PDB: every experimental Zn within
  0.1–0.2 Å of an AF3 ion; 1QH3/1QH5 for HAGH, 5ZHZ for end). Mg is placed in the identical positions with the
  same contacts and similar confidence. AF3 fills a His/Asp metal cluster with any divalent cation, so an ion decoy
  cannot separate the classes. The PREREG decoy test is not discriminative for metal sites.

## Comparison with PDB complexes (`af3_pdb_compare.tsv`; superposed on BURROW-site CA atoms; best instance per entry)
| protein | PDB | ligand RMSD / ion distance | contact Jaccard |
|---|---|---|---|
| BCAT2 | 1EKF, 1EKP, 1EKV | PLP 0.93–1.04 Å | 0.89–0.94 |
| cysM | 3DWI / 3DWG / 5I6D | PLP 1.06 / 3.49 / 3.60 Å (site CA RMSD 0.6 / 3.8 / 4.6 Å: different loop conformations) | 0.82–0.89 |
| HAGH | 1QH3, 1QH5 | Zn 0.1–0.2 Å | 1.00 |
| end | 5ZHZ | 3 Zn 0.2 Å | 0.91 |
| SPHK1 | 3VZB | sphingosine 1.32 Å | 0.81 |
| PLEKHA8 | none found in PDBe for Q96JA3 + SQS/GlcCer | – | – |

Caveat: all of these PDB entries predate the AF3 training cutoff (2021-09-30), so a match may reflect memorisation. It is
not independent validation.

## Caveats
- n = 2 seeds; the per-sample placement fraction is given for robustness (`af3_samples.tsv`).
- ranking_score > 1 is possible (AF3 adds a disorder term).
- ipTM for single small ligands is often high even when the ligand is off-site. For example, the PLEKHA8 GSH decoy has ipTM 0.89
  with 0 site contacts. The contact criterion carries the decision.
- The *Mtb* proteins had no templates and used a different MSA source from the human proteins.

## Files / reproduce
`scripts/af3/a4_jobs.tsv` (job table) → `scripts/af3/colabfold_msa.py` (Mtb MSAs) → `scripts/af3/a4_build_inputs.sh`
→ `scripts/af3/stage_env_local.sh` + `run_af3.sh` (GPU) → `scripts/af3/a4_site_residues.py` (pocketcompare env)
→ `scripts/af3/a4_evaluate.py` (af3 env) → `scripts/af3/a4_pdb_compare.py` (pocketcompare env).
Outputs: `af3_results.tsv`, `af3_samples.tsv`, `af3_cases.tsv`, `af3_pdb_compare.tsv`, `site_residues.json`.
Raw AF3 outputs: `data/large/af3_out/a4/` (gitignored). Logs: `logs/af3/a4_*`.
