# R2 review: protein evolution (DESIGN v2 §3, A3, §10; PREREG + Addendum A)

Verdict: **mostly fixed.** The all-of "unrelated" rule, the separate same-fold tier, the intra-chain restriction, event
counting and the independent-origin tier answer R1 C1–C2 and C7. Four concrete changes remain (C1–C4). The panel script
is written and has been run once; it has **not** been independently verified.

## Is "unrelated" strict enough?
Yes for sequence- and family-level homology: PANTHER, COG/KOG, Pfam clan and SUPFAM all have to be absent. The weak
spot is **cross-topology ancient homology** now that ECOD is "optional" (Addendum A.12). Two trap pairs show it:
 protein kinase vs ATP-grasp, and PBP type I (Pfam clan CL0144) vs type II (CL0177; clan IDs from memory, verify).
These pairs are in different Pfam clans and different CATH topologies, so only the Foldseek layer can catch them.
**C1 (high).** Make the trap panel (`role=trap` in `results/controls/panel_members.tsv`) a pre-registered QC: report the fraction of trap cross-group pairs labelled "unrelated", per trap. Do **not** patch the rule afterwards to fix the leaks; that would tune against the test. Add the trap leak rate as a second, independent estimate of hidden homology, next to h (A.7). If the leak is above 0, the E3 catalogue must state that pairs from those fold pairs are "possible ancient homology".
**C2 (medium).** Same-fold tier: Addendum A.6 sends pocket-domain TM ≥ 0.5 to same-fold **only in the fallback**. Apply it in the main path too. With A–B all-vs-all, Foldseek E ≥ 1e-3 can coexist with TM ≥ 0.5 (TIM barrels, Rossmann-likes). When a site has no single pocket domain ("multi-domain/none", §2.2), the same-fold test should use **any** contributing domain pair (≥ 20 % of lining residues). With that, the tier definition is right. Keep it out of both "descent" and "analogy", as A.2 already does with its interval.
## Control panel (script output, 46 proteomes; members via EC + Pfam/Gene3D, criteria in code)
Each group lists members and the number of species; PDB is the count of members with a PDB structure.

Positives, all groups present: LysRS class I vs class II: **class I has exactly one member** (*M. jannaschii* lysS, no PDB in atlas; the class I LysRS structure 1IRX is from *P. horikoshii*). Class II has 65 members in 44 species. aaRS class I vs class II overall: 738 vs 735 members, 46/46 species each. Catalase vs KatG: 67 (33 species) vs 11 (9 species). PLP aminotransferase fold I vs fold IV: 271 vs 78. ODC fold III vs fold I: 24 vs 7 (site marked "partial"). SOD Cu/Zn vs Fe/Mn: 72 vs 86 (metal site; report separately).
Negatives: dPGM vs iPGM: 53 vs 38. IPP isomerase type I vs type II: 42 vs 8 (type II has no PDB).
Traps: PK vs PI3K/PI4K: 12,072 vs 322. PK vs ATP-grasp: 12,072 vs 326. PBP type I vs type II: 147 vs 225. FBA class I vs class II: 73 vs 31.
Ligand sets: SAM 4 folds, NADPH SDR vs AKR, ATP 4 folds, heme 5 folds and FAD 3 folds, all present in ≥ 20 species.
**C3 (medium).** LysRS I/II rests on one protein, so treat it as the flagship deep dive and **not** as a recall statistic. Use **aaRS class I vs class II (all amino acids)** as the primary positive-recall control. It has orthologs on both sides in all 46 species, so it also serves A1. Compare cross-class pairs **matched by amino acid** (same substrate) against cross-class pairs with a different amino acid; the shared adenylate part predicts some similarity even with a mismatched amino acid. This is a clean within-control contrast for "same ligand vs same cofactor only".
**C4 (low).** Interpret ligand_set groups as **fold-pair cells for E3**, not as recall targets. The protein-kinase group dominates by count: 12k members. Sample at most N per group (seeded) so that it does not swamp any per-control statistic. The GHKL group (HATPase_c) includes histidine kinases. That is fine because they share the GHKL ATP lid.
- Anchor and site labels ("intra/partial") are literature priors in code. Re-check them against BioLiP2 assemblies
  before computing recall, as the script header states.

## Other
- 28,266 atlas accessions (453,269 − 425,003) have no UniProt annotation row. Under §3 they must fall into
  "undetermined", not "unrelated". Add a unit test for this.
The depth rule in A.8 ("rank ≥ phylum-level split") is acceptable as a proxy for independent origin. Name the tier "deeply conserved analogy" in the report, because deep conservation on both sides does not prove two origins. It fits only when the folds are unrelated, which C1 already gates.
- Nothing else is needed from the evolution side.

Script: `scripts/controls/check_panel.py`, run with `conda_envs/pocketcompare/bin/python` (about 2 min). Outputs are
`results/controls/panel_members.tsv` (51,600 rows; `matched` column = criterion hit; `ambiguous_group` flag) and
`panel_summary.tsv`.
