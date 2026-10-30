# DESIGN — How do binding pockets evolve: descent by orthology vs convergence

Status: **v2** (2026-10-28 21:15) after review round 1 (reviews/R1_*.md; response table in §10). Deadline 2026-10-29 13:00.
Thresholds and estimands are frozen in PREREG.md (committed before any class-by-similarity table is computed).

## 0. Questions and operational definitions

| Q | Question (PROMPT.md) | Operational version |
|---|---|---|
| Q1 | Do pockets descend by orthology? | Per **site**: is a site at the alignment-equivalent position in orthologs (Ancestra), how similar are matched fingerprints, how does this decay with divergence; orthologs vs between-species paralogs of the same species pair at matched identity; normalised to a detection ceiling. |
| Q2 | Is there convergence? | Pairs of sites in proteins with **no detectable common ancestry** (strict all-of rule, §3) that are both highly similar (pre-registered τ) and bind the same ligand class (experimental evidence), above chance expectation. Called **"operational analogy"**; the strongest tier, **independent origin**, additionally requires each side's site to be conserved across its own orthologs at a deep level. |
| Q3 | Extent | Number of **independent events** (collapsed to family-pair × ligand class), observed vs expected, by ligand class; recall on a named positive-control panel. |
| Q4 | How common is each? | Three-way split of high pocket similarity: **descent** (homologous and site-equivalent) / **ligand-supported analogy** (unrelated, same ligand, above chance) / **unexplained geometric similarity** (similar shape without evidence of shared ancestry or shared ligand). Reported in two views: the pair universe (base-rate aware) and each site's nearest cross-protein neighbour. |

pocketcompare cosine measures geometric/physicochemical similarity only, and was trained with homologs masked (pockets
of unrelated proteins that bind similar ligands). "Convergent evolution" in the strict ancestral-state sense is not
tested; the report uses "analogy" unless the independent-origin tier holds.

## 1. Data (DATA.md lists versions, checksums, licences)
- Pockets: atlas tier 1 (46 AFDB v6 reference proteomes; 1,788,750 pockets; 453,269 proteins). Exact top-200 kNN (verified).
- Orthology: Ancestra `accurate` on 552,810 proteins, NCBI guide tree (running). Validation against OMA groups (37/46
  species), eggNOG/PANTHER xrefs. Sensitivity: rerun key tables with PANTHER-family labels.
- Structure classification: TED domains + CATH (74 % of accessions; AFDB v4 → sequence-identity check against v6),
  ECOD (AFDB 48-proteome set if obtainable), UniProt Pfam(+clans)/SUPFAM/Gene3D/PANTHER/eggNOG, AFDB-Foldseek clusters,
  and an **all-vs-all Foldseek** search of the 453k atlas structures (GPU if feasible; else candidate pairs only).
- Ligands: UniProt ft_binding with ChEBI + evidence codes; BioLiP2 (PDB, crystallisation additives removed) via SIFTS;
  M-CSA catalytic residues; EC numbers.

## 2. Units and preprocessing
1. **Sites**: pockets of one protein with lining-residue Jaccard ≥ 0.5 merged (single linkage); human fragments
   mapped to UniProt numbering via `_struct_ref_seq` offsets and deduplicated. Site fingerprint = highest-burrow_score
   member. Similarity computed in fp32 from fp16 vectors.
2. **Pocket-bearing domain**: TED domain holding ≥ 50 % of lining residues; else "multi-domain/none".
3. **Ligand label per site**: ≥ 3 lining residues annotated for ligand L. Evidence tiers: **experimental**
   (ECO:0000269, ECO:0007744/PDB, BioLiP2) = primary; **inferred** (ECO:0000250/0000255/0000256, by similarity /
   rule-based) = sensitivity only (circular for ancestry questions). Ligand classes from a curated ChEBI mapping
   script (adenine nucleotides, NAD(P), FAD/FMN, heme, SAM, CoA, PLP, ThDP, sugars/carbohydrates, lipids, nucleic
   acid, metal ions kept per element, other); generic ions/phosphate/sulfate/glycerol flagged and excluded from "same
   ligand" matches.
4. **Intra-chain only**: AFDB models are monomers; interface sites are absent, so controls with interface active sites
   are excluded from the panel.

## 3. Relationship classes (pair of sites a∈A, b∈B; first match wins)
- **same protein**
- **ortholog**: A, B in the same Ancestra HOG at their species' LCA level, different species.
- **paralog**: same Ancestra root family, not ortholog (split: same-species / between-species).
- **remote homolog**: different Ancestra family but any of: shared PANTHER family, shared eggNOG COG/KOG, shared Pfam
  clan, shared SUPFAM superfamily, shared CATH superfamily (TED, pocket domains), same AFDB-Foldseek cluster, Foldseek
  hit (E < 1e-3) between A and B.
- **same fold, unclear** (undetermined-fold tier): none of the above but pocket domains share CATH topology (C.A.T) or
  ECOD X-group (TIM barrels, Rossmann-like, P-loop, ferredoxin-like). Never counted as convergence.
- **unrelated**: none of the above, **and** both proteins have Pfam or CATH annotation **and** both are in the Foldseek
  all-vs-all. Only this tier can contribute analogy/convergence.
- **undetermined**: missing annotation prevents a call; reported with its count, never folded into "unrelated".
- QC: leakage of known homolog "trap" pairs (same PANTHER/ECOD) into "unrelated" when that layer is hidden; hidden
  homology rate in a 20k sample of unrelated high-similarity pairs (Foldseek exhaustive + HMM where feasible); the
  unrelated fractions are reported raw and corrected by this rate.

## 4. Analyses

### A1 — Descent by orthology (Q1)
- Global alignment (parasail, BLOSUM62) of ortholog pairs (and between-species paralog pairs for the same species
  pairs); map site residues; **site-equivalent** if B has a site with mapped-residue Jaccard ≥ 0.3 (chance overlap
  estimated by a shift-by-k negative control).
- Outputs: site conservation rate and matched cosine vs (i) taxonomic LCA level of the species pair, (ii) sequence
  identity bin; orthologs vs between-species paralogs at matched identity (pocket-level ortholog-conjecture test).
- **Ceiling**: positional conservation among near-identical orthologs (≥ 95 % id) and human-fragment overlaps → rates
  are reported raw and normalised to the ceiling.
- Functional sites (experimental ligand label) vs unlabelled sites.
- Site age: for anchor proteomes (human, S. cerevisiae, E. coli, A. thaliana), the deepest HOG level at which an
  equivalent site exists in ≥ 1 ortholog vs the protein's (HOG) age.

### A2 — Similarity decomposition (Q4)
- **Class-stratified exact computation**: for homologous classes, enumerate all site pairs (ortholog / paralog / remote
  homolog; capped per family by uniform subsampling with recorded weights if needed) and compute cosines on GPU; for
  unrelated / same-fold / undetermined, a stratified random sample of site pairs (seeded); class sizes N_c counted
  exactly from site counts.
- E1: p_c(τ) = P(cos ≥ τ | class c); rate ratio RR_c = p_c / p_unrelated, as curves over τ with the pre-registered τ
  highlighted.
- E2: among all pairs with cos ≥ τ, **ancestry-attributable** fraction = Σ_hom N_c (p_c − p_unrel) / N_high;
  **ancestry-independent background** = N_total · p_unrel / N_high; descent further restricted to site-equivalent pairs
  (pairs at non-equivalent positions in homologs are reported separately).
- Nearest-neighbour view: for each site, class of its top-1 (and top-10) cross-protein neighbour; fraction homologous /
  site-equivalent; unrelated share corrected for hidden homology.
- Weighting: pair-weighted (primary) and root-family-weighted (sensitivity). CIs: two-sided cluster bootstrap over
  pocket-domain superfamily (or Ancestra root family when no CATH), 1,000 resamples, seeds from PREREG.
- Size/pLDDT baselines: the same tables with a size-only similarity (|Δ log site_volume|) and pLDDT matching.
- Sensitivity: CSLS-rescaled cosine; τ at other percentiles; species-pair view vs taxonomic distance.

### A3 — Analogy / convergence (Q2, Q3; and the third bin of Q4)
- E3 (primary convergence estimand): among **unrelated** site pairs where both sites carry experimental ligand
  labels, odds ratio of "same ligand class" for cos ≥ τ vs cos < τ, Mantel–Haenszel pooled over ligand classes;
  per-class ORs with BH correction. Same quantity in homologous classes for comparison.
- Expected vs observed: expected same-ligand pairs among unrelated high pairs = Σ_L N_high,labelled · P(same L |
  unrelated, random); excess = observed − expected → ligand-supported analogy.
- Calibration split: ligand-class precision curves fitted on half of the root families (seed), reported on the other half.
- **Catalogue**: unrelated ∧ cos ≥ τ ∧ same ligand class (experimental) found in kNN lists (and in a GPU threshold scan
  over labelled sites) → collapse into independent events (pocket-domain CATH superfamily / Ancestra family pair ×
  ligand class); Foldseek/TM-align recheck for every catalogue pair.
- **Independent-origin tier**: both sides' sites conserved (A1 site-equivalence) across orthologs spanning ≥ 2 deep
  taxonomic levels in their own HOGs.
- **Controls**: named positive panel (script-checked presence in our 46 proteomes): class I vs class II LysRS
  (M. jannaschii vs human/E. coli), catalase vs KatG (heme), PLP fold type I vs IV aminotransferases, Riziotis 2024
  M-CSA convergent pairs present; Omelchenko analogous EC pairs present. Negative: Riziotis "reaction-only" pairs,
  dPGM vs iPGM, IPP isomerase I vs II (different mechanism/cofactor), shuffled ligand labels, shift-by-k residues.

### A4 — Deep dives (3–5 cases)
Top independent events across ligand classes (preferring independent-origin tier and experimental structures): fold
comparison (Foldseek/TM-align, CATH/ECOD), pocket residue chemistry, phylogenetic spread (HOG levels), literature. **AF3
co-folding: ≤ 12 jobs**, each with the shared ligand and a decoy ligand; success criteria in PREREG (ligand placed in
the BURROW site, contact overlap ≥ 50 %; pLDDT/PAE thresholds); go/no-go for AF3 at 00:30.

## 5. Verification
- Toy data with known answers: site merging; residue mapping through alignment (offset toy); relationship classifier
  (synthetic HOG/annotation tables incl. planted deep homolog); decomposition with planted fractions and a **planted-zero
  convergence negative control**; bootstrap coverage test.
- ID/numbering audits: residue-letter round trip (atlas residue numbers → UniProt sequence letter vs AFDB model
  residue), join audit failing on duplicate keys, TED v4/v6 sequence check.
- Ancestra vs OMA agreement gate (precision/recall of ortholog pairs on shared species).
- CLAIMS.md ledger: every reported number links to a results file + script; REPORT numbers generated from results.
- An agent that did not produce a result re-implements the classifier and the headline E1/E2/E3 numbers.

## 6. Compute
kNN done. Ancestra ~1–2 h (32 threads). Foldseek all-vs-all of 453k models (GPU) if < 3 h estimated, else candidates
only. A2 cosines on GPU. AF3 ≤ 12 jobs on Turing GPUs (XLA attention). Storage < 100 GB.

## 7. Timeline (to 13:00) and cut order
21:15–22:00 R2 review + infrastructure (sites, domains, ligand labels, Foldseek). 22:00–02:00 classifier + A2/E1–E2 +
A1. 02:00–06:00 A3 + catalogue + controls. 06:00–10:00 deep dives + AF3 + independent verification. 10:00–12:30
REPORT.md, figures, final review. **Cut order if late**: site age (A1 last bullet) → CSLS/size sensitivity →
family-weighted sensitivity → AF3 → deep dives 4–5. Never cut: verification, controls, CLAIMS.

## 8. Known limits
pocketcompare low early precision proteome-wide; BURROW recall ≈ 70 %; monomers only; apo AF models; uneven taxa (plants
paralog-rich, one archaeon); sparse experimental ligand labels (≈ 13 % proteins have ChEBI binding features, fewer
experimental); Ancestra recall below OrthoFinder (remote paralogs may fall into "different family" → caught by the
remote-homolog tier).

## 10. Response to round-1 reviews
| Review point | Action |
|---|---|
| PI: descent must be site-level | A1 + A2 site-equivalence |
| PI/Stats: unrelated share ≠ convergence; three-way split | §0 Q4, A2 E2 + A3 |
| Stats: base rates; class-stratified rates; E1/E2/E3 | A2/A3 rewritten |
| Stats/Agent: pre-register | PREREG.md before tables; DEVIATIONS.md |
| Evolution: stricter unrelated; same-fold tier | §3 |
| Evolution: intra-chain controls; named panel | A3 controls |
| Evolution/PI: independent events; independent-origin tier | A3 |
| Data: top-200 truncation bias | A2 uses class-stratified exact sampling; kNN only for NN view + candidates |
| Data: AF3 risk | ≤ 12 jobs, go/no-go 00:30 |
| PI: cut Dollo/TimeTree | cut; LCA level instead |
| Agent: ID audits, claims ledger, independent re-implementation | §5 |
| Stats: CSLS penalises homologs | sensitivity only |
