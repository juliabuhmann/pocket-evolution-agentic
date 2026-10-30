# Research tree — pocket evolution across the protein universe

Legend: [ ] planned · [~] in progress · [x] done · [-] abandoned/negative · [!] key finding

## Status summary (2026-10-28 17:15, start)

Project started. Pocket atlas (tier 1 only: 46 AFDB v6 reference proteomes, 1,788,750 pockets on 453,269 proteins;
tiers 2–3 not run) and the four tool repos (burrow, pocketcompare, pocketcompare-agents, ancestra-mvp-ai) are
available. Hardware deviation from prompt: the GPUs are 4× RTX 3090 (24 GB), not 4090.

Next: literature review, tool documentation digest, data survey in parallel; then DESIGN.md and review rounds.

## Status summary (2026-10-29 10:15, stress-test milestone)

The user extended the budget by 5 h and asked for the most novel finding to be validated. Before any computation, the
"crowded pocket space" result (NN view 51 % unrelated; A2Y: a conserved ortholog site is the top match in 9 %) was put
under two frozen tests (PREREG Add. B) and two exploratory follow-ups (Add. C, D), each re-checked independently.
- V1, independent superposition: the fingerprint's unrelated hits are only marginally closer than random, and the
  outranked ortholog site scores higher in 67–86 % of comparisons. Partly verified.
- V2, rarefaction: the pre-registered prediction failed. The homologous share rises with proteome count (0.26 → 0.35).
  Verified.
- V3/V3b, re-ranking the top-200 by geometry: homologs rise to 46–51 % for three of four scores, including a
  residue-identity-free backbone + Cβ score (+0.14 [0.11, 0.17]). Verified.

Decision: revise rather than defend. The headline is now that much of the unrelated majority is descriptor resolution
and sparse sampling, and that descent organises pocket similarity more strongly than the learned fingerprint shows.
REPORT v5, CLAIMS C19–C22, figure 6, a 2-page briefing (docs/briefing/briefing.pdf) and a web page (docs/web/) carry
this. Open: whether a geometry-aware search over all sites, not only the fingerprint top-200, strengthens the shift;
and a human review.

## Status summary (2026-10-29 01:45, final for this session)

Project complete to report stage (REPORT.md v4 + A2Z paragraph). Q1: pockets descend by orthology — 37.5% site retention in
1:1 orthologs (ceiling 64%, chance <1%), shape retained (cosine 0.70 vs 0.12), orthologous pairs 21× enriched among highly
similar pairs, and homologous nearest neighbours are the same aligned site 75–95% of the time. Q2–Q4: pocket shape space is
crowded — a pocket's single closest match elsewhere is homologous for ~35% of sites and unrelated / no detectable homology
for 51–65%; conserved ortholog sites are the top match for only ~9–10%. Ligand-supported analogy is real (small-molecule
OR 6.8, post hoc; pre-registered OR 15.5 is 84% ribosomal RNA surfaces, which are not pocket convergence) but small (~5% of
labelled sites' nearest similarity outside ribosomes), concentrated in rigid cofactors/metals; textbook convergent catalytic
sites (aaRS I/II, Ser-His-Asp triads) are not captured by the shape fingerprint.

All pre-registered results and most exploratory ones were independently re-implemented; A2/A3/figures rerun reproduce
byte-identically (reviews/REPRO_CHECK.txt); release audit of ~440 report numbers fixed (reviews/RELEASE_AUDIT.txt).
Unverified: A3X moiety check, AF3 co-folds, A2Z. Not done: Foldseek all-vs-all (abandoned, ~19 h), site-age analysis
(cut in PREREG A.12), human review. Work is on branch `pocket-evolution` (not pushed).

## Status summary (2026-10-29 00:30, results milestone)

All pre-registered analyses (A1 descent, A2 decomposition, A3 analogy) are done and independently re-implemented by
agents that did not write them (results/a1|a2|a3/VERIFICATION.md). Pockets descend by orthology: 37.5% of sites are
retained at the aligned position in 1:1 orthologs (ceiling 64%, chance 0.6%), they keep their shape (median cosine
0.70 vs 0.12), and orthologous pairs are 21× more likely than unrelated ones to be highly similar. Yet for a typical
pocket the most similar pocket elsewhere is more often unrelated (51%) than homologous (35%; Foldseek finds hidden homology
in only 0.05% of those unrelated pairs) — pocket shape space is crowded. Unrelated high-similarity pockets share
ligands above chance (MH OR 15.5, but 84% ribosomal RNA surfaces; small-molecule OR 6.8, post hoc), while textbook
convergent catalytic sites (aaRS I/II, Ser-His-Asp triad) are not recovered by the fingerprint.

Deep dives (5 cases, independently reviewed) and 12 AF3 co-folds are done; results review round R3 (PI, stats,
structural evolution) demanded a reframing ("descent dominates" is wrong for the NN view; ribosomal signal is not
pocket convergence), which is being applied in REPORT v3. Remaining: A2Y verification, report v3 integration and
final check, LESSONS prune + retrospective, final branch for push.

## Status summary (2026-10-28 21:30, design milestone)

Session was interrupted ~17:30–19:30; resumed with a new deadline 2026-10-29 13:00. Literature, tool digest, data survey
done; exact kNN of all 1.79M pockets done and verified; Ancestra `accurate` running on 552,810 proteins. DESIGN went
through review round 1 (5 reviewers: PI, stats, evolution, data/compute, agent failure modes) → v2 + PREREG.md frozen.
Key design shifts: site-level descent; three-way split of similarity (descent / ligand-supported analogy / unexplained
geometric); class-stratified rates instead of kNN composition; strict "unrelated" all-of rule + same-fold tier.

Exploratory finding that shaped this: top-1 pocket neighbours are mostly NOT annotation-homologous (47.5% no shared Pfam),
so geometric similarity among unrelated pockets is common; convergence claims require ligand evidence. Now: review
round 2 + infrastructure (sites/labels, Foldseek all-vs-all, homology tables, AF3 setup) in parallel.

## Decision notes
- D1 (21:20) Adopt E1/E2/E3 estimands (stats review): pair-universe rates by class; ancestry-attributable fraction; MH OR
  of shared ligand among unrelated pairs. Reason: the kNN-list composition is confounded by base rates and top-200 truncation.
- D2 (21:20) "Convergence" reported as operational analogy unless independent-origin tier holds (PI review).
- D3 (21:20) AF3 capped at 12 jobs with decoys; go/no-go 00:30 (Turing GPUs, AF3 not yet installed).
- D0 (17:15) Scope the analysis to the 46 tier-1 proteomes: they're the only complete part of the atlas, and they span
  bacteria, archaea (1), fungi, protists, plants and animals, which is enough to separate orthology from convergence.

## Tree
- [x] 0. Setup: PROMPT.md, repo clones, venv, record files
- [x] 1. Literature + datasets → LITERATURE.md (526 lines, DOIs Crossref-verified; closest prior: Zillmer & Walther 2025; controls: Riziotis 2024 M-CSA convergent pairs)
- [x] 2. Tool digest (burrow, pocketcompare, Ancestra) → docs/TOOLS.md
- [x] 3. Data survey (proteomes, annotations, structural classification, ligand ground truth) → DATA.md
- [x] 0b. Exact top-200 cosine kNN of all 1.79M pockets (scripts/build_knn.py, 4 GPUs, ~5 min); verified vs fp32 brute force: 0/200 fails, overlap 0.996 (results/checks/verify_knn.log)
- [x] 5a. Exact GPU top-200 kNN of 1.79M pockets (scripts/build_knn.py; verify_knn: 0/200 fails, overlap 0.996)
- [x] 5b. Exploratory neighbour mix (analysis/explore_knn.py → results/explore/knn_relationship_mix.txt): top-1 neighbours: 28% share Pfam/AFDB-cluster, 47.5% no shared Pfam, 24% unannotated; homologous pairs higher sim (median 0.83 vs 0.77). Pre-Ancestra, annotation-only; contradicts 'homology dominates' prior → base-rate of unrelated pairs is huge; design must use enrichment vs null + ligand calibration.
- [x] 4. DESIGN.md v1 → R1 reviews (reviews/R1_*.md) → v2 + PREREG.md
- [~] 4b. R2 review (PI, stats, evolution) + control panel script
- [~] 6. Infrastructure: sites/domains/ligand labels (scripts/sites) · Foldseek all-vs-all + homology tables (scripts/homology) · Ancestra accurate run · AF3 setup
- [x] 6a. Sites (scripts/sites; results/sites/summary.md): 1,781,400 sites; Jaccard-0.5 merge only joins human fragment copies (atlas pockets already merged; max same-fragment Jaccard 0.31); 72.7% have pocket domain, 54.3% CATH; experimental ligand labels 8,743 sites (0.49%), inferred-only 45,098; residue-letter audit 0 mismatches vs v6 models.
- [x] 6b. Ancestra accurate: 39 min; 552,810 proteins; 6,546,851 ortholog pairs (data/derived/ortholog_pairs.parquet). OMA gate FAILED (precision 0.129 vs OMA groups; 1:1 0.51; human–mouse 1:1 0.93) → A1/E1 also with OMA orthologs (PREREG A.10).
- [x] 6c. AF3 v3.0.4 works on Turing (CDK2+ATP test, ~8 min/job warm; docs/AF3.md)
- [~] 7. Relationship classifier + toy tests (scripts/orthology/classify.py; tests pass; awaiting Foldseek all-vs-all for 'unrelated' calls)
- [~] 6d. Foldseek: DB of 456,231 entries; homology_labels.parquet (PANTHER/COG/Pfam clan/SUPFAM/Gene3D/AFDB cluster/ECOD); all-vs-all infeasible in window → fallback A.6 + overnight chunked GPU all-vs-all
- [!] 8. A1 descent by orthology (results/a1/A1_summary.md): site-equivalence 1:1 orthologs 0.375 [0.368,0.382], OMA 0.435, between-species paralogs 0.116, shift control 0.006, unrelated 0.003; ceiling (≥95% id) 0.642 → ~1/3 of pockets not re-detected even at near identity. H1 MH OR 2.57 [2.35,2.81] (pre-registered) but length-matched (post-hoc) 1.26 [1.19,1.33]; ortholog excess persists only <30% id. Retention 0.54 (genus) → 0.31 (kingdom/domain splits) = 0.84→0.48 of ceiling. Matched-site median cosine 0.70 vs null 0.12; matched site = partner's best site 82%. Ligand-labelled sites more conserved (0.59 vs 0.36). Independently verified (results/a1/VERIFICATION.md): ortholog numbers reproduce (0.374, ceiling 0.638, cosine 0.704); paralog rate depends on sampler — family-capped (PREREG A.9) 0.116 / OR 2.57 / length-matched 1.26 vs protein-uniform 0.052 / OR 5.6 / 1.87. Ortholog > paralog in all variants; magnitude sampler-dependent → report both.
- [!] 9. A2 decomposition (results/a2/A2_summary.md; fallback A.6): τ99.9=0.783. E1 RR vs unrelated: Ancestra orthologs 20.8 [15.5,29.8], OMA 39.1, same-species paralogs 6.7, between-species paralogs 2.9, remote 1.43 [0.89,2.06], same-fold 0.94. E2 (pair universe): ancestry [0.027, 0.098] of pairs above τ, background 0.90. NN view (primary): top-1 neighbour ortholog 15.6%, paralog 14.8%, remote 4.1%, same-fold 0.8%, unrelated 50.7% (hidden-homology corrected 50.5%; h=0.045% Foldseek E / 0.24% +TM), undetermined 14.1%. Size-only baseline ≈ no enrichment (coarse). Independently CONFIRMED (results/a2/VERIFICATION.md: τ 0.7833, RR_orth 20.65, E2 0.028/0.080/0.893, NN exact, kNN top-1 20k/20k, labels 49/49). Pending all-vs-all re-check.
- [!] 10. A3 analogy/convergence (results/a3/A3_summary.md): E3 MH OR 15.5 [9.7,24.5] perm p=0.001 (12,288 obs vs 3,253 exp same-ligand among 15,519 unrelated high pairs) BUT 84% nucleic_acid (ribosomal rRNA surfaces); small-molecule (post hoc) OR 6.8 [3.6,13.1]; size-only OR 1.01; shuffled 0.93. Per-class enriched: FeS, heme, Ca, SAM, Zn, PLP, Mn, lipid, FAD. Held-out precision small-molecule 0.08 (base 0.03).
  - [-] Positive control aaRS I vs II: 0/1,122 pass τ (median 87th pct); PLP I vs IV 92nd pct, catalase/KatG 85th → fingerprint misses textbook convergent sites at τ.
  - Pairwise Foldseek weak (detects 8% of annotation remote homologs) → h is a lower bound. Trap QC: kinase/ATP-grasp 16%, PBP I/II 50% leak into 'unrelated'.
  - Catalogue: 3,725 events (pre-reg unit; 430 small-mol) → 493 after lineage merge (119 small-mol); independent-origin 229 (70 merged). Not yet independently verified.
- [x] 9a. NN robustness (replaces all-vs-all; results/a2/nn_foldseek_check/SUMMARY.txt): pairwise Foldseek on ALL 814,600 unrelated top-1 pairs → 0.051% hits; unrelated share 50.67% → 50.64%. Hit rates: same-fold 0.33%, remote 34.7%, ortholog 99.9% (positive reference). Low remote detection = broad single-label calls (ECOD H-group 2.7%, Pfam clan 6.4% hit) → classification conservative toward ancestry.
  - [-] Foldseek all-vs-all abandoned (~19 h CPU align); D6 (23:37).
- [x] 9d. EXPLORATORY A2Z (results/a2z/A2Z_summary.txt): undetermined NN pairs = cross-family pairs lacking UniProt row / Pfam-CATH; Foldseek hits 0.57% of 225,881 → homologous share 34.5→34.6%, unrelated-or-no-evidence 64.7% (fam-weighted 91.2%); ceiling 48.6%. Not independently verified.
- [x] 9b. EXPLORATORY NN-view extensions (results/a2x/A2X_summary.md): homologous share of top-1 flat ~0.10 below τ, rises to 0.16 (τ–0.85), 0.36 (0.85–0.9), 0.63 (≥0.9); same species 0.73, same kingdom 0.56, cross-kingdom 0.13; per proteome 0.18–0.54; ligand-labelled sites 0.69 vs 0.34; burrow/pLDDT tertiles 0.23→0.49/0.44. Verified (results/a2x/VERIFICATION.txt); verifier found an unresolved merged taxid (502779) → fixed via merged.dmp; cross-domain homologous share 0.151→0.108 (falls further from cross-kingdom 0.134).
- [x] 11a. A4 deep dives (results/a4/DEEP_DIVES.md): all 5 pairs unrelated by every layer (TM<0.5, Foldseek E>0.29). Verdicts: Zn end/HAGH convergent (high: di-Zn His cluster + bridging carboxylate); PLP BCAT2/cysM convergent (moderate; Lys Schiff base + phosphate NH/Thr superpose; cysM pocket covers 5/15 PLP contacts); heme ccpA/HBB convergent (moderate; Met298≈His93 position; TM 0.41 small homology doubt); FAD CKX7/dauA mostly coincidence (pockets hold different FAD halves); lipid PLEKHA8/SPHK1 tunnel similarity (low-moderate). All convergence types known in literature; specific pairings not. aaRS failure: sites detected (100%/78% residues in pockets) but τ strict — even same-class same-aa aaRS sites pass only 12–30%; sph8 + split pockets.
  - D5 (23:30) Add exploratory ligand-moiety concordance check on catalogue (A3X), suggested by deep dives; independent review of deep dives.
- [x] 11b. EXPLORATORY moiety concordance (results/a3x/A3X_summary.md): 84/94 assessable lineage-merged small-molecule events 'concordant' (J≥0.5; 37/47 non-metal; 29/47 at J≥0.7); rule too lenient (4.5 Å contact marks most atoms) → 'not excluded' only. Weak filter.
- [!] 10c. EXPLORATORY NN three-way split for 8,743 experimentally labelled sites (results/a3y/A3Y_summary.md): NN among all sites → descent 0.693, ligand-supported analogy 0.001 (labels missing on 99% of unrelated neighbours), unexplained 0.263, undetermined 0.043. NN among labelled sites → descent 0.438, ligand-supported 0.097 [0.084,0.112] (0.049 w/o ribosomal; small-molecule 0.047), unexplained 0.433. Independently CONFIRMED to 3 decimals (results/a3y/VERIFICATION.txt).
- [-] 10d. POST-HOC triad control (reviewer-requested; results/controls/triad_control.txt): S1 vs S8 0.3% ≥ τ (median 89.5th pct), vs α/β ≤ 0.03%; same-fold reference also weak (3–22% ≥ τ99) → fingerprint does not capture catalytic-residue convergence (consistent with aaRS).
- [!] 9c. EXPLORATORY (reviewer-requested) A2Y same-site check (results/a2y/A2Y_summary.txt): top-1 homologous neighbour is the same site: ortholog 0.947, paralog same-sp 0.913, between-sp 0.747, remote 0.087 (0.29 PREREG A.5 rule); site-equivalent descent ≈ 0.27–0.29 of all sites (79–85% of homologous NN share). Conserved 1:1 ortholog site ranks #1 for only 9% of sites (≤10: 22%); its cosine 0.707 vs top-1 0.872; top-1 unrelated in 40% → crowded pocket space: homologous same-site pockets keep shape but unrelated pockets often out-rank them.
- [x] 12a. Results review round R3 (reviews/R3_*.txt: PI, stats, structural evolution) → report v3 edits: no 'descent dominates' framing (NN primary: 35% homologous vs 51% unrelated); ribosomal signal ≠ pocket convergence; analogy wording; per-class E3 grouping fix; exploratory labels; extra analysis A2Y (same-site NN).
- [x] 11c. AF3 (12 jobs, PREREG criteria; results/a4/af3/AF3_SUMMARY.md): lipid supportive on both (sphingosine in site 10/10, glutathione decoy 0 contacts; SPHK1 pose ≈ 3VZB 1.3 Å); PLP partial (BCAT2 pass; cysM fails only because BURROW site covers 7/18 crystal PLP contacts); Zn not informative (Mg decoy placed identically). Comparison PDBs predate AF3 training cutoff → possible memorisation.
- [x] 11. A4 deep dives: PLP BCAT2/cysM; Zn end/HAGH; FAD CKX7/dauA; heme ccpA/HBB; lipid PLEKHA8/SPHK1; + aaRS control failure analysis. AF3 12 jobs (PLP, Zn, lipid × 2 proteins × shared/decoy) on GPU 3.
  - D4 (22:58) Case choice: span ligand classes, all independent-origin tier, Foldseek E ≥ 8, TM ≤ 0.24; AF3 on cases where cached human MSAs exist for ≥ 1 side and no obvious PDB complex for both.
- [x] 10b. A3 independent verification CONFIRMED (results/a3/VERIFICATION.md): exact counts/ORs; shuffled 0.82–1.14; no leakage; 30/30 hand-checked labels. Caveat: 84% of shared-ligand pairs involve ribosomal proteins (~43 effective families); OR without ribosomal proteins 3.2.
- [x] 12. Independent verification, REPORT.md v4, release audit, reproducibility rerun, README, DATA.md completion
- [!] V1–V3b stress test of crowding (29 Oct 08:30–10:15): unrelated-majority NN share is substantially descriptor resolution + sparse sampling (results/v1_orthogonal, v2_rarefaction, v3_rerank, v3b_geometry_rerank)
  - [x] V1 independent superposition (partly verified) · [-] V2 prediction (fall) not supported; share rises (verified) · [x] V3 typed re-rank (exploratory) · [!] V3b residue-free geometry re-rank +0.14 (verified)
