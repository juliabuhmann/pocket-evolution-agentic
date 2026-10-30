# R1 — AI-agent failure modes review of DESIGN.md (draft v1)
Reviewer scope: how the design is likely to fail when executed by agents in ~16 h. Ranked by (probability x damage).
Verdict: changes needed; none require new scope, all are guards on existing analyses.

## Rank 1 — Thresholds and estimands are not frozen, and the headline is threshold-sensitive
Evidence: DESIGN A2 defines "high similarity" three ways with "no single cutoff validated"; A1 uses Jaccard >= 0.3, site-merge 0.5 / >= 3 residues / 30%, z >= 4, p99.9/p99.99, k = 1/10/50. Under time pressure an agent will pick the definition that gives a "nice" convergence fraction and report it as Q4's answer.
Safeguards:
- Commit `PREREG.md` (+ `config/prereg.yaml` read by all scripts) BEFORE any relationship-class x similarity table is computed. Contents: primary estimand for Q4 (one definition, e.g. reciprocal top-10 + z>=4), all thresholds above, seed list, weighting scheme, the exact class hierarchy, the ligand-class map, the "convergence" claim rule (unrelated AND shared ligand with experimental evidence AND structural check passed), and the rule for what happens if controls fail. Other definitions are labelled "sensitivity", reported in full, never swapped in as primary.
- Scripts must refuse to run if `prereg.yaml` git hash is not committed (`git diff --quiet config/prereg.yaml`).
- Thresholds that need data to set (calibration) are set on a held-out half of families (split by root family, fixed seed), applied unchanged on the other half. Record split in repo.
- Any post-hoc change: new row in `DEVIATIONS.md` (date, old, new, reason, numbers before/after).

## Rank 2 — "Unrelated" is contaminated by missing annotation (homology false negatives read as convergence)
Evidence: coverage.log: only 85% of atlas proteins have AFDB cluster, M-CSA covers 436 proteins; Ancestra TPR ~0.58; exploratory note: 24% of top-1 neighbours unannotated. The design's own 'undetermined' class is right but the remote-homolog test (CATH/Pfam clan/Foldseek on pocket domains) is only partly specified; a bug there silently inflates the convergence share.
Safeguards:
- Classifier must be a pure function with a unit test table; every pair gets `class` AND `evidence_flags` (which tests were available/failed). "unrelated" requires ALL tests to be *available and negative*; missing => undetermined.
- Report the undetermined fraction next to every headline fraction, and give bounds: convergence fraction with undetermined treated as 0 and as 100% unrelated.
- Planted-homolog test: take known deep homologs (Rossmann NAD-binders, P-loop NTPases, TIM barrels across bacteria/ eukaryotes); the classifier must put >= X% in remote-homolog, not unrelated. Pre-register X. Failing => not "unrelated".
- Run Foldseek/TM-align on EVERY catalogue pair (not just deep dives) and on a random sample of 'unrelated' high-sim pairs; report the fraction that turn out homologous (estimates contamination of the whole class).
- Pocket-domain assignment (TED majority of lining residues) must be checked against multi-domain proteins; spot-check 50 random sites by eye/structure for the right domain.

## Rank 3 — ID / numbering / join errors (the classic silent killers)
Specific hazards here: human multi-fragment F1..Fn (residue numbers only UniProt for F1, fragments duplicate sites); pocket `residues` as "A:20 A:39" (chain+AFDB residue, 1-based) vs SIFTS / UniProt binding-site positions vs alignment indices (0-based in parasail/Biopython); isoform accessions ("-2"); obsolete/merged accessions (UniProt 2026_03 vs AFDB v6); Ancestra gene IDs vs accession; taxid merges (merged.dmp); pocket_id join across kNN parquet and metadata.
Safeguards (scripts/verify_ids.py, run in CI-style before analysis, logs committed):
- Round-trip test: for 200 random sites, residue number -> amino acid from the AFDB-model sequence == residue letter in the UniProt sequence at that position (CRC64-checked sequences) == letter at mapped position in SIFTS-derived PDB residue. Any mismatch rate > 0 for the position chain blocks use of ligand labels.
- Alignment mapping toy test: sequences with known indels/offset (insert 3 residues at 10) - mapped site residues must shift exactly; assert off-by-one both directions with a 0-based/1-based planted test.
- Join audit helper `assert_join(left,right,key, expected_match_frac, allow_dup=False)`: prints n left, matched, duplicated keys; fails on duplicated keys (fan-out inflates counts) or match fraction below pre-registered level. Use for every merge.
- Check ligand-label bias: BioLiP/UniProt residues mapped onto pockets - report share of annotated binding residues that fall inside any pocket (should be high for a working mapping, ~ >60%); a near-0 value signals a numbering bug. Also negative control: shift residue numbers by +1/+5, labelled-pocket overlap must drop sharply.
- Fragment handling: assert one site per (UniProt acc, residues) after dedup; count sites before/after.
- Species/taxid: assert every atlas taxid maps to exactly one Ancestra leaf; list orphans.

## Rank 4 — Ligand circularity and calibration leak
Hazards: UniProt "by similarity" binding labels are homology-transferred, so "shared ligand" between homologs is trivial and if mis-classed as unrelated it flatters convergence; shared ligand classes dominated by metal/phosphate/ATP, which are generic and pocket-size driven (tiny sites match everything); same-protein/near-duplicate sites in calibration.
Safeguards:
- Primary analysis uses experimental evidence only (ECO:0000269/PDB); by-similarity as sensitivity (already in design: make it primary-by-registration).
- Calibration pairs must be non-homologous by ALL tests of Rank 2; split families train/test.
- Report ligand-class-level results; exclude/flag metal ions and single phosphate/sulfate; per-class base rate.
- Negative controls with teeth: shuffle ligand labels within site_volume bins; and size-only baseline (design has it; make it a gate: if |Δvolume| predicts shared ligand as well as cosine, claim fails).
- Positive control power: M-CSA gives only 436 atlas proteins - compute number of Riziotis/Omelchenko pairs with BOTH sides in tier 1 BEFORE promising a recall figure; if < ~20, say "underpowered", don't quote percentiles as validation.

## Rank 5 — Overclaiming / unverified numbers / claim drift in final REPORT
Hazards: agent writes "convergent" for geometric coincidence; numbers pasted from logs into prose; summaries of summaries (PI reads agents' summaries only, per prompt) lose caveats; "verified" stated without independent rerun; pocketcompare's own ProSPECCTs/TOUGH numbers quoted as if re-run.
Safeguards:
- `CLAIMS.md` ledger: id, sentence, number, source file + git hash of script, run id, verifier agent, verifier status (unverified/reproduced/failed), caveat. REPORT.md numbers must be generated from `results/*.json` via a template script (no hand-typed numbers); a lint step greps REPORT for numbers not present in the ledger.
- Vocabulary rule: "convergent" only for rows passing the full pre-registered claim rule; else "analogous/geometrically similar". Lint for the word in REPORT.
- Independent recomputation: a fresh agent, given only the spec (not the code), reimplements (a) relationship classifier on 1,000 pairs, (b) ortholog positional conservation on 100 pairs, (c) the headline decomposition on a 1% subsample; agreement tolerance pre-registered (exact for labels, <= 2 pp for fractions). Disagreement => investigate, do not average.
- Dishonest-comment rule (CLAUDE.md): comments/READMEs in scripts say "intended to" until verified.

## Rank 6 — Orthology analysis pitfalls (A1)
- Positive conservation rate is bounded by BURROW recall (~70%) and by fragment-pocket jitter: the ceiling analysis must be computed first and pre-registered as the denominator for "conserved".
- Global alignment of multidomain / low-identity orthologs maps pocket residues spuriously; require local alignment identity at the site residues (>= pre-registered %) else exclude and report excluded fraction.
- Paralog vs ortholog comparison at matched identity: matching must be by pairwise identity bin AND by site size; test the matching (balance table) before computing the contrast.
- Ancestra output might silently differ from run to run (threads) or from tier-1 subset; save run config, tag freeze-v1 hash, and validate against OMA/eggNOG xrefs BEFORE use (design has; gate it on agreement threshold stated in PREREG).
- Dollo gain/loss on sparse, uneven 46 proteomes is over-interpretable; label as descriptive.

## Rank 7 — Numeric / fp16 / kNN issues
- Atlas fp16 fingerprints: fp16 sums of dot products can saturate or lose ties; kNN was checked vs fp32 (OK). Rule: all new cosines (CSLS, z-score, random-pair background) computed in fp32 after upcast; assert L2-norm ~1 (|1-norm| < 1e-3) or define cosine = normalised dot explicitly.
- Top-200 truncation censors CSLS/hubness estimates and "reciprocal top-k"; hubness rescaling needs a neighbourhood mean from top-k of the full set - state k and whether it comes from the truncated lists. Random-pair background of 10 M must be uniform over SITES and species-pair stratified: test with a planted-pair toy (sample frequencies match).
- Symmetrising kNN lists doubles pairs; dedupe (min,max) before counting; assert no self/same-protein pairs.
- Per-query z uses size-matched partners; bins fixed in PREREG, not data-chosen.
- Statistics: the cluster bootstrap over root families with soybean-like giants - check that CI width responds to resampling (toy with planted dominating family). Seeds 0-4 means 5 bootstrap runs, not 1,000x5 independent: state it.

## Rank 8 — Process / scope / context loss (16 h)
- Timeline puts A1-A3 + verification into 7.5 h overnight with Ancestra still running; the critical path is Ancestra -> classifier -> decomposition. Cut order (pre-register now): drop Dollo gain/loss, drop per-ligand curves beyond top 5, drop CSLS variant, reduce deep dives to 3. AF3 cofolding is the highest scope-creep risk: cap at <= 12 jobs, define success criterion before seeing output (e.g. ligand pose RMSD/contact overlap thresholds) and always report failures.
- Cofold sanity: the AF3 MSA cache must match the sequence folded (hash check); ligand placed by cofold in a *predicted* pocket is weak evidence - require positive (known pair with PDB complex) and negative (non-binder / wrong ligand) control.
- Hardware mismatch already seen (3090 not 4090): re-check memory/time estimates, fp16 vs bf16 support for AF3 / ESM.
- RESEARCH_TREE must record decisions at the time they are made; commits at: (1) PREREG + toy tests (before real runs), (2) ID/numbering audit logs, (3) Ancestra pairs + validation, (4) classifier + contamination audit, (5) A1 tables, (6) A2/A3 tables + control results, (7) verifier reports, (8) REPORT + claim ledger. Committed results must include the log, command, seed and git hash. Large derived data stays out of git, with checksums in DATA.md.
- Negative or null results ("convergence mostly geometric coincidence", "ligand support weak") must be a legitimate outcome stated in PREREG; otherwise there is pressure to find cases.

## Minimal must-do list (in order, before looking at results)
1. PREREG.md + config + DEVIATIONS.md committed. 2. verify_ids.py incl. shift-by-k negative control and alignment toy. 3. Classifier unit tests + planted-homolog test. 4. Positive-control pair count in tier 1. 5. Ceiling estimate for A1. 6. Claim ledger skeleton + independent-verifier protocol. 7. Cut-order and AF3 success criteria.

