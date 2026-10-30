# R1 — External PI review of DESIGN.md draft v1

Reviewer role: external PI (computational structural biology / molecular evolution). Date: 2026-10-28.
Inputs read: PROMPT.md, DESIGN.md v1, LITERATURE.md (§2.4–2.6, §5, Gaps), docs/TOOLS.md (pocketcompare caveats,
Ancestra recall), results/explore/knn_relationship_mix.txt.

## Overall verdict
The design addresses all four questions and is admirably cautious: it separates remote homology from convergence
and it requires ligand evidence. Two central problems remain. (1) "Descent" is defined per protein pair, not per
site, so it does not answer "do *pockets* descend". (2) The headline fractions in Q4 will mostly reflect the
similarity tool and the size of the candidate pool, not biology, unless a third outcome (geometric/physical
degeneracy) is made explicit and the estimand is normalised for how many partners are available. The exploratory
result makes this urgent. Top-1 neighbours have median cosine 0.861, well above the random-pair p99.9 (≈0.77 on
human), yet 47.5 % share no Pfam. pocketcompare was trained with homologous pairs masked and has 8 % hit@100. It is
built to find cross-family resemblance, so a large "unrelated" share is partly a property of the instrument. The
design is also too broad for 16 h: about 3 definitions × 3 weightings × 4 k values × 2 evidence tiers, plus Dollo
profiles, TimeTree and 40 AF3 jobs. It needs one pre-registered primary analysis, with everything else labelled as
sensitivity analysis.

## Are the definitions sound?
- **Descent.** Not yet sound. A pair of sites in two orthologous proteins is "descent" only if the sites are at
  equivalent aligned positions. Two pockets in homologous proteins at non-equivalent positions are not inherited
  pockets; they are new or repurposed sites inside an inherited scaffold. §3 classifies at the protein level, so it
  will credit such pairs to ancestry and inflate the "explained by ancestry" share in Q4.
- **Convergence.** Acceptable as *operational analogy*: same ligand class, no detectable homology, similarity above
  a matched null. It should be named that way. Strict evolutionary convergence (lineages became more similar than
  their ancestors were; Stayton 2015) is not tested. Say so explicitly and do not attempt ancestral reconstruction
  in this window. One case: two unrelated sites that each sit at a conserved position across a deep HOG are
  *independent origins of an analogous site*, the standard reading of convergence (Galperin/Omelchenko). Use that
  as the strongest evidence tier. It is cheap, because A4(3) already plans it.
- **"Unrelated".** The definition is good on paper: different HOG, different CATH topology / ECOD X-group, and no
  Foldseek hit. As planned, the Foldseek/TM check runs only on candidates, so the *rate* of hidden homology among
  all "unrelated" pairs is never measured. The Q4 fraction needs that rate as a correction factor.

## Proposed changes, ranked

1. **Make the relationship call site-level: equivalent vs non-equivalent position.** For every homologous pair
   (ortholog/paralog/remote), map lining residues through the alignment (sequence alignment within a HOG; Foldseek/
   TM-align of the pocket domains for remote homologs) and split each class into *equivalent site* (mapped Jaccard
   ≥ 0.3, the A1 rule) and *non-equivalent site*. Only equivalent-site homolog pairs count as descent in Q4.
   *Rationale: without this, Q1/Q4 measure descent of proteins, not of pockets.*
2. **Use a three-way partition in Q4: descent / ligand-supported analogy (convergence) / unexplained similarity
   (geometric degeneracy or noise).** Report the third share as a result, tested against the Skolnick–Gao
   expectation, not as a residual. *Rationale: the 47.5 % no-Pfam top-1 share already shows this is the largest
   bin; a binary ancestry/convergence split would misreport it as convergence.*
3. **Fix one primary estimand and pre-register it before looking.** Suggested primary: per-query reciprocal top-10
   with per-query size-matched z ≥ 4, weighted equally per Ancestra root family, family-cluster bootstrap CI.
   Report **P(high | class) and the rate ratio vs unrelated pairs**, not only P(class | high). Everything else goes
   in one sensitivity table. *Rationale: P(class | high) depends on how many homologs each query has (46 proteomes,
   plant paralog expansions); the per-pair rate is the biologically comparable number, and one primary avoids
   forking paths.*
4. **Audit hidden homology in "unrelated" on a random stratified sample (about 20k pairs).** Run Foldseek
   (TM-align mode) plus HMM–HMM, or at minimum Foldseek E-value on pocket domains, on a random sample of
   "unrelated" high-similarity pairs and of "unrelated" random pairs. Report the misclassification rate and correct
   the Q4 fraction with it. Also flag P-loop/Rossmann βαβ pairs (ECOD X-group or CATH 3.40.50) as their own
   "ancient-homology candidate" class. *Rationale: Ancestra TPR ≈ 0.58 and the 24 % unannotated pairs mean
   "unrelated" is contaminated; an audited rate makes the convergence estimate defensible and publishable.*
5. **Count independent events, not pairs.** Collapse convergence candidates to unique (HOG_A, HOG_B) or (root
   family_A, root family_B) pairs and report counts of independent analogous-site *events*. A single kinase vs
   ATP-grasp analogy otherwise appears thousands of times across 46 species. *Rationale: "how common" must not
   scale with family size or proteome count.*
6. **Ligand evidence: experimental-only is the primary tier; use a base-rate-matched null per ligand class.**
   Adenine nucleotides and metals have high base rates, so report enrichment over random unrelated *labelled*
   pairs of matched size, per class. Homology-transferred labels (ECO:0000250, AlphaFill) are secondary only.
   *Rationale: circularity and base-rate inflation are the two easiest reviewer objections.*
7. **A1: put the pocket-level ortholog conjecture first and the decay curve second; cut the rest.** Keep: positional
   conservation rate and matched-site cosine vs divergence (use Ancestra/NCBI LCA level as the time axis, drop
   TimeTree), orthologs vs paralogs at matched identity, and the ceiling from ≥ 95 % identity pairs. *Rationale:
   these two curves are the novel and feasible Q1 results.*
8. **Make AF3 co-folding confirmatory, with controls, and use about 12 jobs, not 40.** For each of 3–4 deep-dive
   pairs: the shared ligand plus a decoy ligand of matched size, and one known holo positive control. *Rationale:
   AF3 readily places ligands in any pocket; without a decoy the result is not evidence.*
9. **Positive-control check of the tool in this setting.** Report where known homologous equivalent-site pairs
   (e.g. human–mouse orthologs) and Riziotis/Omelchenko analogous pairs rank in the kNN, alongside the size-only
   baseline. *Rationale: shows the instrument separates the classes in this atlas, not only on TOUGH-M1.*

## Cut or demote (overbuilt for 16 h)
- Dollo gain/loss phylogenetic profiles (A1 last bullet): cut, or reduce to a single per-HOG "site present in
  ≥ X % of members" statistic that feeds change 1 and the event counting in change 5.
- TimeTree retrieval: cut; ordinal LCA level from Ancestra/NCBI is enough.
- Three weightings × three high-similarity definitions × four k values: one primary plus a compact sensitivity
  table (change 3).
- Max-over-member-pocket sensitivity for sites: optional, last.
- Eggnog/OMA re-run of all analyses: keep only the agreement-rate validation plus one Q4 sensitivity row.
- Re-running ProSPECCTs/TOUGH: already not planned (good).

## What makes it novel and publishable (relative to LITERATURE.md)
- First proteome-scale **three-way partition** of pocket similarity (descent at an equivalent site / ligand-supported
  analogy / geometric degeneracy) with a matched null and family-level CIs. Prior work counts cases
  (Gherardini, Omelchenko, Riziotis) or catalogues shape space (Skolnick, Zillmer) without an orthology frame.
- **Pocket-level ortholog conjecture.** Orthologs vs paralogs at matched identity for site conservation and site
  similarity. Not reported before as far as LITERATURE.md finds.
- **Quantified hidden-homology rate** among apparently analogous pockets (change 4). This turns the
  Lupas/Alva/Longo argument into a number.
- **Independent-origin evidence** for analogy: unrelated sites, each conserved across its own deep HOG (change 5 /
  A4(3)), plus a new catalogue checked against M-CSA and Riziotis 2024 so that genuinely new cases are flagged as new.

## Feasibility notes
- Ancestra is still running. Pre-define a fallback (UniProt eggNOG OG xrefs as the family label) so that A2
  is not blocked after about 00:00.
- Site-level mapping for homolog pairs: restrict it to kNN reciprocal top-10 pairs plus the random sample; parasail
  on 64 CPUs is fine. Use TM-align for the remote-homolog subset only.
- Write the toy-data tests for the classifier and the decomposition (§5) before the real run; planted fractions
  must be recovered within the CI.

No other changes needed. The verification and controls plan (§5) and the known-limits section (§8) are appropriate.
