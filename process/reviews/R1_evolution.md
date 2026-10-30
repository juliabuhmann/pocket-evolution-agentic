# R1 review: protein evolution (homology/analogy, orthology, active-site convergence)

Reviewer: evolution scientist agent. Reviewed DESIGN.md draft v1, PROMPT.md, LITERATURE.md and docs/TOOLS.md.
I also queried `data/derived/uniprot_annot_atlas.parquet` (UniProt EC and Gene3D, our 46 proteomes) to check which
controls actually exist in our data. Those checks were one-off queries. The control table has to be rebuilt by a script (C3).

## Verdict
The design is sound, but its definition of "unrelated" is **too lenient in one direction and untested**. Requiring a
different CATH topology catches P-loop vs Rossmann, because both are 3.40.50. It does **not** catch known ancient
homologies that span CATH topologies, and those pairs bind the same ligand classes we would call convergent. As written,
A2/A3 would overcount convergence. A second problem is that several of the listed positive controls have active sites at
**oligomer interfaces**, which monomeric AFDB models cannot show, so they would fail for reasons unrelated to evolution.
Ranked changes follow.

## Ranked changes

**C1 (critical): make "unrelated" a conjunction of independent homology screens and calibrate it on known traps.**
A pair is unrelated only if all of the following hold for the pocket-bearing domain(s):
 (a) different Ancestra root family, **and** no shared PANTHER family or eggNOG COG/KOG (both are already in the parquet);
     this catches Ancestra's recall misses (TreeFam TPR 0.58);
 (b) different **ECOD X-group**. ECOD/DPAM classifications exist for the 48 AFDB model-organism and global-health proteomes,
     which overlap almost completely with our 46 (Schaeffer/Zhang/Grishin et al., DPAM; *availability and version still to
     be verified*). If that file is unavailable, use TED CATH topology **plus** a curated list of cross-topology homologies (below);
 (c) no shared Pfam clan and no shared SUPFAM superfamily;
 (d) no pocket-domain structural match: Foldseek E > 1e-2 **and** TM < 0.5. A pair with TM ≥ 0.5 but a different
     superfamily ("same fold, no detectable homology", e.g. TIM barrels) is **not** unrelated. Put it in a separate
     "same-fold / undetermined" tier, as ECOD and Doolittle 1994 would advise;
 (e) for the deep-dive and catalogue pairs only: HHsearch/HHblits profile–profile of the pocket domains with probability < 50 %.
**Trap set (false-convergence calibration).** These are homologous pairs that span CATH topologies, and all are present
in our proteomes. The classifier must label them non-unrelated. The design should report the trap pass-through rate
(how many land in "unrelated") as a headline QC number:
 - protein kinase vs PI3K/PI4K (human PIK3CA/PI4KB) vs ATP-grasp (Grishin 1999): ATP pockets, different CATH topologies;
 - periplasmic-binding protein type I vs type II (3.40.50.2300 vs 3.40.190; Fukami-Kobayashi 1999), bacterial sugar/AA sites;
 - P-loop NTPase vs Rossmann vs flavodoxin-like (βαβ ancestry, Longo 2020; Laurino 2016). Same topology, so this is a
   sanity check;
 - class I vs class II FBP aldolase (human ALDOA vs E. coli fbaA, both 3.20.20.70). The literature disputes whether they
   share ancestry, so this pair should land in "same-fold / undetermined", not "unrelated";
 - cradle-loop / double-psi β-barrels and OB vs SH3-like (Alva/Lupas). Low priority.
**Motif check.** If both pockets sit at the C-terminal edge of a βαβ unit and contain a Gly-rich loop (GxGxxG, or
GxxxxGK[ST]), flag the pair as an "ancient-peptide candidate" (Alva 2015) and keep it out of convergence. This can be a
simple DSSP-plus-motif rule on lining residues.

**C2 (critical): restrict the main convergence analysis to intra-chain sites, and pick controls whose site is intra-chain.**
AF monomers lack interface pockets. Several of the listed paradigm controls have interface active sites: γ-CA (trimer),
class II fumarase (FH/fumC, tetramer, 3 subunits), ThyX (tetramer, FAD at interface), β-CA (dimer), fold-III ODC
(dimer, partly), and fold-I aminotransferases (dimer, partly). Low pocket similarity for these pairs is not evidence
against convergence. Label each control "intra-chain site: yes/partial/no" from PDB biological assemblies (contacts of
ligand atoms by chain, via BioLiP2), and compute recall only on "yes".

**C3 (high): named control panel (all verified present in the parquet, EC + Gene3D).**
Build it with a script (EC/UniProt query → table) and do not paste these IDs in. Ideally each analogous pair also has an
orthology axis, so it serves as both a Q1 and a Q2 control.
*Positive, same ligand / unrelated fold, intra-chain:*
 1. **Aminoacyl-tRNA synthetase class I vs class II** (Eriani 1990; truly unrelated; ATP + amino acid → aminoacyl-adenylate).
    Both classes are in all 46 proteomes. The best single case is **lysyl-tRNA synthetase**: class I LysRS in
    *M. jannaschii* (lysS, Gene3D 3.40.50.x) vs class II in human KARS1 and E. coli lysS/lysU (3.30.930). Same exact
    substrates, two folds, and orthologous series on both sides. This is my top deep-dive candidate.
 2. **Catalase (human CAT, yeast CTA1/CTT1; 2.40.180) vs catalase-peroxidase KatG (E. coli, M. tuberculosis; 1.10.520/1.10.420)**,
    EC 1.11.1.6/1.11.1.21. Heme, intra-chain, and E. coli has both (katE, katG).
 3. **PLP fold types**: fold IV (BCAT1/2, ilvE; 3.30.470/3.20.10) vs fold I (GOT1/2, aspC; 3.40.640). The two are
    believed to have independent origins and show mirrored re/si-face PLP chemistry.
 4. **ODC**: human ODC1 / yeast SPE1 (fold III, 3.20.20.10) vs E. coli speC/speF (fold I). This pair is in the Riziotis
    "structural + mechanistic" class. Mark it "partial" under C2.
 5. Cofactor sets (a ligand-class positive, not same-EC). **SAM**: Rossmann MTase (COMT, 3.40.50.150) vs SET (2.170.270)
    vs SPOUT (TrmD, 3.40.1280) vs radical SAM. **NADPH**: SDR/MDR Rossmann vs aldo-keto reductase TIM barrel (AKR1B1,
    yeast GRE3). **ATP**: protein kinase vs GHKL (HSP90AA1, gyrB) vs ASKHA (HSPA8, hexokinase) vs class II aaRS.
    **Heme**: globin vs P450 vs catalase vs peroxidase vs cytochrome b5. **FAD**: GR family (3.50.50.60) vs PCMH (3.30.465)
    vs acyl-CoA DH.
*Negative / "reaction-only" (same EC, expected different site):* dPGM (gpmA/PGAM1, histidine-phosphatase 3.40.50.1240)
vs iPGM (E. coli gpmI, Arabidopsis PGM1; alkaline-phosphatase-like). Mechanisms differ (Riziotis paradigm iii, Almonacid
2010). Also IPP isomerase type I (Nudix: IDI1, E. coli idi) vs type II (FMN TIM barrel, 3.20.20; in Firmicutes and the
archaeon). Expect low or intermediate cosine; a high cosine here would point to size or geometry bias.
*Homology positives (Q1 ceiling):* the human–mouse–rat ortholog triplets for the same panel.

**C4 (high): domain-level vs protein-level.** Keep both levels with explicit rules. Ortholog/paralog labels are protein-level (HOG). The site is counted "orthology-inherited" only if ≥ 80 % of its lining residues fall in the aligned region **and** in the same TED domain in A and B. Domain-architecture changes (fusions, gains) otherwise create false "pocket loss". Unrelatedness is domain-level (C1a–e on pocket domains). Add a stricter protein-level sensitivity in which any shared homologous domain anywhere in A and B disqualifies the pair. Inter-domain sites need **every** contributing domain (≥ 20 % of lining residues) to pass C1 against every contributing domain of the partner.

**C5 (high): use Ancestra levels properly for Q1.**
 - **Time-matched ortholog conjecture.** Compare orthologs at LCA level L with paralogs whose **duplication** is at
   level L. The duplication level is the deepest level at which the two genes share a HOG but sit in different sub-HOGs.
   This is the Studer & Robinson-Rechavi / Altenhoff 2012 design. It works better than matching on identity alone, and
   identity-matching can stay as a second axis.
 - **Pocket phylostratigraphy (likely novel).** Map sites onto HOG MSA columns (FAMSA, as in Ancestra). Define a site's
   age as the deepest guide-tree level at which the site column is present in ≥ 2 descendant child lineages. Report the
   age distribution of experimentally ligand-annotated vs other sites, and gains and losses per level.
 - **Detection-noise null for gain/loss.** BURROW recall is about 70 %. Count a loss only when the site is absent from
   all members of a clade with ≥ 2 species. Compare the observed gain/loss counts with a simulation that deletes sites at
   the empirical per-site miss rate (from human fragments and ≥ 95 %-identity orthologs). Plain Dollo on single-gene
   absences will mostly measure detector noise.
 - **Levels are coarse and polytomous.** Eukaryota (5 children) and the root are polytomies. Use the guide-tree levels as
   an ordinal time axis, and fetch TimeTree ages by script only if they are available. Do not interpret within-polytomy order.
 - Weight by HOG, not by pair: human/mouse/rat and soybean paralogs would otherwise dominate.

**C6 (medium): realistic ligand classes.** Experimental (ECO:0000269/0007744) binding features in our atlas are dominated by Zn²⁺, Ca²⁺, ATP, Mg²⁺, GTP, FAD, NADP⁺, NAD⁺, SAM, Mn²⁺, GDP, FMN, PLP, heme b, CoA/acyl-CoA and glutathione (counted from the parquet). For the convergence calibration, use **organic cofactor classes**: adenine nucleotides (ATP/ADP/AMP), guanine nucleotides, NAD(P), FAD/FMN, SAM/SAH, PLP, heme, CoA-thioesters, GSH. Treat **metal ions** separately or exclude them. Single-ion sites are not cavity-like, and a "≥ 3 residues bind Zn" label mostly picks up structural zinc fingers. Require an **exact class match**, not "adenine-containing". Denessiouk's shared adenine motif would otherwise merge ATP, NAD, FAD, CoA and SAM into one class and inflate "shared ligand". Flag **ECO:0000255 and ECO:0000256** (rule- and sequence-model-transferred, about 170k features) as homology-derived, together with ECO:0000250. DESIGN currently flags only 0000250. Without this the experimental-only re-run is still circular.

**C7 (medium): count convergence in events, not pairs.** The headline Q3/Q4 number should be the number of independent
events: distinct (X-group A, X-group B, ligand class) triples, each supported by ≥ 1 pair passing C1. Also give a
per-site measure: the fraction of sites whose best *unrelated* neighbour beats the size-matched null. Pair counts scale
with family size squared (aaRS, kinases).

**C8 (medium): prior-work positioning.** The gap statement is right ("no proteome-scale partition"). Add the following;
the first three are *citations to verify before use*: Moodie, Mitchell & Thornton 1996 (J Mol Biol), on adenylate recognition, divergent vs convergent; Ji et al. 2007 (Genome Biol 8:R176), ligand distribution across SCOP folds, with ancient cofactors bound by many folds; Najmanovich 2017 (Curr Opin Struct Biol), a review of binding-site evolution; Eriani 1990 / Cusack (aaRS classes); Grishin 1999 (PK/ATP-grasp); Fukami-Kobayashi 1999 (PBPs); the ECOD/DPAM AFDB classification paper(s).
Frame the result as testing **Gherardini 2007** ("convergence not rare") and **Barelier 2015** (about 31 % of
same-ligand cross-fold pairs have similar environments) at proteome scale with explicit homology tiers. We should
reproduce a Barelier-like fraction among our labelled unrelated same-ligand pairs as an external consistency check.

**What would be novel (in priority order).** (i) A trap-calibrated, tiered decomposition (ortholog / paralog / remote / same-fold / unrelated) of pocket similarity over 46 proteomes, with a quantified false-convergence rate; (ii) a pocket-level ortholog conjecture with duplication-time matching; (iii) pocket phylostratigraphy: site ages and gain/loss on HOGs against a detection-noise null; (iv) a count of independent convergent origins per cofactor class within a single orthology framework, with aaRS LysRS I/II as the flagship case.

**Not needed:** the Stayton-style ancestral-fingerprint test (LITERATURE gap 5) is attractive but not feasible by 13:00 at
defensible quality. Keep it as future work.
