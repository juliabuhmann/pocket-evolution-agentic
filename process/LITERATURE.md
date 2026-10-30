# LITERATURE — evolution of ligand-binding pockets: descent vs convergence

Compiled 2026-10-28. Scope: what is known about (1) binding-site conservation within homologous
families, (2) convergence of binding/active sites across unrelated folds, (3) pocket-comparison
methods and benchmarks, (4) orthology resources and the ortholog conjecture, (5) statistics for
partitioning similarity into shared ancestry vs convergence.

**Verification status.** Every DOI below was resolved against Crossref by
`scripts/literature/verify_refs.py` (queries in `scripts/literature/ref_queries.tsv`, output
`results/literature/crossref_verification.tsv`); titles/authors/years were matched by eye.
Quantitative statements are taken from abstracts or full text read via web search/fetch on
2026-10-28; numbers marked *(summary)* were read through an automated page summary and should be
checked against the PDF before being quoted in a manuscript. Items marked **[unverified]** were not
confirmed to exist or to say what is claimed.

---

## 1. Binding-site evolution within homologous families

### 1.1 Function divergence vs sequence identity
- **Todd AE, Orengo CA, Thornton JM (2001)** Evolution of function in protein superfamilies, from a
  structural perspective. *J Mol Biol* 307:1113–1143. doi:10.1006/jmbi.2001.4513.
  Survey of 31 enzyme superfamilies: functional diversity (substrate specificity, even reaction
  chemistry) arises on conserved scaffolds; catalytic machinery is often more conserved than
  substrate-binding residues. Benchmark idea for us: within a CATH/ECOD superfamily, pocket
  similarity should be high for catalytic sub-sites, lower for substrate sub-pockets.
- **Wilson CA, Kreychman J, Gerstein M (2000)** Assessing annotation transfer for genomics:
  quantifying the relations between protein sequence, structure and function through traditional
  and probabilistic scores. *J Mol Biol* 297:233–249. doi:10.1006/jmbi.2000.3550.
- **Rost B (2002)** Enzyme function less conserved than anticipated. *J Mol Biol* 318:595–608.
  doi:10.1016/S0022-2836(02)00016-5. EC transfer becomes unreliable well above the "twilight zone";
  structural similarity alone is a weak predictor of identical EC.
- **Tian W, Skolnick J (2003)** How well is enzyme function conserved as a function of pairwise
  sequence identity? *J Mol Biol* 333:863–882. doi:10.1016/j.jmb.2003.08.057.
  ≥40% identity transfers the first three EC digits confidently; >60% needed for 4-digit EC at ≥90%
  accuracy. Useful as a sequence-identity prior for "same pocket expected".
- **Addou S, Rentzsch R, Lee D, Orengo CA (2009)** Domain-based and family-specific sequence
  identity thresholds increase the levels of reliable protein function transfer. *J Mol Biol*
  387:416–430. doi:10.1016/j.jmb.2008.12.045. Thresholds are family-specific — a global identity
  cut-off is a poor proxy.
- **Dessailly BH, Redfern OC, Cuff AL, Orengo CA (2010)** Detailed analysis of function divergence
  in a large and diverse domain superfamily. *Structure* 18:1522–1535. doi:10.1016/j.str.2010.08.017.
- **Bartlett GJ, Borkakoti N, Thornton JM (2003)** Catalysing new reactions during evolution:
  economy of residues and mechanism. *J Mol Biol* 331:829–860. doi:10.1016/S0022-2836(03)00734-4.
- **Furnham N et al. (2016)** Large-scale analysis exploring evolution of catalytic machineries and
  mechanisms in enzyme superfamilies. *J Mol Biol* 428:253–267. doi:10.1016/j.jmb.2015.11.010.
- **Ribeiro AJM, Tyzack JD, Borkakoti N, Holliday GL, Thornton JM (2020)** A global analysis of
  function and conservation of catalytic residues in enzymes. *J Biol Chem* 295:314–324.
  doi:10.1074/jbc.REV119.006289. Catalytic residues are the most conserved positions in
  homologous enzymes; even so, catalytic residue sets change within superfamilies.

### 1.2 Binding sites are more conserved than the rest of the protein
- **Chothia C, Lesk AM (1986)** The relation between the divergence of sequence and structure in
  proteins. *EMBO J* 5:823–826. doi:10.1002/j.1460-2075.1986.tb04288.x. Core RMSD grows
  ~exponentially with sequence divergence — the canonical null for "how much should a homologous
  structure drift".
- **Illergård K, Ardell DH, Elofsson A (2009)** Structure is three to ten times more conserved than
  sequence — a study of structural response in protein cores. *Proteins* 77:499–508.
  doi:10.1002/prot.22458.
- **Panchenko AR, Kondrashov F, Bryant S (2004)** Prediction of functional sites by analysis of
  sequence and structure conservation. *Protein Sci* 13:884–892. doi:10.1110/ps.03465504.
- **Capra JA, Singh M (2007)** Predicting functionally important residues from sequence
  conservation. *Bioinformatics* 23:1875–1882. doi:10.1093/bioinformatics/btm270.
  Ligand-binding and catalytic residues are among the most conserved columns (basis of
  Jensen–Shannon conservation scoring, used by many pocket predictors).
- Implication: in homologs, pocket fingerprints should be *more* similar than global-structure
  similarity alone would predict; a model of "pocket similarity vs evolutionary distance" needs a
  per-family baseline, not one global curve.

### 1.3 Plasticity / promiscuity (why orthologous pockets can diverge)
- **Tokuriki N, Tawfik DS (2009)** Protein dynamism and evolvability. *Science* 324:203–207.
  doi:10.1126/science.1169375.
- **Khersonsky O, Tawfik DS (2010)** Enzyme promiscuity: a mechanistic and evolutionary
  perspective. *Annu Rev Biochem* 79:471–505. doi:10.1146/annurev-biochem-030409-143718.
- **Medvedev KE, Kinch LN, Schaeffer RD, Grishin NV (2019)** Functional analysis of Rossmann-like
  domains reveals convergent evolution of topology and reaction pathways. *PLoS Comput Biol*
  15:e1007569. doi:10.1371/journal.pcbi.1007569. Homologous Rossmann-like families diverge to bind
  different ligands with similar sites, while non-homologous domains converge on the same ligand
  with alternative binding modes — both directions occur in one fold class.

---

## 2. Convergent evolution of binding and active sites

### 2.1 Enzyme active sites (best-documented convergence)
- **Doolittle RF (1994)** Convergent evolution: the need to be explicit. *Trends Biochem Sci*
  19:15–18. doi:10.1016/0968-0004(94)90167-8. Defines analogy vs homology for proteins;
  advises explicit criteria before calling convergence.
- **Fitch WM (1970)** Distinguishing homologous from analogous proteins. *Syst Zool* 19:99–113.
  doi:10.2307/2412448.
- **Dodson G, Wlodawer A (1998)** Catalytic triads and their relatives. *Trends Biochem Sci*
  23:347–352. doi:10.1016/S0968-0004(98)01254-7. Ser-His-Asp triad in chymotrypsin, subtilisin,
  α/β-hydrolases (carboxypeptidase Y) etc. — textbook convergence.
- **Buller AR, Townsend CA (2013)** Intrinsic evolutionary constraints on protease structure, enzyme
  acylation, and the identity of the catalytic triad. *PNAS* 110:E653–E661.
  doi:10.1073/pnas.1221050110.
- **Hewett-Emmett D, Tashian RE (1996)** Functional diversity, conservation, and convergence in the
  evolution of the α-, β-, and γ-carbonic anhydrase gene families. *Mol Phylogenet Evol* 5:50–77.
  doi:10.1006/mpev.1996.0006. Carbonic anhydrase classes = independent folds, same reaction,
  metal-His sites.
- **Russell RB (1998)** Detection of protein three-dimensional side-chain patterns: new examples of
  convergent evolution. *J Mol Biol* 279:1211–1227. doi:10.1006/jmbi.1998.1844.
- **Stark A, Russell RB (2003)** Annotation in three dimensions. PINTS: Patterns in Non-homologous
  Tertiary Structures. *Nucleic Acids Res* 31:3341–3344. doi:10.1093/nar/gkg506. Includes
  significance statistics for 3D side-chain pattern matches across non-homologous structures.
- **Gherardini PF, Wass MN, Helmer-Citterich M, Sternberg MJE (2007)** Convergent evolution of
  enzyme active sites is not a rare phenomenon. *J Mol Biol* 372:817–845.
  doi:10.1016/j.jmb.2007.06.017. Distinguishes *mechanistic analogues* (same mechanism, related
  reactions) and *transformational analogues* (identical reaction). Mechanistic analogues found in
  **26/169 (15%) of 3-digit EC groups** examined; the catalytic triad occurs in **23 superfamilies**.
  *(numbers from abstract via search summary)*
- **Almonacid DE, Yera ER, Mitchell JBO, Babbitt PC (2010)** Quantitative comparison of catalytic
  mechanisms and overall reactions in convergently evolved enzymes. *PLoS Comput Biol* 6:e1000700.
  doi:10.1371/journal.pcbi.1000700. Convergent isofunctional enzymes frequently use different
  mechanisms — "same EC" ≠ "same site".
- **Riziotis IG, Kafas JC, Ong G, Borkakoti N, Ribeiro AJM, Thornton JM (2024)** Paradigms of
  convergent evolution in enzymes. *FEBS J* 292:537–555. doi:10.1111/febs.17332.
  From M-CSA, enzyme pairs with identical EC but different CATH folds; curated **34 pairs/triplets
  over 23 EC numbers**, classified as (i) structural+mechanistic convergence (14), (ii)
  mechanistic-only (11), (iii) reaction-only (9). Active-site RMSDs 0.44–4.31 Å. Named examples:
  carbonic anhydrase α vs γ (EC 4.2.1.1), ornithine decarboxylase eukaryotic vs bacterial
  (EC 4.1.1.17, PLP, mirrored Asp/Glu-His-Lys), licheninases plant vs bacterial (EC 3.2.1.73),
  β-lactamases serine vs metallo (EC 3.5.2.6). *(summary)* → **the most directly usable modern
  positive/negative-control set for "same function, unrelated fold"**; paradigm (iii) pairs are a
  natural *negative* control for pocket similarity (same reaction, different site).

### 2.2 Non-homologous isofunctional enzymes (NISE)
- **Galperin MY, Walker DR, Koonin EV (1998)** Analogous enzymes: independent inventions in enzyme
  evolution. *Genome Res* 8:779–790. doi:10.1101/gr.8.8.779. 105 EC numbers with ≥2 proteins without
  detectable sequence similarity; 34 with distinct folds.
- **Omelchenko MV, Galperin MY, Wolf YI, Koonin EV (2010)** Non-homologous isofunctional enzymes: a
  systematic analysis of alternative solutions in enzyme evolution. *Biol Direct* 5:31.
  doi:10.1186/1745-6150-5-31. **185 EC nodes** with ≥2 structurally unrelated enzyme forms; list in
  supplementary tables (open access, PMC2876114). Caveat: many NISE pairs bind the same substrate
  with entirely different sites, so NISE is a test set for "same ligand, unrelated fold", not a
  guaranteed set of similar pockets.

### 2.3 Same ligand in unrelated proteins: pocket environment diversity
- **Kahraman A, Morris RJ, Laskowski RA, Thornton JM (2007)** Shape variation in protein binding
  pockets and their ligands. *J Mol Biol* 368:283–301. doi:10.1016/j.jmb.2007.01.086. 100 pockets
  binding 9 ligands (incl. ATP, NAD, FAD, heme, glucose…). Pocket shape varies more than ligand
  shape; same ligand in unrelated proteins → often dissimilar pockets. This is the origin of the
  "Kahraman set" benchmark.
- **Kahraman A, Morris RJ, Laskowski RA, Favia AD, Thornton JM (2010)** On the diversity of
  physicochemical environments experienced by identical ligands in binding pockets of unrelated
  proteins. *Proteins* 78:1120–1136. doi:10.1002/prot.22633.
- **Barelier S, Sterling T, O'Meara MJ, Shoichet BK (2015)** The recognition of identical ligands by
  unrelated proteins. *ACS Chem Biol* 10:2772–2784. doi:10.1021/acschembio.5b00683. 62 pairs (116
  complexes, 59 ligands), fold-unrelated proteins with the same ligand: in **29 pairs ligand
  contacts unrelated residues; 14 pairs use different ligand moieties**; only 19 pairs show
  similar environments, and even then residue overlap is rare. Also a ProSPECCTs subset.
  → Strong prior: **same-ligand-different-fold rarely means similar pocket**; true pocket
  convergence is a minority of same-ligand cases.
- **Denessiouk KA, Rantanen VV, Johnson MS (2001)** Adenine recognition: a motif present in ATP-,
  CoA-, NAD-, NADP-, and FAD-dependent proteins. *Proteins* 44:282–291. doi:10.1002/prot.1093.
  Common adenine-recognition motif across different folds.
- **Kinjo AR, Nakamura H (2009)** Comprehensive structural classification of ligand-binding motifs
  in proteins. *Structure* 17:234–246. doi:10.1016/j.str.2008.11.009. PDB-wide clustering of
  binding motifs; many motifs shared across folds (candidate convergence or ancient homology).
- **Ausiello G, Gherardini PF, Marcatili P, Tramontano A, Via A, Helmer-Citterich M (2009)**
  Structural motifs recurring in different folds recognize the same ligand fragments.
  *BMC Bioinformatics* 10:182. doi:10.1186/1471-2105-10-182. Explicitly leaves open convergence vs
  traces of fold ancestry.
- **Smith LJ, Kahraman A, Thornton JM (2010)** Heme proteins — diversity in structural
  characteristics, function, and folding. *Proteins* 78:2349–2368. doi:10.1002/prot.22747. Heme
  binds many unrelated folds — classic multi-origin cofactor.

### 2.4 "Pocket space is small" — the physics explanation
- **Gao M, Skolnick J (2013)** A comprehensive survey of small-molecule binding pockets in proteins.
  *PLoS Comput Biol* 9:e1003302. doi:10.1371/journal.pcbi.1003302. 20,414 non-redundant
  ligand-bound pockets; ~1,000 representative shapes (≈1,315 at APoc PS-score 0.40) cover all;
  similar pockets frequently found in globally dissimilar proteins. *(summary; exact
  cross-fold fraction to be checked in PDF)*
- **Skolnick J, Gao M (2013)** Interplay of physics and evolution in the likely origin of protein
  biochemical function. *PNAS* 110:9344–9349. doi:10.1073/pnas.1300011110. Native pockets are
  covered by ~400 representatives and nearly every native pocket has a significant match in
  *artificial* compact homopolypeptide structures never selected for function → much pocket
  similarity across folds is expected from physics/geometry alone.
- **Skolnick J, Gao M, Roy A, Srinivasan B, Zhou H (2015)** Implications of the small number of
  distinct ligand binding pockets in proteins for drug discovery, evolution and biochemical
  function. *Bioorg Med Chem Lett* 25:1163–1170. doi:10.1016/j.bmcl.2015.01.059.
  → Key confound #2 for us: **geometric degeneracy**. High fingerprint cosine between unrelated
  pockets is the null expectation for generic pocket shapes; "convergence" must exceed a
  shape-matched null (e.g. same pocket size/buriedness bins), and ideally show shared ligand/
  chemistry, not shape alone.

### 2.5 Cross-fold binding-site matches and ancient homology
- **Xie L, Bourne PE (2008)** Detecting evolutionary relationships across existing fold space, using
  sequence order-independent profile–profile alignments. *PNAS* 105:5441–5446.
  doi:10.1073/pnas.0704422105. SMAP finds significant binding-site similarity between different
  folds and interprets several as evolutionary links.
- **Kinnings SL et al. (2009)** Drug discovery using chemical systems biology: repositioning the
  safe medicine Comtan to treat multi-drug and extensively drug resistant tuberculosis.
  *PLoS Comput Biol* 5:e1000423. doi:10.1371/journal.pcbi.1000423. COMT (human) vs InhA
  (M. tuberculosis): unrelated folds, similar SAM/NAD-type pockets, shared ligand (entacapone) —
  a concrete pocket-convergence positive control (note: both are Rossmann-like/nucleotide-binding,
  see 2.6).
- **Totrov M (2011)** Ligand binding site superposition and comparison based on Atomic Property
  Fields: identification of distant homologues, convergent evolution and PDB-wide clustering of
  binding sites. *BMC Bioinformatics* 12(Suppl 1):S35. doi:10.1186/1471-2105-12-S1-S35.
- **Najmanovich R, Kurbatova N, Thornton J (2008)** Detection of 3D atomic similarities and their
  use in the discrimination of small molecule protein-binding sites. *Bioinformatics* 24:i105–i111.
  doi:10.1093/bioinformatics/btn263 (IsoCleft).
- **Konc J, Janežič D (2010)** ProBiS algorithm for detection of structurally similar protein
  binding sites by local structural alignment. *Bioinformatics* 26:1160–1168.
  doi:10.1093/bioinformatics/btq100.

### 2.6 The remote-homology confound (central for this project)
Apparent cross-family pocket similarity is frequently *ancient homology* undetectable by sequence
(and sometimes by fold classification):
- **Lupas AN, Ponting CP, Russell RB (2001)** On the evolution of protein folds: are similar motifs
  in different protein folds the result of convergence, insertion, or relics of an ancient peptide
  world? *J Struct Biol* 134:191–203. doi:10.1006/jsbi.2001.4393.
- **Alva V, Söding J, Lupas AN (2015)** A vocabulary of ancient peptides at the origin of folded
  proteins. *eLife* 4:e09410. doi:10.7554/eLife.09410. 40 ancient peptide fragments shared across
  different folds, many being ligand-binding (e.g. P-loop, Rossmann βαβ, metal-binding).
- **Laurino P et al. (2016)** An ancient fingerprint indicates the common ancestry of Rossmann-fold
  enzymes utilizing different ribose-based cofactors. *PLoS Biol* 14:e1002396.
  doi:10.1371/journal.pbio.1002396.
- **Longo LM et al. (2020)** On the emergence of P-loop NTPase and Rossmann enzymes from a
  Beta-Alpha-Beta ancestral fragment. *eLife* 9:e64415. doi:10.7554/eLife.64415.
  → Nucleotide/phosphate-binding pockets across "different folds" (P-loop vs Rossmann) may share a
  βαβ ancestor; such pairs **must not be counted as convergence** without care.
- **Cheng H, Kim BH, Grishin NV (2008)** Discrimination between distant homologs and structural
  analogs: lessons from manually constructed, reliable data sets. *J Mol Biol* 377:1265–1278.
  doi:10.1016/j.jmb.2007.12.076. Curated homolog/analog sets — methods often confuse them.
- **Nepomnyachiy S, Ben-Tal N, Kolodny R (2017)** Complex evolutionary footprints revealed in an
  analysis of reused protein segments of diverse lengths. *PNAS* 114:11703–11708.
  doi:10.1073/pnas.1707642114. Segment reuse across folds blurs the "different fold ⇒ unrelated"
  assumption.
- **ECOD** explicitly encodes this: its "X-group" (possible homology) level sits above H-groups;
  pairs in the same X-group should be treated as *possibly homologous* (Cheng et al. 2014, §3.4).

**Practical consequence.** A defensible convergence call needs: different HOG/orthogroup **and**
different ECOD X-group (or CATH topology+no HMM–HMM hit, e.g. HHpred/Foldseek E-value above a
stated threshold) **and** pocket located on non-equivalent structural elements (not the same
βαβ/P-loop motif). Pairs failing only the last test are "remote-homology candidates", reported
separately.

### 2.7 AFDB-scale structural universe and pocket atlases (2022–2026)
- **Varadi M et al. (2022)** AlphaFold Protein Structure Database. *Nucleic Acids Res* 50:D439–D444.
  doi:10.1093/nar/gkab1061; **Varadi M et al. (2024)** …in 2024: 214 million sequences.
  *Nucleic Acids Res* 52:D368–D375. doi:10.1093/nar/gkad1011.
- **Akdel M et al. (2022)** A structural biology community assessment of AlphaFold2 applications.
  *Nat Struct Mol Biol* 29:1056–1067. doi:10.1038/s41594-022-00849-w. Includes pocket detection on
  AF2 models: high-confidence regions are about as informative as experimental structures for
  locating known binding sites; apo-like conformations limit some sites.
- **Barrio-Hernandez I et al. (2023)** Clustering predicted structures at the scale of the known
  protein universe. *Nature* 622:637–645. doi:10.1038/s41586-023-06510-w. Foldseek clusters of AFDB
  (~2.3M non-singleton clusters); many "dark" clusters with no annotation; reports clusters with
  remote structural similarity to known families (relevant for HOG-vs-structure discordance).
- **Durairaj J et al. (2023)** Uncovering new families and folds in the natural protein universe.
  *Nature* 622:646–653. doi:10.1038/s41586-023-06622-3.
- **Lau AM et al. (2024)** Exploring structural diversity across the protein universe with The
  Encyclopedia of Domains (TED). *Science* 386:eadq4946. doi:10.1126/science.adq4946.
- **van Kempen M et al. (2024)** Fast and accurate protein structure search with Foldseek.
  *Nat Biotechnol* 42:243–246. doi:10.1038/s41587-023-01773-0.
- **Hekkelman ML, de Vries I, Joosten RP, Perrakis A (2023)** AlphaFill: enriching AlphaFold models
  with ligands and cofactors. *Nat Methods* 20:205–213. doi:10.1038/s41592-022-01685-y. Transplants
  ligands by homology — a homology-based ligand label source (circular for convergence tests!).
- **Wehrspan ZJ, McDonnell RT, Elcock AH (2022)** Identification of Fe-S cluster and Zn binding sites
  within proteomes predicted by AlphaFold2. *J Mol Biol* 434:167377.
  doi:10.1016/j.jmb.2021.167377.
- **Comajuncosa-Creus A, Jorba G, Barril X, Aloy P (2024)** Comprehensive detection and
  characterization of human druggable pockets through binding site descriptors (PocketVec).
  *Nat Commun* 15:7917. doi:10.1038/s41467-024-52146-3.
  >32,000 human pockets (PDB + AF2), >1.2×10⁹ comparisons; finds pocket similarities not detected
  by sequence or global structure. Closest analogue to our fingerprint-cosine approach (human only,
  no orthology analysis).
- **Zillmer H, Walther D (2025)** Towards a comprehensive view of the pocketome universe —
  biological implications and algorithmic challenges. *PLoS Comput Biol* 21:e1013298.
  doi:10.1371/journal.pcbi.1013298. P2Rank on 223,091 AFDB structures from 11 species (E. coli,
  yeast, Arabidopsis, rice, maize, soybean, worm, fly, mouse, human…); ~100k pockets; ProBiS within
  species, DeeplyTough (128-d embeddings) across species. Unique pockets scale **sub-linearly**
  with unique folds (power-law exponent ≈0.40 vs ≈0.88 for randomised networks); largest pocket
  communities are kinase ATP sites; no strong kingdom-specific separation in embedding space.
  *(summary)* — **most similar prior study to ours; it does not use orthology or separate
  ancestry from convergence.**
- **Meng/Moult AFDB pocket-evolution analysis — [unverified]**: searched, no matching paper found.
  Not cited.

---

## 3. Pocket comparison methods and benchmarks

### 3.1 Methods (selection)
| Method | Ref | Type |
|---|---|---|
| SiteAlign | Schalon C et al. (2008) *Proteins* 71:1755–1778. doi:10.1002/prot.21858 | fingerprint/alignment |
| IsoCleft | Najmanovich et al. 2008 (above) | atom graph matching |
| ProBiS | Konc & Janežič 2010 (above) | local structural alignment |
| SMAP | Xie & Bourne 2008 (above) | order-independent profile alignment |
| APoc | Gao M, Skolnick J (2013) *Bioinformatics* 29:597–604. doi:10.1093/bioinformatics/btt024 | pocket alignment + PS-score with P-values |
| eMatchSite | Brylinski M (2014) *PLoS Comput Biol* 10:e1003829. doi:10.1371/journal.pcbi.1003829 | works on models |
| G-LoSA | Lee HS, Im W (2017) *Methods Mol Biol* 1611:97–108. doi:10.1007/978-1-4939-7015-5_8 | local alignment |
| PocketMatch, SiteEngine, KRIPO etc. | reviewed in Ehrt, Brinkjost, Koch (2016) *J Med Chem* 59:4121–4151. doi:10.1021/acs.jmedchem.6b00078 | — |
| DeeplyTough | Simonovsky M, Meyers J (2020) *J Chem Inf Model* 60:2356–2366. doi:10.1021/acs.jcim.9b00554 | learned embedding (TOUGH-M1-trained) |
| PocketVec | Comajuncosa-Creus et al. 2024 (above) | inverse-docking descriptor |
| P2Rank (detection) | Krivák R, Hoksza D (2018) *J Cheminform* 10:39. doi:10.1186/s13321-018-0285-8 | pocket finder |

"PocketShapes" — **[unverified]**: no paper under this name found; not cited.

### 3.2 Benchmarks with ground truth
- **TOUGH-M1** — Govindaraj RG, Brylinski M (2018) Comparative assessment of strategies to identify
  similar ligand-binding pockets in proteins. *BMC Bioinformatics* 19:91.
  doi:10.1186/s12859-018-2109-2. 505,116 positive and 556,810 negative pocket pairs (7,524 targets,
  Fpocket pockets); positives = chemically similar ligands; includes TM-scores (Fr-TM-align) so
  **low-TM positive pairs ("similar ligand, dissimilar global structure") can be extracted**.
  Data: OSF (osf.io/6ngbs). Known issue: DeeplyTough authors note TOUGH-M1 positives can share
  homology; filtering by fold/sequence needed.
- **ProSPECCTs** — Ehrt C, Brinkjost T, Koch O (2018) *PLoS Comput Biol* 14:e1006483.
  doi:10.1371/journal.pcbi.1006483. Ten tailored sets: D1/D1.2 identical sequences, D2 NMR
  ensembles, D3/D4 artificial mutations (physicochemistry/shape), D5 **Kahraman set**, D6
  **Barelier set** (identical ligand, unrelated proteins), D7 literature-validated pairs (115),
  plus decoy sets. Data: doi:10.17877/DE290M-2. D5/D6/D7 are the most relevant
  "convergence-like" positive sets, and D6 documents how *hard* cross-fold same-ligand pairs are.
- **Kahraman set** — from Kahraman et al. 2007 (above); 100 pockets, 9 ligands.
- **Hoffmann set** — Hoffmann B, Zaslavskiy M, Vert J-P, Stoven V (2010) *BMC Bioinformatics* 11:99.
  doi:10.1186/1471-2105-11-99. Extension of Kahraman set with ligand-size-controlled decoys.
- **Vertex set** — Chen Y-C et al. (2016) Prediction of protein pairs sharing common active
  ligands using protein sequence, structure, and ligand similarity. *J Chem Inf Model*
  56:1734–1745. doi:10.1021/acs.jcim.6b00118. Pairs sharing active ligands (ChEMBL-based);
  used as a second test in DeeplyTough.
- **LIGYSIS** — Utgés JS, Barton GJ (2024) Comparative evaluation of methods for the prediction of
  protein–ligand binding sites. *J Cheminform* 16:126.
  doi:10.1186/s13321-024-00923-z. Aggregates biologically relevant ligand sites across all PDB
  structures of a protein (~25k proteins, ~65k distinct sites) — a pocket-*detection* benchmark
  (useful for validating BURROW, not comparison).
- **PLINDER** — Durairaj J et al. (2024) PLINDER: The protein-ligand interactions dataset and
  evaluation resource. *bioRxiv* doi:10.1101/2024.07.17.603955 (preprint; journal version not
  found). Provides pocket/ligand similarity-based splits across the PDB.
- **sc-PDB** — Desaphy J et al. (2015) *Nucleic Acids Res* 43:D399–D404. doi:10.1093/nar/gku928.
- **BioLiP / BioLiP2** — Yang J, Roy A, Zhang Y (2013) *Nucleic Acids Res* 41:D1096–D1103.
  doi:10.1093/nar/gks966; Zhang C, Zhang X, Freddolino PL, Zhang Y (2024) *Nucleic Acids Res*
  52:D404–D412. doi:10.1093/nar/gkad630. Biologically relevant ligand–residue annotations with
  UniProt/EC/GO mapping — the best source to label AFDB pockets with ligands via SIFTS.
- **PDBbind** — Liu Z et al. (2017) *Acc Chem Res* 50:302–309. doi:10.1021/acs.accounts.6b00491
  (affinity data; less relevant here).
- **M-CSA** — Ribeiro AJM et al. (2018) *Nucleic Acids Res* 46:D618–D623. doi:10.1093/nar/gkx1012.
  Catalytic residues + mechanisms; EC-to-multiple-CATH mapping underlies Riziotis et al. 2024.

### 3.3 Positive / negative controls available (summary)
| Control | Source | Expected pocket similarity |
|---|---|---|
| Orthologous pockets (same HOG, conserved site residues) | Ancestra/OMA + BioLiP | high (descent) |
| Same superfamily, different ligand | CATH/ECOD + BioLiP | intermediate (divergence) |
| Convergent catalytic sites, paradigm i (14 cases) | Riziotis 2024, Gherardini 2007 | high despite different folds |
| Same reaction, different mechanism (paradigm iii, 9 cases) | Riziotis 2024; Almonacid 2010 | **low** (negative control) |
| NISE (185 EC nodes) | Omelchenko 2010 | mixed; mostly low |
| Identical ligand, unrelated fold (62 pairs) | Barelier 2015 / ProSPECCTs D6 | mostly low; 19 similar-environment pairs |
| Serine-protease triad folds; carbonic anhydrase α/β/γ | Dodson 1998; Hewett-Emmett 1996 | catalytic sub-site similar |
| COMT vs InhA | Kinnings 2009 | high (cross-fold; but βαβ caveat) |
| P-loop vs Rossmann nucleotide sites | Longo 2020; Laurino 2016 | high — **remote-homology control, not convergence** |
| Shape-matched random pockets / artificial structures | Skolnick & Gao 2013 logic | defines geometric null |

### 3.4 Domain classifications (to define "unrelated")
- **ECOD** — Cheng H et al. (2014) *PLoS Comput Biol* 10:e1003926. doi:10.1371/journal.pcbi.1003926.
  X (possible homology) / H (homology) / T / F levels.
- **CATH 2024** — Waman VP et al. (2024) *J Mol Biol* 436:168551. doi:10.1016/j.jmb.2024.168551.
- **SCOP2** — Andreeva A et al. (2020) *Nucleic Acids Res* 48:D376–D382. doi:10.1093/nar/gkz1064.
- **TED** (CATH-assigned domains on all AFDB) — Lau et al. 2024 (above).
- **InterPro 2025** — Blum M et al. (2025) *Nucleic Acids Res* 53:D444–D456. doi:10.1093/nar/gkae1082.

---

## 4. Orthology resources and the ortholog conjecture

### 4.1 Resources / benchmarks
- **Koonin EV (2005)** Orthologs, paralogs, and evolutionary genomics. *Annu Rev Genet* 39:309–338.
  doi:10.1146/annurev.genet.39.073003.114725.
- **OMA** — Altenhoff AM et al. (2024) *Nucleic Acids Res* 52:D513–D521. doi:10.1093/nar/gkad1020.
  HOGs: Altenhoff AM, Gil M, Gonnet GH, Dessimoz C (2013) *PLoS One* 8:e53786.
  doi:10.1371/journal.pone.0053786; pyHam: Train CM et al. (2019) *Bioinformatics* 35:2504–2506.
  doi:10.1093/bioinformatics/bty994; **FastOMA** — Majidian S et al. (2025) *Nat Methods* 22:269–272.
  doi:10.1038/s41592-024-02552-8.
- **eggNOG 6** — Hernández-Plaza A et al. (2023) *Nucleic Acids Res* 51:D389–D394.
  doi:10.1093/nar/gkac1022.
- **PANTHER** — Thomas PD et al. (2022) *Protein Sci* 31:8–22. doi:10.1002/pro.4218.
- **Quest for Orthologs** — Altenhoff AM et al. (2016) *Nat Methods* 13:425–430.
  doi:10.1038/nmeth.3830; Altenhoff AM et al. (2020) *Nucleic Acids Res* 48:W538–W545.
  doi:10.1093/nar/gkaa308; Nevers Y et al. (2022) *Nucleic Acids Res* 50:W623–W632.
  doi:10.1093/nar/gkac330. QfO reference proteomes overlap heavily with our 46 AFDB proteomes, so
  Ancestra's HOGs can be benchmarked against OMA/PANTHER/eggNOG on the same species.
- **Structure-informed phylogenetics** — Moi D et al. (2025) Structural phylogenetics unravels the
  evolutionary diversification of communication systems in gram-positive bacteria and their
  viruses. *Nat Struct Mol Biol* 32:2492–2502. doi:10.1038/s41594-025-01649-8 (FoldTree; Foldseek 3Di-alphabet
  trees outperform sequence trees for fast-evolving families). Relevant for deep nodes where HOGs
  break.

### 4.2 Ortholog conjecture (are orthologs more functionally similar than paralogs?)
- **Nehrt NL, Clark WT, Radivojac P, Hahn MW (2011)** Testing the ortholog conjecture with
  comparative functional genomic data from mammals. *PLoS Comput Biol* 7:e1002073.
  doi:10.1371/journal.pcbi.1002073. Within-species paralogs appeared *more* similar (GO, expression)
  than orthologs at equal divergence — challenged the conjecture.
- **Altenhoff AM, Studer RA, Robinson-Rechavi M, Dessimoz C (2012)** Resolving the ortholog
  conjecture: orthologs tend to be weakly, but significantly, more similar in function than
  paralogs. *PLoS Comput Biol* 8:e1002514. doi:10.1371/journal.pcbi.1002514. After correcting GO
  annotation biases (same-species/same-paper annotation), orthologs are weakly more similar.
- **Chen X, Zhang J (2012)** The ortholog conjecture is untestable by the current gene ontology but
  is supported by RNA sequencing data. *PLoS Comput Biol* 8:e1002784.
  doi:10.1371/journal.pcbi.1002784.
- **Stamboulian M, Guerrero RF, Hahn MW, Radivojac P (2020)** The ortholog conjecture revisited: the
  value of orthologs and paralogs in function prediction. *Bioinformatics* 36:i219–i226.
  doi:10.1093/bioinformatics/btaa468. Paralogs add predictive value; differences are modest.
  → Lesson for us: (i) annotation-bias confounds analogous to "same lab, same species"
  exist for pockets — e.g. AFDB model quality and pocket-finder behaviour correlate with species
  and family; (ii) compare orthologs vs paralogs **at matched sequence divergence**; (iii) effects
  are expected to be small, so power and controls matter.

### 4.3 Phylogenetic profiles
- **Pellegrini M, Marcotte EM, Thompson MJ, Eisenberg D, Yeates TO (1999)** Assigning protein
  functions by comparative genome analysis: protein phylogenetic profiles. *PNAS* 96:4285–4288.
  doi:10.1073/pnas.96.8.4285. A pocket "type" (cluster of similar fingerprints) can be profiled
  across 46 proteomes; patchy profiles across unrelated HOGs are candidate convergence, but
  horizontal gene transfer (bacteria) and gene loss also produce patchiness.

---

## 5. Statistics: attributing similarity to ancestry vs convergence

- **Felsenstein J (1985)** Phylogenies and the comparative method. *Am Nat* 125:1–15.
  doi:10.1086/284325. Species/gene data are not independent; pairwise similarity counts across
  proteomes are dominated by large families unless corrected.
- **Pagel M (1999)** Inferring the historical patterns of biological evolution. *Nature*
  401:877–884. doi:10.1038/44766 (λ for phylogenetic signal).
- **Blomberg SP, Garland T, Ives AR (2003)** Testing for phylogenetic signal in comparative data.
  *Evolution* 57:717–745. doi:10.1111/j.0014-3820.2003.tb00285.x (K statistic).
- **Revell LJ, Harmon LJ, Collar DC (2008)** Phylogenetic signal, evolutionary process, and rate.
  *Syst Biol* 57:591–601. doi:10.1080/10635150802302427.
- **Stayton CT (2015)** The definition, recognition, and interpretation of convergent evolution, and
  two new measures for quantifying and assessing the significance of convergence. *Evolution*
  69:2140–2153. doi:10.1111/evo.12729. C1–C4 measures: convergence = lineages *closer now than
  their ancestors were*; significance via simulation under Brownian motion on the tree. Directly
  adaptable: reconstruct ancestral pocket fingerprints on HOG trees and test whether two
  unrelated lineages moved *towards* each other.
- **Mahler DL, Ingram T, Revell LJ, Losos JB (2013)** Exceptional convergence on the
  macroevolutionary landscape in island lizard radiations. *Science* 341:292–295.
  doi:10.1126/science.1232392 (SURFACE/OU-shift approach to convergent regimes).
- **Zou Z, Zhang J (2015)** Are convergent and parallel amino acid substitutions in protein evolution
  more prevalent than neutral expectations? *Mol Biol Evol* 32:2085–2096.
  doi:10.1093/molbev/msv091. Much "convergence" is expected under realistic neutral models with
  site-heterogeneous constraints → convergence calls need a matched null, not just a
  similarity threshold.
- **Storz JF (2016)** Causes of molecular convergence and parallelism in protein evolution.
  *Nat Rev Genet* 17:239–250. doi:10.1038/nrg.2016.11.
- **Guillot G, Rousset F (2013)** Dismantling the Mantel tests. *Methods Ecol Evol* 4:336–344.
  doi:10.1111/2041-210x.12018. (Partial) Mantel tests between similarity and phylogenetic
  distance matrices have inflated type-I error under autocorrelation — avoid as the main test.
- **Gherardini 2007 / Riziotis 2024** define convergence operationally as same function + different
  fold (CATH/SCOP) + 3D active-site superposition; Galperin/Omelchenko as same EC + no detectable
  sequence similarity (+ different fold); Barelier as same ligand + different fold. None
  partitions a global similarity distribution.

**How "fractions" have been reported (closest available numbers):**
- 15% of 3-digit EC groups contain mechanistic analogues (Gherardini 2007).
- 185 EC nodes have ≥2 unrelated forms (Omelchenko 2010); ~59% of M-CSA same-EC pairs are
  analogous (different CATH) vs ~41% homologous (Riziotis 2024; *(summary)*, refers to pairs in
  their filtered M-CSA set, not to the enzyme universe).
- Of 62 same-ligand cross-fold pairs, 19 (~31%) have similar binding environments (Barelier 2015).
- Pocket space has ~400–1,300 representative shapes (Skolnick & Gao 2013; Gao & Skolnick 2013),
  implying high background cross-fold similarity.
- Unique pockets scale with unique folds with exponent ≈0.4 (Zillmer & Walther 2025).
No published study we found reports "fraction of all pocket-pair similarity explained by
orthology vs convergence" at proteome scale.

---

## Gaps and what would be new here

1. **No proteome-scale partition of pocket similarity into descent vs convergence.** Prior work
   counts convergent *cases* (enzymes, EC groups) or catalogues pocket space (Skolnick, Zillmer,
   PocketVec) without an orthology frame. Combining HOGs (Ancestra) with pocket fingerprints over 46
   proteomes is new.
2. **Pocket conservation along orthology at scale.** No study we found quantifies how pocket
   fingerprints decay with ortholog divergence (time / sequence identity) across many families,
   nor contrasts orthologs vs in-paralogs for pockets (ortholog conjecture at the pocket level).
3. **Explicit remote-homology stratification.** Most cross-fold pocket-similarity papers predate
   AFDB/TED/Foldseek; we can label every candidate convergent pair by ECOD X-group / Foldseek /
   HMM evidence and report "convergent", "remote-homology candidate", "geometric-null" separately.
4. **Null model for geometric degeneracy.** Skolnick & Gao showed degeneracy but did not supply a
   per-pair null; a size/shape-matched null for fingerprint cosine is needed and would be a
   methodological contribution.
5. **Tree-based convergence test for pockets** (Stayton-style: lineages closer than their
   reconstructed ancestors) has, to our knowledge, not been applied to binding pockets.
Risks: AFDB apo conformations, pocket-finder recall (Zillmer: 52% recall with P2Rank), ligand labels
coming from homology transfer (AlphaFill / BioLiP→UniProt) which would bias towards descent.

---

## Datasets usable for this project

Licences: from DATA.md where already recorded; otherwise marked *(check)*. Sizes approximate.

| Name | What it gives | URL | Licence | Size |
|---|---|---|---|---|
| AFDB proteomes (v4/v6) | predicted structures, 46 proteomes | alphafold.ebi.ac.uk | CC BY 4.0 | local copy |
| AFDB Foldseek clusters | structural clusters across AFDB (Barrio-Hernandez 2023) | afdb-cluster.steineggerlab.workers.dev | CC BY 4.0 | ~GBs |
| TED | CATH-labelled domains for all AFDB | zenodo.org/records/13908086 | CC BY 4.0 | ~20 GB (full) |
| ECOD | X/H/T/F hierarchy incl. possible homology | prodata.swmed.edu/ecod | *(check)* | ~1 GB |
| CATH 2024 | superfamily/topology | cathdb.info | CC BY 4.0 *(check)* | ~GBs |
| InterPro / Pfam | families, clans | ebi.ac.uk/interpro | CC0 *(check)* | ~GBs |
| BioLiP2 | biologically relevant ligand sites, UniProt/EC/GO mapped | zhanggroup.org/BioLiP | academic use, no explicit licence | ~1 GB |
| SIFTS | PDB↔UniProt residue mapping | ebi.ac.uk/pdbe/docs/sifts | CC0 *(per DATA.md)* | ~100 MB |
| M-CSA | catalytic residues, mechanisms, EC | ebi.ac.uk/thornton-srv/m-csa | CC BY 4.0 | ~1k entries |
| Riziotis 2024 convergent set | 34 curated convergent pairs/triplets, 23 EC | doi:10.1111/febs.17332 (supp.) | journal *(check)* | small |
| Omelchenko 2010 NISE | 185 EC nodes with unrelated enzyme forms | PMC2876114 supp. | CC BY 2.0 *(check)* | small |
| Barelier 2015 / ProSPECCTs D6 | 62 same-ligand cross-fold pairs | doi:10.17877/DE290M-2 | *(check)* | small |
| ProSPECCTs (D1–D7) | binding-site comparison benchmarks | agkoch.de / doi:10.17877/DE290M-2 | *(check)* | <1 GB |
| TOUGH-M1 | 505k pos / 557k neg pocket pairs, with TM-scores | osf.io/6ngbs | *(check)* | ~10 GB *(check)* |
| Vertex set | pairs sharing active ligands | via DeeplyTough repo (github.com/BenevolentAI/DeeplyTough) | *(check)* | small |
| Kahraman / Hoffmann sets | 100 pockets / 9 ligands (+decoys) | via ProSPECCTs D5 | *(check)* | small |
| LIGYSIS | aggregated biological ligand sites (detection benchmark) | compbio.dundee.ac.uk/ligysis | *(check)* | ~GBs |
| PLINDER | PDB protein–ligand systems with similarity splits | plinder.sh | Apache-2.0 *(check)* | ~100s GB |
| sc-PDB | druggable binding sites | bioinfo-pharma.u-strasbg.fr/scPDB | *(check)* | ~1 GB |
| OMA | HOGs, pairwise orthologs, GO | omabrowser.org | CC BY 4.0 | ~10s GB |
| QfO reference proteomes + benchmark | orthology benchmarking | orthology.benchmarkservice.org | CC BY 4.0 *(check)* | ~GBs |
| PANTHER / eggNOG 6 | alternative orthology/families | pantherdb.org / eggnog6.embl.de | *(check)* | ~GBs |
| UniProt ref. proteomes | sequences/annotations for 46 proteomes | rest.uniprot.org | CC BY 4.0 | ~1 GB |

---

## Reference verification log
`results/literature/crossref_verification.tsv` holds the Crossref top hit for every key above
(rerun: `python scripts/literature/verify_refs.py`). Not found / not cited: "Meng/Moult AFDB pocket
analysis", "PocketShapes". Preprint-only: PLINDER. Volume/page numbers were cross-checked against Crossref metadata
(2026-10-28); Fitch 1970 end page not in Crossref.
