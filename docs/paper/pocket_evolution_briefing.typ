// Research briefing (paper length) for a broad scientific audience. Built by scripts/briefing/build_paper.py.
// Every number is transcribed from REPORT.md v5, CLAIMS.md (claim IDs in brackets), results/*/SUMMARY or
// VERIFICATION files, results/a4/af3/af3_timing.tsv and git timestamps. References were checked against Crossref
// (results/literature/crossref_verification.tsv, plus seven method references checked on 2026-10-30).
#set document(title: "Descent or convergence? Pocket evolution across 46 proteomes, studied by AI agents")
#set page(paper: "a4", margin: (x: 2.1cm, top: 2cm, bottom: 2cm), numbering: "1",
  footer: context [#set text(7.5pt, fill: luma(110)); Pocket evolution · agentic research briefing · 30 Oct 2026 #h(1fr) #counter(page).display()])
#set text(font: ("Libertinus Serif", "New Computer Modern"), size: 10pt, lang: "en")
#set par(justify: true, leading: 0.58em, spacing: 0.9em)
#set heading(numbering: "1.1")
#show heading.where(level: 1): it => block(above: 1.5em, below: 0.7em, text(13pt, weight: "bold", fill: rgb("#1d4f5c"), it))
#show heading.where(level: 2): it => block(above: 1.1em, below: 0.5em, text(10.5pt, weight: "bold", fill: rgb("#1d4f5c"), it))
#show figure.caption: it => align(left, text(8.5pt)[#strong[#it.supplement #context it.counter.display(it.numbering).] #it.body])
#set figure(gap: 0.6em)
#show figure: set block(above: 1.2em, below: 1.2em)
#set table(stroke: (x, y) => if y == 0 { (bottom: 0.6pt) } else { (bottom: 0.25pt + luma(200)) }, inset: (x: 5pt, y: 4pt))
#show table.cell.where(y: 0): set text(weight: "bold", size: 8.5pt)
#show table: set text(size: 8.8pt)
#show table: set par(justify: false)

#let accent = rgb("#1d4f5c")
#let box-note(title, body, c: accent) = block(width: 100%, fill: c.lighten(92%), stroke: (left: 2.5pt + c), inset: (x: 9pt, y: 8pt), radius: (right: 3pt))[
  #text(weight: "bold", fill: c, title) #v(0.1em) #set text(9.2pt); #body]
#let tag(t, c) = box(fill: c.lighten(82%), inset: (x: 3pt, y: 1.5pt), radius: 2pt, baseline: 1pt, text(7pt, weight: "bold", fill: c.darken(25%), t))
#let pre = tag("pre-registered", rgb("#2a6fcf"))
#let ph = tag("post hoc", rgb("#b8640a"))
#let ex = tag("exploratory", rgb("#6b46b8"))
#let stage(t, sub, c: accent) = box(width: 100%, fill: c.lighten(88%), stroke: 0.5pt + c.lighten(40%), radius: 3pt, inset: 5pt,
  align(center)[#text(8.5pt, weight: "bold", t) \ #text(7.5pt, sub)])

// ---------------------------------------------------------------- title
#align(left)[
  #text(8.5pt, fill: accent, weight: "bold", tracking: 0.08em)[RESEARCH BRIEFING · COMPUTATIONAL EVOLUTIONARY BIOLOGY · AGENTIC SCIENCE]
  #v(0.2em)
  #text(19pt, weight: "bold")[Descent or convergence? How binding pockets evolve across 46 proteomes, in a study planned and run by AI agents]
  #v(0.4em)
  #text(9.5pt)[Prepared by the AI principal-investigator agent (Claude) with AI sub-agents for implementation, independent verification and review · 30 October 2026 · *Not reviewed by a human scientist.*]
]
#v(0.4em)

#box-note("Summary")[
Proteins bind small molecules in pockets. When two proteins have similar pockets, the similarity can be inherited from a common ancestor (_descent_) or arise separately in unrelated proteins (_analogy_, the broad sense of convergence). We asked how these two sources share the pocket universe, using 1.78 million predicted pockets on 453,269 AlphaFold models from 46 species, an orthology map, and experimental ligand labels. The whole project, from study design to this briefing, was carried out by AI agents in about 17 hours between the first and the last analysis commit, with a pre-registration, independent re-implementation of every headline number, and agent reviewers. What we found:
- *Pockets descend by orthology.* 37.5 % of pockets reappear at the aligned position in one-to-one orthologs, against 0.6 % for a shifted-alignment control; the method's own ceiling is 64 %. Matched pockets keep their shape.
- *Analogy is real but small.* In unrelated proteins, very similar small-molecule pockets share a ligand class 6.8 times more often than expected (95 % CI 3.6–13.1), mostly for rigid cofactors and metals (heme, Fe–S, Ca²⁺, Zn²⁺, SAM, PLP). The larger pre-registered effect is 84 % ribosomal protein–RNA surfaces.
- *By fingerprint, a pocket's closest match is often in an unrelated protein (51 %).* Stress tests with methods that share nothing with the fingerprint show that this is partly a limit of the fingerprint and of sparse species sampling: direct 3D superposition moves the closest match toward homologs (36 % → 46–51 %).
- *As an exercise in agentic science*, pre-registration and independent verification worked: they caught bugs, overstatements and one failed prediction. Time estimates, timestamps and status labels were the agents' weak points.
]

// ---------------------------------------------------------------- 1
= Why ask this question

Most enzymes and receptors act through a pocket: a cavity on the protein surface lined by a few dozen residues that holds a ligand. Pocket similarity is used every day to guess the function of uncharacterised proteins and to predict off-target effects of drugs. Those predictions rest on an unstated assumption about _why_ two pockets are similar.

There are two broad answers. Two pockets can be similar because both proteins inherited the pocket from a common ancestor. This is _homology_, and when the two genes were separated by a speciation event they are _orthologs_. Alternatively, pockets in unrelated proteins can become similar independently, because the physics of binding a given ligand allows only a few good solutions. Biologists call this _analogy_; in the strict sense, _convergent evolution_ means that lineages became more similar over time (Doolittle 1994; Stayton 2015). Classic examples are the Ser-His-Asp catalytic triad, which arose on at least four protein folds (Buller & Townsend 2013), and the two unrelated classes of aminoacyl-tRNA synthetases. Systematic surveys found convergent active sites to be "not rare" (Gherardini et al. 2007; Riziotis et al. 2024). Skolnick and Gao (2013) went further and argued that the space of ligand-binding pockets is small, so that many unrelated proteins must share similar pockets.

These studies worked with a few thousand experimental structures. AlphaFold now provides models for whole proteomes (Varadi et al. 2024), and pocket finders and learned pocket fingerprints can be run on all of them. That makes a census possible: for every pocket in many species, is its most similar pocket in a relative or in an unrelated protein, and does analogy show up as shared ligands? We set four questions:

+ *Descent.* Do pockets persist at the same position in orthologs, more than in paralogs (genes related by duplication) or by chance?
+ *Convergence.* Do similar pockets in unrelated proteins bind the same kind of ligand more often than chance?
+ *Extent.* How many independent cases are there, and of what kind?
+ *Share.* What fraction of pocket similarity reflects shared ancestry, and what fraction does not?

#box-note("Terms used in this briefing")[
#set par(justify: false)
#grid(columns: (auto, 1fr), column-gutter: 8pt, row-gutter: 5pt,
  [*Pocket, site*], [A cavity predicted on a protein structure. Overlapping pockets of one protein are merged into one _site_, the unit of analysis.],
  [*Fingerprint, cosine*], [A pocket summarised as a list of 384 numbers describing its shape and chemistry. The similarity of two pockets is the cosine of their fingerprints: 1 for identical, near 0 for unrelated shapes.],
  [*Ortholog, paralog*], [Genes in different species descended from one ancestral gene by speciation (orthologs), or by gene duplication (paralogs). Both are _homologs_.],
  [*Remote homolog*], [Proteins whose common ancestry is detectable only through family databases or structure search, not through orthology inference.],
  [*Unrelated*], [No evidence of common ancestry in any of eight annotation sources or in a structure search. Ancient homology can never be fully excluded.],
  [*Analogy*], [Similar pockets in unrelated proteins. "Ligand-supported" when both bind the same class of ligand.],
  [*Nearest neighbour*], [For a given pocket, the most similar pocket in any other protein.],
  [*τ (tau)*], [The similarity threshold: the cosine exceeded by only 0.1 % of random pairs of unrelated pockets (τ = 0.783).],
  [*Odds ratio (OR)*], [How much more likely an outcome is in one group than another; 1 means no difference.],
  [*Pre-registration*], [Writing down hypotheses, thresholds and analyses before seeing the data, so that results cannot steer the choices.],
)]

// ---------------------------------------------------------------- 2
= How the study was run: agentic science

The project was an experiment in two senses. Besides the biological question, it tested whether AI agents can carry out a computational biology study to a standard a scientist would accept. One _principal-investigator_ (PI) agent received a two-page brief (the task, four tools, data locations and rules for reproducibility) and ran the project on a computing cluster with four 24-GB GPUs, without root access and without a human in the loop. The PI agent planned the work, wrote the design, delegated implementation to sub-agents, decided what to do with results, and wrote the reports. The human user only extended the time budget twice and asked for this write-up.

The PI agent adopted practices that guard human science against self-deception (Figure 1):
- *Design review.* Agent reviewers with assigned roles (statistician, evolutionary biologist, data and compute, external PI, "agent failure modes") critiqued the design in two rounds before any data were analysed.
- *Pre-registration.* Hypotheses, thresholds, random seeds and estimands were frozen in a file (PREREG.md) before any similarity-by-relationship table was computed. Later changes went to a time-stamped deviations log. Four addenda were added later, each before its own computation.
- *Independent verification.* Every headline number was re-computed by a separate agent that was given the task but not allowed to read the original code. 13 verification reports were produced.
- *A claims ledger.* Each claim (C1–C22) lists its number, source file, script and what the verifier checked.
- *Review of results.* Two further review rounds and a release audit compared about 440 numbers in the report with their source files.

#figure(
  block(width: 100%, inset: 4pt)[
    #set text(8pt)
    #grid(columns: (1fr, 0.12fr, 1fr, 0.12fr, 1fr, 0.12fr, 1fr), align: horizon,
      stage("Brief", "task, tools, data, rules"), [→],
      stage("Design + 2 review rounds", "DESIGN.md; 5 reviewer roles"), [→],
      stage("Pre-registration", "PREREG.md frozen 28 Oct 21:20"), [→],
      stage("Analysis by sub-agents", "A1–A4; toy tests first"),
    )
    #v(4pt)
    #grid(columns: (1fr, 0.12fr, 1fr, 0.12fr, 1fr, 0.12fr, 1fr), align: horizon,
      stage("Briefing + web page", "this document", c: rgb("#6b46b8")), [←],
      stage("Stress test of novel claim", "Addenda B–D; V1–V3b", c: rgb("#6b46b8")), [←],
      stage("Report + audits", "REPORT v1–v5; release audit"), [←],
      stage("Independent verification", "re-implementation, no code reading"),
    )
    #v(3pt)
    #align(center, text(7.5pt, fill: luma(90))[Running records: RESEARCH_TREE.md (decisions), DEVIATIONS.md (changes with time and reason), CLAIMS.md (claims ledger), LESSONS.md (process rules)])
  ],
  caption: [*How the project was organised.* One PI agent planned and decided; sub-agents implemented, verified and reviewed. Purple: work done after the user extended the budget. Git timestamps: first commit 28 Oct 17:05, main analysis complete 29 Oct 01:28, stress test 08:22–10:11.],
)

// ---------------------------------------------------------------- 3
= Step 1: Building the pocket universe

*Structures and pockets.* We used the predicted structures of 46 reference proteomes in the AlphaFold database (version 6): 14 bacteria, one archaeon and 31 eukaryotes, from human and mouse to plants, fungi, parasitic worms and protists. A pocket atlas had already been computed on them with two tools from the same developers. *BURROW* finds pockets by placing a 1-Å grid in the solvent around the protein, scoring each grid point for buriedness and chemistry with gradient-boosted trees, and grouping high-scoring points. It finds about 70 % of known ligand sites in AlphaFold models. Pockets in low-confidence regions of the model were removed. *pocketcompare* converts each pocket into a 384-number fingerprint. It first computes 627 hand-designed features (histograms of atom types in the cavity, distances between atom types, shape moments, lining chemistry) and then compresses them with a learned linear projection. The projection was trained to place pockets that bind the same ligand close together, with homologous pairs masked during training, and no sequence or fold information enters the fingerprint. On an external benchmark of ligand-sharing pockets in unrelated proteins (TOUGH-M1; Govindaraj & Brylinski 2018) it reaches a ROC-AUC of 0.70, which is useful but far from perfect.

The atlas contains 1,788,750 pockets on 453,269 proteins. Pockets of the same protein that share at least half of their lining residues were merged into 1,781,400 _sites_. For every pocket we computed its 200 most similar pockets by exact search on the GPUs (checked against brute force on 200 random queries, with no differences).

*Ligand labels.* A site was labelled with a ligand class when at least three of its lining residues contact that ligand in an experimental structure (BioLiP2, via the SIFTS mapping of PDB to UniProt) or carry an experimentally supported UniProt binding annotation. Ligands were grouped into classes (heme, FAD, PLP, Zn²⁺ …) by a script; ions such as sodium, phosphate, sulfate, glycerol and other crystallisation additives were excluded. Only 8,743 sites (0.49 %) carry such a label. Labels inferred by similarity were deliberately not used, because they are themselves transferred along homology and would make the analysis circular.

*The similarity threshold.* No validated cutoff for "similar pockets" exists. We defined τ from the data: among 15.4 million random pairs of pockets in unrelated proteins, 0.1 % exceed a cosine of 0.783. τ controls false calls of analogy. It is strict for descent, which matters later.

#figure(
  block(width: 100%)[
    #set text(8pt)
    #grid(columns: (1fr, 0.1fr, 1fr, 0.1fr, 1fr, 0.1fr, 1fr, 0.1fr, 1fr), align: horizon,
      stage("AlphaFold models", "46 proteomes · 453,269 proteins"), [→],
      stage("BURROW pockets", "1,788,750 → 1,781,400 sites"), [→],
      stage("pocketcompare fingerprints", "384 numbers; cosine; top-200 neighbours"), [→],
      stage("Relationship of each pair", "Ancestra/OMA + 8 homology sources + Foldseek"), [→],
      stage("Ligand labels", "experimental only; 8,743 sites"),
    )],
  caption: [*Data pipeline.* Each box was produced by a script in the repository; data versions and checksums are listed in DATA.md.],
)

// ---------------------------------------------------------------- 4
= Step 2: Deciding who is related to whom

The core of the study is a classification of every pair of proteins into a relationship class. Orthologs and paralogs came from *Ancestra*, an orthology tool that clusters proteins into families and then reconstructs ancestral gene sets along the species tree, separating genes split by speciation (orthologs) from genes split by duplication (paralogs). We ran it on all 552,810 proteins of the 46 species; it called 6.5 million ortholog pairs.

The pre-registration included a quality gate: if Ancestra agreed poorly with the established OMA orthology database (Altenhoff et al. 2024), all descent analyses would be repeated with OMA orthologs. The gate failed (precision 0.13 against OMA groups; 0.93 for human–mouse one-to-one pairs). Part of the disagreement is built into the comparison, because OMA groups hold at most one gene per species. As planned, every descent result is reported with both sources. They agree in direction, and OMA gives larger effects.

Beyond orthology, a pair is called a *remote homolog* if the two proteins share a family or superfamily in any of PANTHER, eggNOG, Pfam clans, SUPERFAMILY, Gene3D, ECOD, CATH or AlphaFold-database structure clusters, or if the structure-search tool Foldseek (van Kempen et al. 2023) finds a significant hit. A pair is called *same fold, unclear* if the proteins share only a fold-level classification. It is *unrelated* only when none of these apply and both proteins are annotated; otherwise it is *undetermined*. The rules favour homology: when in doubt, a pair is not called unrelated. Known homolog pairs that annotation can miss (for example protein kinases and ATP-grasp enzymes) served as a check.

One plan failed. An all-against-all Foldseek search of 453,269 structures was estimated at 8.7 hours from a sample; in practice it would have taken about 19 hours, so it was stopped. The pre-registered fallback was used instead: every pair called unrelated in the key analyses received an individual Foldseek check. Of 814,600 unrelated nearest-neighbour pairs, 0.05 % showed hidden structural homology.

// ---------------------------------------------------------------- 5
= Step 3: Do pockets descend by orthology? #pre

*Logic.* If pockets are inherited, a pocket in one protein should reappear at the aligned position in its ortholog. We aligned the sequences of ortholog pairs (Needleman & Wunsch 1970), mapped each site's lining residues through the alignment, and called the site _retained_ if a site in the partner overlapped the mapped residues (Jaccard index ≥ 0.3). Two controls give the chance level: the same alignment shifted by 20 residues, and unrelated proteins of matched length.

*The ceiling.* Pocket calling on two independent models is noisy, so even identical proteins do not reproduce all pockets. We measured this _detection ceiling_ on orthologs with at least 95 % sequence identity: 64 % of sites are retained. (A human protein modelled in two overlapping fragments re-detects only 55 % of its pockets.) Much apparent pocket loss is therefore measurement noise, not evolution.

#figure(
  table(columns: (1fr, auto), align: (left, right),
    table.header[Pair set][Sites retained at the aligned position],
    [One-to-one orthologs (Ancestra)], [0.375 [0.368, 0.382]],
    [Orthologs in OMA groups], [0.435 [0.427, 0.441]],
    [Ceiling: orthologs ≥ 95 % identical], [0.642 [0.633, 0.651]],
    [Control: alignment shifted by 20 residues], [0.0063],
    [Control: unrelated proteins of matched length], [0.0028],
  ),
  caption: [*Pocket retention in orthologs* [C1]. Brackets: 95 % confidence intervals from 1,000 bootstrap resamples of protein families.],
)

*Results.* Pockets are retained in orthologs about 60 times more often than chance, which answers question 1 clearly. Relative to the ceiling, orthologs retain 58 % of sites. Retention falls with evolutionary distance, from 0.54 for species in the same genus to 0.31 between bacteria and eukaryotes, and almost all of this decline is explained by falling sequence identity (Figure 3). Retained pockets also keep their shape: the median cosine of matched ortholog sites is 0.70, against 0.12 for random pairs, and the matched site is the partner's most similar site in 82 % of cases [C3, C4].

*A weaker result than planned.* The pre-registered hypothesis was that orthologs retain more pockets than paralogs at the same sequence identity. They do (odds ratio 2.57 [2.35, 2.81]), but a check added after seeing this result showed it is partly an artefact: many highly identical paralogs are fragments or short isoforms. For pairs of similar length the difference shrinks to an odds ratio of 1.26 [1.19, 1.33], and it varied between 1.26 and 1.87 with the sampling scheme, which the independent verifier discovered [C2]. We report the pre-registered number and the correction side by side. The safe conclusion is that position and shape of pockets follow sequence divergence. The "ortholog conjecture" that orthologs conserve function better than paralogs gets only weak support here, much as in studies of functional annotations (Nehrt et al. 2011; Altenhoff et al. 2012; Stamboulian et al. 2020).

#figure(image("/figures/fig1_descent.png", width: 100%),
  caption: [*Pockets persist along orthology.* (a) Fraction of sites retained by sequence identity; (b) the same for pairs of similar length; (c) by the taxonomic rank at which the two species split. Blue/green: orthologs; orange: paralogs in different species; dashed: detection ceiling; dotted: controls.])

// ---------------------------------------------------------------- 6
= Step 4: How common is each relationship? #pre

*Logic.* Descent can be strong for each ortholog pair and still be rare in the pocket universe as a whole, because unrelated proteins vastly outnumber relatives. Reviewers of the design pointed out that counting all similar pairs is dominated by this base rate, so the primary measure became the _nearest-neighbour view_: for each of the 1.78 million sites, take the most similar site in any other protein and record how the two proteins are related.

*Results.* The nearest neighbour is homologous for 35 % of sites (ortholog 15.6 %, paralog 14.8 %, remote homolog 4.1 %, same fold 0.8 %), unrelated for 51 % and undetermined for 14 % (Figure 4a) [C7]. A random partner of the same pocket size is homologous only about 4 % of the time, so homologs are strongly enriched among nearest neighbours, yet they are a minority. Pairs of orthologous sites are 21 times (Ancestra) to 39 times (OMA) more likely than unrelated pairs to exceed τ [C5]. Descent dominates where the signal is strongest: ligand-bound pockets have homologous nearest neighbours 69 % of the time, and pairs with cosine above 0.9 are 63 % homologous [C12].

The most surprising observation was this: for sites that have a conserved, aligned counterpart in a one-to-one ortholog, that counterpart is the nearest neighbour only 9 % of the time, although its median cosine is a high 0.71 [C15]. Each pocket has on the order of a thousand unrelated pockets above τ, and one of them usually scores a little higher. We first interpreted this as "crowded pocket space", in line with Skolnick and Gao's proposal. Because it was the most novel claim, it was later put under a dedicated stress test (Step 7), which weakened it.

#figure(image("/figures/fig2_how_common.png", width: 100%),
  caption: [*How common is each relationship?* (a) Relationship of each site's nearest neighbour in another protein, compared with random partners. (b) How much more likely pairs of each class are to exceed τ than unrelated pairs, at three thresholds.])

// ---------------------------------------------------------------- 7
= Step 5: Is there convergence? Testing analogy with ligands

*Logic.* Similar pockets in unrelated proteins could be functional analogs or coincidences of shape. If they are analogs, they should bind the same kind of ligand more often than less similar pairs do. Among unrelated pairs of sites that both carry experimental ligand labels (34.7 million pairs), we compared the chance of sharing a ligand class above and below τ. The comparison was stratified by pocket size and pocket-finder score (Mantel–Haenszel odds ratio; Mantel & Haenszel 1959), because large, deep pockets might be both more similar and more often ligand-bound. Two controls were pre-registered: the same test with a similarity based only on pocket size, and the same test with ligand labels shuffled among sites.

*Results.* The pre-registered test gave a large effect: odds ratio 15.5 [9.7, 24.5], with both controls near 1 (size only 1.01; shuffled 0.93) [C8]. Inspection showed that 84 % of the shared-ligand pairs were ribosomal proteins whose shared "ligand" is ribosomal RNA. These proteins belong to one molecular machine that arose once, bind one RNA partner, and may include ancient homologs that annotation misses (Alva et al. 2015). We kept 15.5 as the pre-registered number but do not count it as pocket analogy. Restricted to small molecules, the effect is smaller and more meaningful: 976 of 2,232 very similar unrelated pairs share a ligand class, against 225 expected, an odds ratio of 6.8 [3.6, 13.1]; the size-only control gives 0.93 [0.74, 1.18] #ph [C9]. Without ribosomal proteins the all-ligand odds ratio is 3.2.

*Extent.* Grouping events so that a family counts once leaves 119 independent small-molecule events, about 30 effective families [C18]. They concentrate on rigid cofactors and metals: iron–sulfur clusters, heme, calcium, zinc, S-adenosylmethionine (SAM) and pyridoxal phosphate (PLP), where the chemistry of the ligand constrains the shape of the pocket. Among labelled sites, the nearest labelled neighbour reflects descent in 44 % of cases and ligand-supported analogy in 10 % (5 % outside the ribosome); 43 % remain unexplained #ex [C11].

#figure(image("/figures/fig3_e3.png", width: 88%),
  caption: [*Analogy among unrelated pockets.* (a) Odds of sharing a ligand class for very similar vs less similar unrelated pairs. Blue: pre-registered test and threshold variants, dominated by ribosomal proteins; green: post-hoc restrictions to small molecules and to non-ribosomal proteins; grey: controls. (b) The same per ligand class; the effect is carried by cofactors and metals.])

// ---------------------------------------------------------------- 8
= Step 6: Case studies, co-folding and failed positive controls

*Five case studies.* One event per ligand class was chosen among pairs in which each pocket is conserved in a distant ortholog, so both pockets are old within their own lineage. A sub-agent examined each pair against crystal structures, and a second agent independently reproduced every structural number (Table 2). In none of the five did we find evidence of common ancestry. That does not prove independent origin.

#figure(
  table(columns: (auto, auto, 1fr), align: (left, center, left),
    table.header[Case (ligand)][Cosine · TM-score][What the structures show],
    [Human BCAT2 vs _M. tuberculosis_ cysM (PLP)], [0.88 · 0.25], [Two different PLP folds. Superposing the cofactor aligns the catalytic lysine's amine and the phosphate-binding helix, but the lysine approaches from opposite faces. Clearest mechanistic analogy of the five.],
    [_M. tuberculosis_ endonuclease IV vs human glyoxalase II (Zn²⁺)], [0.88 · 0.34], [TIM barrel vs metallo-β-lactamase fold; both have His-rich sites with a carboxylate bridging two zinc ions. A known generic convergence.],
    [Arabidopsis CKX7 vs _P. aeruginosa_ dauA (FAD)], [0.91 · 0.30], [The two pockets hold different parts of FAD. Largely a coincidence of generic glycine-rich pockets.],
    [_P. aeruginosa_ ccpA vs human β-globin (heme)], [0.89 · 0.35], [Both bury heme in an all-α hydrophobic pocket; the iron ligands differ. A known analogy.],
    [Human PLEKHA8 vs SPHK1 (sphingolipid)], [0.86 · 0.24], [All-α vs β-sandwich domains forming similar hydrophobic tunnels. Shape-driven.],
  ),
  caption: [*Case studies* (TM-score below 0.5 indicates different folds; no Foldseek hit in any case).],
)

#figure(image("/results/a4/pocket_chemistry.png", width: 100%),
  caption: [*Lining chemistry of the five cases.* Residue classes in each pocket (site A, site B) and among residues that contact the ligand in crystal structures. Heme and lipid pockets match closely in chemistry; the zinc sites consist of histidines and carboxylates.])

*Co-folding with AlphaFold 3.* As an orthogonal check, AlphaFold 3 (Abramson et al. 2024) predicted each protein together with its shared ligand and with a decoy ligand of similar size from another class: 12 jobs, each with 2 random seeds × 5 samples. The pre-registered success rule required the shared ligand to land in the predicted pocket and the decoy to do worse. Only the lipid case passed on both proteins. For PLP, one protein passed; in the other, AlphaFold 3 placed PLP in the crystallographic cofactor pocket next to, not inside, the pocket our pipeline had defined. For zinc the decoy (Mg²⁺) behaved identically, so the test was uninformative [C17]. All comparison structures predate AlphaFold 3's training cutoff, so agreement may reflect memorisation. The runs took about 2 minutes per seed for a 512-token input on the available 2018-generation GPUs, roughly an order of magnitude slower per token than the A100 timings in the AlphaFold 3 documentation; all 12 jobs finished in 36 minutes on four GPUs.

*Positive controls that failed.* The pre-registered positive control for analogy was the textbook case: class I and class II aminoacyl-tRNA synthetases, which activate amino acids with ATP on unrelated folds. None of 1,122 class I–class II pairs exceeded τ [C10]. A diagnosis showed why: the pocket finder does capture the active sites (a median of 78–100 % of catalytic residues fall inside one site), but these are large clefts, and the two classes bind ATP in different conformations with different architectures. A second, post-hoc control on Ser-His-Asp triad proteases (chymotrypsin, subtilisin, α/β-hydrolases and SGNH hydrolases) gave the same answer: pairs across folds are no more similar than random, except chymotrypsin vs subtilisin, which sit high in the null distribution but rarely pass τ [C16]. These cases converged in _chemistry_, a constellation of a few residues, not in pocket _shape_. They were poorly chosen controls for a shape descriptor; we report them as results rather than tuning the method until they pass.

#figure(image("/figures/fig4_controls.png", width: 100%),
  caption: [*Named control panels.* For each panel of protein pairs, the fingerprint cosine as a percentile of random unrelated pairs; dashed lines mark τ at the 99th and 99.9th percentiles. Blue: known convergence; green: same cofactor on different folds; grey: same reaction, different mechanism; orange: known homologs that annotation might miss.])

// ---------------------------------------------------------------- 9
= Step 7: Stress-testing the most novel claim

The result that most departed from expectation was that a conserved ortholog pocket is usually outranked by an unrelated one (Step 4). There is an obvious alternative explanation: the learned fingerprint may simply not resolve pockets finely enough, so that many unrelated pockets look alike _to the fingerprint_ without being alike. A second worry was that 46 species are a sparse sample of life, so a pocket's true relatives may often be missing. When the user extended the time budget and asked for the most novel finding to be validated, the PI agent froze four tests in the pre-registration before computing them, each with an interpretation rule stated in advance.

*An independent similarity measure.* The tests needed a pocket similarity that shares no component with the fingerprint. We built it from established ideas in structural bioinformatics. Each lining residue is represented by two points, its Cα atom and the centre of its side chain, the latter tagged with a coarse chemical type. Two pockets are superposed by alternating two classic steps: the optimal rotation between matched points (Kabsch 1976) and the optimal one-to-one matching of residues for the current rotation (the Hungarian algorithm; Kuhn 1955). Because the matching ignores sequence order, the method can align pockets of unrelated proteins whose residues come from different parts of the chain, the key idea of sequence-order-independent pocket alignment in APoc (Gao & Skolnick 2013) and related methods (Xie & Bourne 2008; Brylinski 2014). Each matched pair contributes a distance-weighted score of the form 1/(1 + (d/d₀)²), borrowed from the TM-score (Zhang & Skolnick 2004), so that close matches count fully and distant ones fade smoothly; the sum is normalised by pocket size. A second, alignment-free score compares distributions of typed inter-residue distances, following PocketMatch (Yeturu & Chandra 2008). The verifying agent, without reading this code, wrote its own scorers: all heavy atoms, or only backbone atoms plus Cβ (thus blind to residue identity), compared as Gaussian-smoothed atom clouds (in the spirit of Hoffmann et al. 2010) and optimised over rigid rotations. The variety matters, because a single implementation can fail for reasons of its own.

#figure(
  table(columns: (auto, 1fr, 1fr), align: (left, left, left),
    table.header[Test][Question and design][Result],
    [V1 #ph], [For 2,000 sites whose nearest neighbour is unrelated but which have a conserved ortholog site ranked lower: by superposition, which is more similar to the query, the unrelated top match or the ortholog site? Also compared with a random unrelated pocket of the same size. Frozen rule: ≥ 80 % ortholog wins ⇒ mainly fingerprint resolution; ≤ 50 % ⇒ real degeneracy.], [Unrelated top matches beat a random pocket in 69 % of cases, but the median scores are close (0.24 vs 0.20; homologous top matches: 95 %). The ortholog site wins in 86 % with the primary score and 67–79 % with four other scores, mostly the "mixed" band. Partly verified [C19].],
    [V2 #ph], [Recompute nearest neighbours within random subsets of 5, 10, 20, 30 and 46 proteomes. Frozen prediction: the homologous share _falls_ as more proteomes add more unrelated pockets.], [Prediction failed. The homologous share _rises_ from 26 % to 35 %, mainly through orthologs, as relatives become available. Verified [C20].],
    [V3 #ex], [For 999 random sites, re-rank the fingerprint's 200 best candidates by superposition score.], [Homologous top matches rise from 36 % to 51 % with the primary score; a variant without chemical types barely moved. Numbers reproduced; reading partly verified [C21].],
    [V3b #ex], [Re-rank with the verifier's two independent scorers. Frozen rule: if the residue-blind backbone score raises the homologous share with a CI excluding 0, residue-type circularity cannot explain the shift.], [Homologous share 46 % (heavy atoms) and 50 % (backbone + Cβ): +14 points [11, 16]. Verified [C22].],
  ),
  caption: [*Stress tests of the "crowded pocket space" claim.* V1–V2 were frozen before computation (Addendum B); V3–V3b are exploratory and were frozen before their own computation (Addenda C, D).],
)

#figure(image("/figures/fig6_crowding_stress_test.png", width: 100%),
  caption: [*Stress test.* (a) Superposition score of the fingerprint's unrelated top match, the outranked ortholog site and a random unrelated site. (b) Relationship of the top match as proteomes are added. (c) Relationship of the top match after re-ranking the fingerprint's 200 best candidates by four superposition scores.])

*What changed.* The unrelated top matches are only slightly closer than random pockets by direct geometry, and the conserved ortholog site usually looks more similar. With geometry used for ranking, homologs become the largest class of top match for three of four scores, including one that ignores residue identity, and adding species also favours homologs. We therefore revised the claim: the 51 % unrelated share partly reflects the resolution of the fingerprint and the sparse sampling of species, and descent organises pocket similarity more strongly than the fingerprint shows. Some degeneracy is real, because 37–42 % of re-ranked top matches stay unrelated. Three cautions apply. Re-ranking only within the fingerprint's 200 candidates is a lower bound on the change. One of four geometric scores did not move. And the "mixed" outcome of V1 means neither explanation is complete. Skolnick and Gao's proposal that pocket space is small is therefore neither confirmed nor refuted here; our data say that this fingerprint makes it look smaller than direct geometry does.

// ---------------------------------------------------------------- 10
= Take-away messages

== For evolutionary and structural biology
+ *Pocket position and shape are inherited.* Along orthology, pockets persist far above chance, decaying with sequence divergence. Measured against a realistic detection ceiling, a majority of detectable sites are retained.
+ *Analogy exists but is small and chemically specific.* It is visible mainly for rigid cofactors and metals. Large, flexible active sites that converged in chemistry (aminoacyl-tRNA synthetases, catalytic triads) do not converge in pocket shape.
+ *Base rates matter.* Homologs are strongly enriched among similar pockets, yet in a fingerprint census they are a minority, because unrelated proteins are so numerous. Any "how common" statement must say which view it uses.
+ *Descriptor resolution matters.* A learned fingerprint that performs reasonably on benchmarks still mis-ranks close pockets. For function transfer, a fingerprint search followed by geometric re-ranking is safer than the fingerprint alone.

== For agentic science
+ *Guard-rails worked.* Pre-registration kept the ribosome-dominated odds ratio visible instead of quietly replacing it. Independent re-implementation exposed a sampling-dependent result and a taxonomy bug, and showed that one geometric score's null result was specific to that implementation; a seed bug in the superposition code was caught on its first real run. A release audit found 9 mismatched and 8 unsourced numbers among about 440 before release.
+ *The agents changed their own conclusion.* Faced with the stress tests, the PI agent revised the headline rather than defend it, and a failed prediction (V2) was reported as such.
+ *Typical agent failures were procedural.* Runtime estimates were off by more than a factor of two; timestamps typed by the agent were up to an hour wrong until git was used as the clock; "verified" labels drifted out of date across files; one positive control was ill-posed for the method; and the agent twice terminated its own shell with an overly broad process-kill command. These are recorded in LESSONS.md as rules for future runs.
+ *Speed and its cost.* Design, pre-registration, a proteome-scale analysis, verification, case studies and reports took about 17 hours between the first and last analysis commits. The price is depth: no human expert has examined the poses, the classifications or the statistics, and several analyses are first passes.

// ---------------------------------------------------------------- 11
= Limitations

- *Detection.* BURROW finds about 70 % of known ligand sites; AlphaFold monomer models lack ligands, partner proteins and alternative conformations, so interface and cryptic pockets are missed. Ortholog models may share structural templates, which could inflate retention.
- *The fingerprint.* Its discrimination is moderate (ROC-AUC 0.70), and it does not capture catalytic residue constellations in large clefts.
- *"Unrelated" is an inference.* It rests on eight annotation sources and structure search; ancient homology cannot be excluded. Strict convergence, that is, lineages becoming more similar over time, was not tested; this needs ancestral reconstruction.
- *Orthology.* Ancestra failed the pre-registered agreement check with OMA. Results agree in direction with both sources, but effect sizes differ.
- *Labels.* Only 0.49 % of sites carry experimental ligand labels, which limits the analogy analysis to well-studied proteins.
- *Statistics.* Several confidence intervals ignore dependence between neighbouring pairs and are likely too narrow; permutation p-values are anti-conservative. The paralog comparison changes about two-fold between valid sampling schemes.
- *Process.* All work was done by AI agents, including the verification and the reviews; agreement between agents of the same model family is not independent human scrutiny.

// ---------------------------------------------------------------- 12
= Reproducibility and availability

The code, the pre-registration, the deviations log, the claims ledger, the verification reports, the reviews and all summary tables and figures are in the accompanying repository, together with a step-by-step reproduction guide. Data are fetched by scripts from public sources (UniProt, AlphaFold DB, SIFTS, BioLiP2, OMA, Pfam, ECOD, TED, CATH, ChEBI, NCBI taxonomy) with versions and checksums recorded. Large intermediate files, AlphaFold 3 weights, multiple sequence alignments and redistribution-restricted data are not included. The pocket atlas itself must be obtained from its authors. The pipeline was not re-run end to end in the cleaned repository.

// ---------------------------------------------------------------- refs
#v(0.6em)
#heading(numbering: none)[References]
#set text(8.3pt)
#set par(justify: false, leading: 0.5em, spacing: 0.45em, hanging-indent: 1.2em)
Abramson J et al. (2024) Accurate structure prediction of biomolecular interactions with AlphaFold 3. _Nature_. doi:10.1038/s41586-024-07487-w

Altenhoff AM, Studer RA, Robinson-Rechavi M, Dessimoz C (2012) Resolving the ortholog conjecture. _PLoS Comput Biol_ 8:e1002514. doi:10.1371/journal.pcbi.1002514

Altenhoff AM et al. (2024) OMA orthology in 2024. _Nucleic Acids Res_. doi:10.1093/nar/gkad1020

Alva V, Söding J, Lupas AN (2015) A vocabulary of ancient peptides at the origin of folded proteins. _eLife_ 4:e09410. doi:10.7554/eLife.09410

Brylinski M (2014) eMatchSite: sequence order-independent structure alignments of ligand binding pockets in protein models. _PLoS Comput Biol_. doi:10.1371/journal.pcbi.1003829

Buller AR, Townsend CA (2013) Intrinsic evolutionary constraints on protease structure, enzyme acylation, and the identity of the catalytic triad. _PNAS_. doi:10.1073/pnas.1221050110

Doolittle RF (1994) Convergent evolution: the need to be explicit. _Trends Biochem Sci_ 19:15–18. doi:10.1016/0968-0004(94)90167-8

Gao M, Skolnick J (2013) APoc: large-scale identification of similar protein pockets. _Bioinformatics_. doi:10.1093/bioinformatics/btt024

Gherardini PF, Wass MN, Helmer-Citterich M, Sternberg MJE (2007) Convergent evolution of enzyme active sites is not a rare phenomenon. _J Mol Biol_ 372:817–845. doi:10.1016/j.jmb.2007.06.017

Govindaraj RG, Brylinski M (2018) Comparative assessment of strategies to identify similar ligand-binding pockets in proteins. _BMC Bioinformatics_. doi:10.1186/s12859-018-2109-2

Hoffmann B et al. (2010) A new protein binding pocket similarity measure based on comparison of clouds of atoms in 3D. _BMC Bioinformatics_ 11:99. doi:10.1186/1471-2105-11-99

Kabsch W (1976) A solution for the best rotation to relate two sets of vectors. _Acta Cryst A_ 32:922–923. doi:10.1107/S0567739476001873

Kuhn HW (1955) The Hungarian method for the assignment problem. _Naval Res Logist Q_ 2:83–97. doi:10.1002/nav.3800020109

Mantel N, Haenszel W (1959) Statistical aspects of the analysis of data from retrospective studies of disease. _J Natl Cancer Inst_ 22:719–748. doi:10.1093/jnci/22.4.719

Needleman SB, Wunsch CD (1970) A general method applicable to the search for similarities in the amino acid sequence of two proteins. _J Mol Biol_ 48:443–453. doi:10.1016/0022-2836(70)90057-4

Nehrt NL, Clark WT, Radivojac P, Hahn MW (2011) Testing the ortholog conjecture with comparative functional genomic data from mammals. _PLoS Comput Biol_ 7:e1002073. doi:10.1371/journal.pcbi.1002073

Riziotis IG et al. (2024) Paradigms of convergent evolution in enzymes. _FEBS J_ 292:537–555. doi:10.1111/febs.17332

Skolnick J, Gao M (2013) Interplay of physics and evolution in the likely origin of protein biochemical function. _PNAS_ 110:9344–9349. doi:10.1073/pnas.1300011110

Stamboulian M, Guerrero RF, Hahn MW, Radivojac P (2020) The ortholog conjecture revisited. _Bioinformatics_ 36:i219–i226. doi:10.1093/bioinformatics/btaa468

Stayton CT (2015) The definition, recognition, and interpretation of convergent evolution. _Evolution_ 69:2140–2153. doi:10.1111/evo.12729

van Kempen M et al. (2023) Fast and accurate protein structure search with Foldseek. _Nat Biotechnol_. doi:10.1038/s41587-023-01773-0

Varadi M et al. (2024) AlphaFold Protein Structure Database in 2024. _Nucleic Acids Res_. doi:10.1093/nar/gkad1011

Xie L, Bourne PE (2008) Detecting evolutionary relationships across existing fold space, using sequence order-independent profile–profile alignments. _PNAS_. doi:10.1073/pnas.0704422105

Yeturu K, Chandra N (2008) PocketMatch: a new algorithm to compare binding sites in protein structures. _BMC Bioinformatics_ 9:543. doi:10.1186/1471-2105-9-543

Zhang Y, Skolnick J (2004) Scoring function for automated assessment of protein structure template quality. _Proteins_ 57:702–710. doi:10.1002/prot.20264

#v(0.4em)
_Software:_ BURROW, pocketcompare and Ancestra (github.com/zoidpuff, github.com/evocellnet; versions pinned by commit in DATA.md); AlphaFold 3 v3.0.4; Foldseek; parasail; SciPy; Typst.
