// Two-page briefing. Numbers are copied from REPORT.md v4 / CLAIMS.md (claim IDs in brackets) and
// results/v1_orthogonal, results/v2_rarefaction SUMMARY files; built by scripts/briefing/build.py.
#set page(paper: "a4", margin: (x: 1.5cm, top: 1.3cm, bottom: 1.3cm),
  footer: context [#set text(7pt, fill: gray); Pocket evolution across the protein universe · briefing · branch `pocket-evolution` #h(1fr) #counter(page).display() / 2])
#set text(font: ("Libertinus Serif", "New Computer Modern"), size: 9pt)
#set par(justify: true, leading: 0.5em, spacing: 0.7em)
#show heading.where(level: 2): it => block(above: 0.8em, below: 0.4em, text(10.5pt, weight: "bold", fill: rgb("#1f4e79"), it.body))
#let tag(t, c) = box(fill: c.lighten(80%), inset: (x: 3pt, y: 1pt), radius: 2pt, text(7pt, fill: c.darken(30%), weight: "bold", t))
#let pre = tag("pre-registered", rgb("#2a7ae2"))
#let ph = tag("post hoc", rgb("#e07b00"))
#let ex = tag("exploratory", rgb("#7a4fc0"))
#let callout(body, c: rgb("#1f4e79")) = block(fill: c.lighten(92%), stroke: (left: 2.5pt + c), inset: 7pt, width: 100%, body)

#text(15pt, weight: "bold")[How do binding pockets evolve across the protein universe?]
#v(-0.3em)
#text(9pt, fill: gray.darken(30%))[Briefing, 29 Oct 2026 · 1.78 M pocket sites on 453,269 AlphaFold DB proteins from 46 reference proteomes · BURROW pockets, pocketcompare fingerprints, Ancestra / OMA orthology · AI-agent project, not reviewed by a human]

#callout[
*Bottom line.* Pockets clearly descend by orthology: they persist at the aligned position and keep their shape. By fingerprint, a pocket's closest match in another protein is often in an *unrelated* protein. Stress tests show that part of this is a limit of the fingerprint and of sparse sampling: fingerprint-independent pocket superposition and more proteomes both shift the closest match toward homologs. Ligand-supported analogy (similar pockets binding the same ligand in unrelated proteins) is real but small and concentrated in rigid cofactors and metals. Textbook functional convergence is not visible as pocket-shape convergence.
]

== Answers to the four questions
#table(columns: (auto, 1fr), stroke: none, inset: (x: 4pt, y: 3pt), fill: (_, y) => if calc.odd(y) { luma(245) },
  [*Do pockets descend by orthology?*], [*Yes.* 37.5 % of sites are found at the aligned position in 1:1 orthologs vs 0.6 % for a shifted-alignment control; the detection ceiling (≥ 95 %-identical orthologs) is 64 %. Retention decays from 0.54 (same genus) to 0.31 (cross-domain); matched sites keep their shape (median cosine 0.70 vs 0.12 null). #pre [C1, C3, C4]],
  [*Is there convergence?*], [*Analogy, yes, small.* Among small-molecule-labelled pockets in unrelated proteins, high similarity raises the odds of sharing a ligand class 6.8× [3.6, 13.1]; a size-only control gives 0.93. #ph The pre-registered all-ligand OR 15.5 (controls: size-only 1.01, shuffled labels 0.93) is 84 % ribosomal rRNA-contact surfaces. #pre [C8, C9]],
  [*To what extent?*], [*Limited.* 119 lineage-merged small-molecule events (≈ 30 effective families): heme, Fe–S, Ca²⁺, Zn²⁺, SAM, PLP. Five deep dives: all analogy of known types; AF3 co-folding with decoys supports the lipid case only. Class I/II aminoacyl-tRNA synthetases (0/1,122 pairs) and Ser-His-Asp triads are *not* recovered. [C10, C16–C18]],
  [*Descent vs convergence share?*], [By fingerprint, the nearest cross-protein neighbour is homologous 35 %, unrelated 51 %, undetermined 14 % (11× enrichment of homologs over random). Fingerprint-independent re-ranking raises homologs to 46–51 % for three of four scores (exploratory, page 2). #pre Among ligand-labelled sites: descent 44 %, ligand-supported analogy 10 % (5 % without ribosomes), unexplained 43 %. #ex [C7, C11]],
)

#figure(image("/figures/fig2_how_common.png", width: 100%),
  caption: text(8pt)[*How common is each relationship?* (a) Class of each site's nearest cross-protein neighbour; random partners are 77 % unrelated, so homologs are strongly enriched yet still a minority. (b) Ortholog pairs are 21× (Ancestra) to 39× (OMA) more likely than unrelated pairs to exceed τ (99.9th pct of the unrelated null).])

== Why descent is enriched but not dominant
Each pocket has on the order of a thousand unrelated partners above τ. By fingerprint, a conserved ortholog site (median cosine 0.71) is the top match for only *9 %* of sites that have one #ex [C15]. Descent dominates where the signal is strongest: ligand-bound pockets (69 % homologous neighbours) and the most similar pairs (63 % at cosine ≥ 0.9) #ex [C12]. Hidden homology does not explain the unrelated share: pairwise Foldseek finds homology in 0.05 % of 814,600 unrelated nearest-neighbour pairs [C13]. The stress tests on page 2 show the unrelated majority is partly fingerprint resolution and sparse sampling.

#figure(image("/figures/fig1_descent.png", width: 100%),
  caption: text(8pt)[*Descent.* Site retention vs sequence identity (a), for length-matched pairs (b), and by divergence rank (c). Orthologs (blue/green) exceed between-species paralogs (orange); dashed = detection ceiling, dotted = shift and unrelated controls.])
#pagebreak()

#figure(image("/figures/fig3_e3.png", width: 78%),
  caption: text(8pt)[*Analogy (E3).* (a) Odds of sharing a ligand class at high vs low fingerprint similarity among unrelated, experimentally labelled pairs; size-only and shuffled controls sit at 1. (b) Per ligand class.])

== Stress test of the most novel claim (29 Oct; PREREG Addenda B–D)
#callout(c: rgb("#7a4fc0"))[
#include "validation.typ"
]

== What is new, to our knowledge
+ A proteome-scale, site-level measure of pocket retention along orthology, normalised by a measured detection ceiling and tested against paralogs at matched identity.
+ A base-rate-aware partition of pocket similarity by relationship class, explaining why homology is strongly enriched yet a minority among nearest neighbours.
+ A null-controlled test of ligand-supported analogy (size-only and shuffled controls) that traces most of the pre-registered signal to the ribosome.
+ Evidence from two control families that functional convergence of active sites is not geometric pocket convergence.
+ Evidence (exploratory) that a learned pocket fingerprint over-ranks unrelated pockets that are barely closer than random: fingerprint-independent superposition and denser proteome sampling both shift nearest pockets toward homologs.

== Caveats
- *Detection & structures:* BURROW recalls ≈ 70 % of known sites; AFDB monomers are apo and miss interface or cryptic sites; ortholog models may share templates, inflating retention.
- *Fingerprint:* modest discrimination (TOUGH-M1 ROC-AUC 0.70); blind to catalytic constellations in large clefts.
- *"Unrelated":* annotation-based; ancient homology can never be fully excluded, and strict convergent evolution (lineages becoming more similar) was not tested.
- *Orthology:* Ancestra failed the pre-registered OMA agreement gate; key results are reported with both and agree in direction (OMA effects larger).
- *Labels:* only 0.49 % of sites carry experimental ligand labels. The paralog contrast changes ≈ 2× between valid samplers.
- *Process:* planned, run, verified (by separate agents) and written by AI agents in ≈ 1.5 days; headline numbers independently re-computed; no human review yet.

#v(0.3em)
#text(8pt, fill: gray.darken(30%))[*Where to look:* REPORT.md (full report), CLAIMS.md (C1–C22 with sources and verification), PREREG.md / DEVIATIONS.md, RESEARCH_TREE.md. Pre-registered analyses: A1, E1–E3, NN view; everything else labelled post hoc or exploratory.]
