# A4 deep dives — independent review (skeptical structural-biology pass)

Re-checks: `scripts/a4/07_review_checks.py` → `results/a4/07_review_checks.log` (US-align on AFDB v6 models; Biopython
contacts ≤ 4.5 Å, metal/heme shells, ligand Kabsch fits from the local PDB mirror; PDB→UniProt numbering by alignment to
the AFDB sequence). Reviewer first pass. Literature points not re-read in full.
**Reproduced everywhere:** all five full-chain TM pairs match the table exactly (0.2145/0.2452, 0.3417/0.2988,
0.2308/0.2989, 0.1957/0.3514, 0.1923/0.2400). All cited PDB entries exist, are the stated protein and hold the stated
ligand. Residue numbers in DEEP_DIVES are UniProt numbers, mapped correctly (BCAT2 +27 transit peptide, HAGH +48, ccpA +23,
HBB +1 vs classical, 3nyc +1000 offset handled).

## 1. PLP BCAT2–cysM — QUALIFY
- Confirmed: 5mpr 15/16 PLP contacts in the site, 3dwg 5/15. K229/Y234/E264/T340 ↔ K51/N81/S265/G184–T188. Fit RMSD 0.62 Å.
- Missed: **the Schiff-base Lys reaches the PLP from opposite faces.** NZ positions coincide (0.58 Å), but Cα lies
  +5.0 Å (BCAT2) vs −3.0 Å (cysM) from the ring plane, and the Cα–Cα distance is 8.8 Å. This is the known fold-type IV
  re-face vs. other-fold si-face difference (Jansonius 1998 COSB; Eliot & Kirsch 2004). So "K229 ↔ K51 equivalent" holds
  only at the NZ atom.
- 5mpr is the T186R variant (mature T159R). That residue is not a PLP contact, so this is harmless, but the text should say so.
- Suggested wording: "Same cofactor in two independent PLP folds, with stereochemically mirrored Lys placement. The
  fingerprint match mostly involves the cysM substrate cleft (5/15 PLP contacts), not the shared PLP recognition. Low–moderate."

## 2. Zn end–HAGH — QUALIFY (facts CONFIRMED)
- First shells reproduced exactly. 5zhz: Zn1 H56/H96/E129; Zn2 E129/D162/H191/E233; Zn3 H165/D204(bidentate)/H206;
  Zn–Zn 3.33/4.63/5.63 Å. 1qh5 (both chains): Zn1 H102/H104/H158/D182(2.57 Å); Zn2 D106/H107/D182/H221. These match
  Cameron 1999 (H54/H56/D58/H59/H110/D134/H173 + 48).
- Minor: HAGH `contacts.tsv` has contacts to one Zn only (H221 missing). At 4.5 Å, N60 (outside the site) also touches,
  so in-site is 7/8, not 1.0.
- The match is a **generic** His/carboxylate multinuclear site: tri- vs binuclear, Glu vs Asp bridge, no geometric
  superposition done. "High" is justified for unrelatedness (TIM barrel vs MBL; no known link) but not for specific
  shared chemistry. Wording: "known, generic convergence of His/carboxylate-bridged Zn hydrolytic centres. High
  confidence of independent origin, moderate that the fingerprint reflects the shared chemistry."

## 3. FAD CKX7–dauA — CONFIRMED
- Contacts reproduced (dauA 15/42 in site = 0.36; CKX7 21/35, reported 0.58). The dauA Rossmann GxGxxG (G10–G15) and
  E32 lie **outside** the dauA site, which supports the "non-equivalent FAD sub-sites → coincidence" verdict.
- Caveat for (d): dauA's "domain" depth rests on a single 1:m hit in *Brugia malayi* (UP000006672). This is plausibly
  Wolbachia/bacterial contamination. Say "deepest split: phylum/kingdom (domain-level hit doubtful)".

## 4. Heme ccpA–HBB — QUALIFY (one factual error)
- **Error:** 1ird is *carbonmonoxy*-Hb. The chain B heme carries CO (CMO 348), so the Fe is 6-coordinate (His93 + CO).
  It is not "5-coordinate". Distal His64 at 4.49 Å is confirmed.
- Confirmed: 2vhd site = C-terminal HEC (Fe–H224 2.05, Fe–M298 2.31 Å; thioethers C220/C223). Core fit RMSD 0.20 Å;
  M298 SD ↔ H93 NE2 0.22 Å.
- That correspondence is close to **trivial**. Any axial donor on the same heme face sits ~2.1–2.3 Å along the normal.
  The informative facts are that ccpA's Met face maps to the globin proximal face and **H224 maps to the distal (CO/H64)
  side** (3.6 Å from H64 NE2). Report both, and do not present the 0.22 Å as evidence of convergence.
- Remote homology: c-type cytochrome (SCOP a.3) vs globin (a.1) is not an accepted relationship. Pocket-domain TM 0.41
  for ~140-residue all-α domains is within the range seen for unrelated helical bundles. The remaining doubt is small,
  as stated.
- Phylogeny overstated. ccpA's "domain" depth is one *Trichuris trichiura* (UP000030665) 1:1 hit, probably bacterial
  contamination. HBB's deep "orthologs" are m:m globin homologs (plant Hbs; the domain-level hit is a *C. jejuni* globin,
  Q0P842). They are not HBB orthologs. Call them "site-equivalent homologs".
- Verdict "convergent analogy (moderate)" is acceptable, but describe it as a known analogy (heme in all-α pockets)
  that A3 counts 79×.

## 5. Lipid PLEKHA8–SPHK1 — QUALIFY (factual/pipeline error)
- **Error:** PLEKHA8's own 5kdi ligand 6S8 *is* N-oleoyl-glucosylceramide (CCD name), the native FAPP2 substrate.
  The homolog substitution (4gjq GLTP + sulfatide) was unnecessary: 6S8 is missing from `data/ligand_classes.tsv`.
  In 5kdi, 30/33 contacts are in the site (0.91 vs 0.76 reported), including D360 2.56, N364 2.55, K367 2.77 and
  H445 2.68 Å. This confirms the head-group claim directly. Re-run step 02 with 6S8 mapped to lipid.
- SPHK1 3vzb sphingosine (SQS) 24/24 contacts in site, D178 3.0 Å confirmed.
- Verdict (shape-driven tunnel analogy, low–moderate) is justified. No plausible remote homology (GLTP all-α vs
  SPHK/DAGK β-sandwich lipid domain).

## 6. aaRS class I vs II failure — QUALIFY
- Numbers reproduced from `aars_failure/summary.json`.
- The conclusion "τ is too strict even under descent, so failure is not evidence against convergence" is **one-sided**.
  The same JSON shows that with the best-site metric (the one A3 events effectively use), same-aa homolog pairs reach τ
  in 41 % (I–I) and 58 % (II–II). Class I vs II gets 0.17 %, below random protein pairs (1.1 %). So the fingerprint
  separates I/II sites strongly. That fits known differences: extended vs bent ATP, approach from opposite faces of the
  adenylate, and 2′- vs 3′-OH aminoacylation (Eriani 1990; Arnez & Moras 1997 TIBS).
- Wording: "Low per-active-site sensitivity for large clefts explains part of the failure. However, class I and II
  sites are also genuinely dissimilar at the fingerprint level. aaRS I/II convergence is functional (same reaction),
  not geometric, and may be an unsuitable positive control."
- The pLDDT analysis covers only n = 40 proteins per class. State this.

## Cross-cutting
- Unrelatedness: confirmed in all five cases. No missed superfamily links were found. PLP II vs IV is reinforced by
  the mirrored Lys face. MBL vs TIM barrel: no known link. FAD PCMH vs GR2: different folds.
- Ortholog-depth claims use 1:m/m:m HOGs and include contaminant-prone nematode proteomes (Trichuris, Brugia).
  Filter these, or report "deepest 1:1 split", before using depth as evidence of independent origin.
- Only one representative pair per event was examined. The Overall section's "two show residue-level equivalence of
  recognition chemistry" should become "Zn (generic) and PLP (partial, stereochemically mirrored)".
- References in `refs_verified.tsv` exist and are apt. They still have no generator script, as the authors note.
