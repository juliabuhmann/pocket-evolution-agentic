# A4 — Deep dives into five A3 "independent-origin" analogy events + aaRS control failure (v2)

Status: v2 after independent review (`results/a4/REVIEW.md`, checks `scripts/a4/07_review_checks.py`). Reviewer
reproduced TM-scores, PDB identities, residue numbering and metal shells; this version adopts its QUALIFY wordings and
fixes two factual errors (heme coordination, PLEKHA8 ligand). Not otherwise verified.
Cases = rows of `results/a3/deep_dive_shortlist.tsv` selected by A3 event id (`scripts/a4/common_a4.py: CASES`).
Pipeline: `scripts/a4/01_unrelatedness.py` → `02_ligand_evidence.py` → `03_pocket_compare.py` → `04_phylo_spread.py` →
`05_compile.py` (numbers: `results/a4/deep_dive_table.tsv`, `ligand_group_in_site.tsv`, `metal_first_shell.json`,
`results/a4/<case>/*`); aaRS: `06_aars_failure.py`. Tools: US-align (`conda_envs/usalign`), Foldseek (exhaustive, AFDB v6
models), Biopython contacts (≤ 4.5 Å heavy atoms), Kabsch fits on shared ligand atoms. References: Crossref-checked by a
helper agent (`refs_verified.tsv`; **no generator script** — reproducibility gap).
Limits: one representative site pair per event; one structure per side. Ortholog depth uses Ancestra pairs of all types
(1:1, 1:m, m:m); 1:m/m:m deep hits can be paralogous homologs, and nematode proteomes (Brugia, Trichuris) are
contamination-prone, so depth is reported both "any relation" and "1:1 only" (`deep_dive_table.tsv`).

## Summary table

| case | cos | TM full / pocket dom. (max) | Foldseek E min | complexes (A / B) | ligand contacts in atlas site (A / B) | verdict (confidence) |
|---|---|---|---|---|---|---|
| BCAT2 vs cysM (PLP) | 0.877 | 0.25 / 0.38 | 1.4 | 5mpr / 3dwg | 0.94 / **0.33** | same cofactor in two independent PLP folds, mirrored Lys placement; fingerprint match mostly the cysM substrate cleft (low–moderate) |
| end vs HAGH (Zn) | 0.880 | 0.34 / 0.33 | 0.29 | 5zhz / 1qh5 | 1.0 / 7 of 8 | known, generic convergence of His/carboxylate-bridged Zn hydrolytic centres (independent origin: high; fingerprint reflects shared chemistry: moderate) |
| CKX7 vs dauA (FAD) | 0.911 | 0.30 / n.a. | 0.37 | 2q4w / 3nyc | 0.58 / 0.36 | same cofactor, non-equivalent FAD sub-sites → largely geometric coincidence (moderate) |
| ccpA vs HBB (heme) | 0.885 | 0.35 / 0.41 | 1.6 | 2vhd / 1ird | 1.0 / 1.0 | known analogy: heme buried in all-α hydrophobic pockets; axial sets differ (moderate) |
| PLEKHA8 vs SPHK1 (lipid) | 0.860 | 0.24 / 0.26 | 3.4 | 5kdi / 3vzb | 0.97 / 1.0 | shape/hydrophobicity-driven sphingolipid-tunnel analogy (low–moderate) |

No case shares any annotation label (PANTHER, Pfam, Pfam clan, SUPFAM, Gene3D, ECOD H/T, AFDB cluster, eggNOG COG) or an
Ancestra root family; all TM < 0.5, all Foldseek E ≫ 1e-3. The reviewer found no missed superfamily link.
Figures: `pocket_chemistry.png` (lining vs contact chemistry), `ligand_group_contacts.png` (contacts per ligand group,
inside/outside the atlas site; PLP, FAD, heme). AF3 co-folding: `results/a4/af3/AF3_SUMMARY.*` did not exist when this
was written — see that directory once the AF3 agent finishes.

## 1. PLP — BCAT2 (O15382, human) vs cysM (P9WP53, M. tuberculosis)

**(a) Unrelatedness.** Fold type IV (CATH 3.20.10.10, ECOD 4020.1/4045.1, PF01063) vs fold type II (3.40.50.1100, ECOD
2003.4, PF00291). TM 0.21/0.25 full, 0.26/0.38 pocket domain; Foldseek E ≥ 1.4.
**(b) Ligand.** PLP experimental on both sides: UniProt cofactor ECO:0000269 (BCAT2 PubMed 12269802; cysM 18771296 et al.),
BioLiP 51 / 26 chain entries; 5mpr (1.6 Å; T186R variant — not a PLP contact) and 3dwg (1.53 Å).
**(c) Pocket.** Fit on 15 PLP atoms (RMSD 0.62 Å) → 14 positional equivalents: Schiff-base Lys NZ (K229/K51, 0.58 Å),
an O3 H-bond donor (Y234/N81), phosphate on helix N-terminal backbone NH + Thr OG1 (BCAT2 V296/V297, T340, R126; cysM
G184–G187, T185/T188). Pyridine N1 partner differs: Glu264 vs Ser265. **The Lys reaches the PLP from opposite ring faces**
(reviewer: Cα +5.0 vs −3.0 Å from the ring plane, Cα–Cα 8.8 Å) — the known fold-type IV re-face vs si-face difference — so
the Lys "equivalence" holds only at NZ. The atlas site covers 15/16 BCAT2 PLP contacts but only 5/15 in cysM (N1 partner
outside): the cysM site is mostly the substrate cleft beside the cofactor.
**(d) Spread.** BCAT2 site-equivalent homologs in 34 species, kingdom/domain-level ones mostly via 1:m/m:m (BCAT
paralogs); 1:1-only depth: class. cysM: 7 species, 4 at kingdom level by 1:1 orthologs.
**(e) Literature.** PLP fold types are independent lineages (Grishin et al. 1995; Schneider et al. 2000; Percudani &
Peracchi 2003; Eliot & Kirsch 2004); no paper compares II vs IV active sites as a convergence case.
**(f) Verdict:** same cofactor in two independent PLP folds with stereochemically mirrored Lys placement; the fingerprint
match mostly involves the cysM substrate cleft, not the shared PLP recognition. **Low–moderate.**

## 2. Zn — end (Endonuclease IV, P9WQ13, M. tuberculosis) vs HAGH (glyoxalase II, Q16775, human)

**(a)** TIM barrel (3.20.20.150, PF01261, ECOD 2002.1) vs metallo-β-lactamase fold (3.60.15.10, PF00753, ECOD 247.1).
TM 0.34/0.30 full, 0.33/0.32 domain; Foldseek E ≥ 0.29. No known link.
**(b)** HAGH Zn ECO:0000269 (PubMed 10508780), 1qh5 (1.45 Å); end UniProt Zn is HAMAP rule-based (ECO:0000255) but its own
complex 5zhz (1.18 Å) has the ions.
**(c)** First shells (≤ 2.8 Å; reproduced by the reviewer): end Zn1 H56/H96/E129, Zn2 E129/D162/H191/E233, Zn3 H165/
D204(bidentate)/H206 (Zn–Zn 3.33/4.63/5.63 Å); HAGH Zn1 H102/H104/H158/D182, Zn2 D106/H107/D182/H221 (3.35 Å), matching
Cameron et al. 1999. Common: His-rich lining (46 %/56 %), a carboxylate bridging a Zn pair at ~3.3 Å, no hydrophobic
lining. Differences: tri- vs binuclear, Glu vs Asp bridge; no geometric superposition (too few metal points). HAGH in-site
fraction is 7/8 at 4.5 Å (N60 outside), not 1.0 as in v1 (my contacts table holds one Zn only).
**(d)** end: site-equivalent in 15 species, 10 by 1:1 orthologs at domain level. HAGH: 25 species incl. bacteria via
1:m/m:m homologs; 1:1-only depth: order.
**(e)** Zn-MBL fold (Aravind 1999; Daiyasu et al. 2001; Cameron et al. 1999), Endo IV (Hosfield et al. 1999), binuclear
metallohydrolase chemistry across folds (Mitić et al. 2006). This pair is not described; the phenomenon is.
**(f) Verdict:** known, generic convergence of His/carboxylate-bridged Zn hydrolytic centres. **High** confidence of
independent origin, **moderate** that the fingerprint reflects the shared chemistry.

## 3. FAD — CKX7 (Q9FUJ1, Arabidopsis) vs dauA (Q9HXE3, P. aeruginosa) — confirmed by review

**(a)** PCMH/VAO FAD domain (PF01565; site spans > 1 domain) vs GR2/DAAO Rossmann-like FAD domain (3.50.50.60, PF01266);
TM 0.23/0.30, Foldseek E ≥ 0.37; different FAD families in Dym & Eisenberg 2001.
**(b)** FAD experimental both: CKX7 ECO:0000269 (PubMed 17886275), own 2q4w; dauA ECO:0000269 (PubMed 20809650), 3nyc (1.06 Å).
**(c)** The atlas sites hold **different parts of FAD**: CKX7 = adenosine 13/19, diphosphate 11/11, ribityl 7/7,
isoalloxazine 3/11; dauA = ribityl 12/12, isoalloxazine 8/17, diphosphate 6/11, adenosine 1/18. dauA's Rossmann GxGxxG
(G10–G15) and E32 lie outside its site. Isoalloxazine fit (18 atoms, 0.13 Å) → only 5 positional equivalents.
Both sites Gly/Ser/Thr-rich (Gly/Pro 30 %/25 %) — generic dinucleotide pockets, not the same moiety.
**(d)** CKX7: orthologs in 3 plant species only (order). dauA: 5 species; the "domain" depth rests on a single 1:m hit in
*Brugia malayi* (probably bacterial/Wolbachia contamination) → deepest credible split phylum/kingdom; 1:1-only: order.
The representative pair is not IO-both in A3; the event qualifies via eapA–dauA.
**(e)** Known analogy of FAD binding across folds (Dym & Eisenberg 2001; Fraaije et al. 1998; Malito et al. 2004; Li & Lu
2010; Fu et al. 2010).
**(f) Verdict:** same cofactor, non-equivalent sub-sites → match mostly **geometric coincidence** (moderate).

## 4. Heme — ccpA (di-heme CCP, P14532, P. aeruginosa) vs HBB (P68871, human)

**(a)** Cytochrome-c fold (1.10.760.10, PF00034, ECOD 107.1; SCOP a.3) vs globin (1.10.490.10, PF00042, ECOD 106.1; a.1) —
not an accepted relationship. Pocket-domain TM 0.39/0.41 is within the range of unrelated ~140-residue helical domains;
Foldseek E ≥ 1.6. Small residual doubt.
**(b)** ccpA heme c (ECO:0007744, PDB 1EB7), own 2vhd; atlas site = C-terminal heme (CXXCH 220–224). HBB: 1ird
(**carbonmonoxy**-Hb, 1.25 Å); 2w72 skipped (contact-residue variant).
**(c)** Porphyrin-core fit (25 atoms, RMSD 0.20 Å). Axial: ccpA His224 + Met298 (6-coordinate; thioethers C220/C223);
HBB His93 + **CO** (6-coordinate in 1ird; distal His64 at 4.5 Å). The Met298 SD ↔ His93 NE2 overlap (0.22 Å) is nearly
trivial — any axial donor on the same face sits ~2.1–2.3 Å along the normal. The informative mapping: ccpA's Met face =
globin proximal face, and **ccpA His224 lies on the globin distal (CO/His64) side** (3.6 Å from H64 NE2, reviewer).
Both pockets hydrophobic/aromatic (72 %/62 % of lining); 100 % of heme contacts in both sites.
**(d)** ccpA: 5 species; its "domain" depth is one 1:1 hit in *Trichuris trichiura* (probable contamination) → credible
depth: bacteria only. HBB: deep hits are m:m/1:m **site-equivalent homologs** (plant hemoglobins; C. jejuni globin
Q0P842), not HBB orthologs; no 1:1 deep equivalence.
**(e)** Heme binding across folds is well documented (Schneider et al. 2007; Li et al. 2011; Reedy & Gibney 2004); ccpA
structure Fülöp et al. 1995.
**(f) Verdict:** known analogy (heme buried in all-α hydrophobic pockets) with different axial sets and attachment;
**moderate**. A3 counts this one analogy 79× (globins × cyt-c domains).

## 5. Lipid — PLEKHA8 (FAPP2, Q96JA3) vs SPHK1 (Q9NYA1), both human

**(a)** GLTP-like all-α domain (1.10.3520.10, PF08718) vs SPHK/DAGK β-sandwich lipid domain (2.60.200.40, PF00781);
TM 0.19/0.24, domain 0.26; Foldseek E ≥ 3.4. No plausible remote homology.
**(b)** PLEKHA8's own 5kdi (1.45 Å) carries 6S8 = N-oleoyl glucosylceramide (wwPDB CCD), its native substrate class. v1
used a GLTP homolog because 6S8 was unmapped; fixed by adding 6S8 → lipid to `data/ligand_class_ccd_overrides.tsv` (with
provenance comment) and regenerating `data/ligand_classes.tsv` via `scripts/sites/03_ligand_classes.py` (diff: only the
6S8 row changed). **A3 site labels were not rerun** (frozen); this affects A4 only. UniProt D360/N364/K367 glucosylceramide
binding is ECO:0000305 (PubMed 30206120). SPHK1: sphingosine (SQS) in 3vzb; substrate binding ECO:0000269 (PubMed 23602659).
**(c)** 5kdi: 30/31 contacts in the site (reviewer: 30/33 with another copy); head group bound by D360 (2.56 Å), N364
(2.55), K367 (2.77), H445 (2.68). SPHK1: 24/24 contacts in site, D178 3.0 Å to the amino-diol. Both are large (43–44-residue)
hydrophobic tunnels (hydrophobic + aromatic 79 %/66 %) with polar head-group recognition at one end; different ligands
→ no ligand superposition.
**(d)** Both eukaryote-only; deep (kingdom) equivalents mostly 1:m/m:m; 1:1-only depth: class for both.
**(e)** GLTP fold (Malinina et al. 2004; FAPP2 GLTP domain Kamlekar et al. 2013), SPHK1 (Wang et al. 2013); pair not described.
**(f) Verdict:** sphingolipid-tunnel analogy, **shape/hydrophobicity-driven** (low–moderate).

## 6. Why aaRS class I vs II (positive control) does not reach τ

`scripts/a4/06_aars_failure.py` → `results/a4/aars_failure/summary.json` (738 class I / 735 class II; active site = site with
most UniProt BINDING + ACT_SITE residues). Two-sided interpretation (after review):
- **Detection is not the main loss**: among annotated members (35 %/23 %), median 100 %/78 % of active-site residues are
  in some BURROW site. Splitting over ≥ 2 sites is common (43 %/76 %) but one site holds a median 100 % of them.
- **Low per-active-site sensitivity for large clefts** (median 680/610 Å³, ~84th–90th atlas percentile; sph8 = buried
  points within 8 Å of the pocket centre, `docs/TOOLS.md`): same-aa homolog active-site pairs reach τ only 12 % (I) / 30 % (II).
- **But I and II sites are genuinely dissimilar**: with the best-site metric (as A3 events effectively use), same-aa homologs
  reach τ in 41 % (I–I) / 58 % (II–II), whereas class I vs II reach 0.17 % — **below random protein pairs (1.1 %)**. This
  fits known differences: extended vs bent ATP, opposite approach to the adenylate, 2′- vs 3′-OH aminoacylation (Eriani et
  al. 1990; Arnez & Moras 1997 — not Crossref-checked here).
- So aaRS I/II convergence is functional (same reaction), not geometric; it may be an **ill-posed positive control** for a
  shape descriptor. pLDDT (n = 40 proteins per class only): active-site median 84 (I) / 95 (II), not obviously limiting.

## Overall
Unrelatedness holds in all five cases. Residue-level correspondence of recognition chemistry: Zn (generic) and PLP (partial,
stereochemically mirrored); heme = common hydrophobic slot with different axial chemistry; FAD = different cofactor
moieties; lipid = generic tunnel. All are known types of cofactor-binding analogy; none is a new discovery. Ortholog depth
is weaker than v1 stated (1:1-only depth reaches domain level only for end and ccpA, the latter via a doubtful hit).
Recommendations for A3: (1) require ligand-moiety overlap (`ligand_group_in_site.tsv`) before calling same-site analogy;
(2) use 1:1, contamination-filtered orthologs for the independent-origin tier; (3) collapse repeated family pairs (heme 79×).
