# A3X — ligand-moiety concordance of the small-molecule catalogue (EXPLORATORY, post hoc)

Not pre-registered; added after A4 found that CKX7/dauA pair different FAD sub-sites. Scripts: `scripts/a3x/01_events.py` → `02_contacts.py` → `03_concordance.py` (this file is generated). Status: first run, not independently verified.

**Rule (fixed before computing):** contacted atoms = ligand heavy atoms ≤ 4.5 Å from a heavy atom of the atlas site's lining residues, in a PDB complex of the *same* UniProt accession (BioLiP rows; CCD class = catalogue class; ≤ 4 best-resolution entries per CCD; instance with most site residues in contact). Primary: same CCD on both sides, Jaccard over atom names (modelled in both) ≥ 0.5 ⇒ concordant; ligand not contacted by the site on a side ⇒ J = 0. Secondary: cross-CCD analogs (HEM/HEC, FAD/FMN, ATP/ADP…) over the shared atom-name vocabulary if it covers ≥ 0.5 of each ligand. metal:* classes are one moiety (trivially concordant if both sites contact the ion/cluster) and are tabulated separately.

## Coverage
Site pairs 978; status: trivial_metal 376, same_ccd 262, cross_ccd 208, cross_ccd_not_comparable 44, no_complex_a 43, no_complex_b 42, no_complex_both 3. Structures tried 1997; status: ok 1972, site_not_resolved 24, ccd_absent 1.

## Site pairs and events by ligand class (assessable = primary same-CCD or secondary cross-CCD)

| class | site pairs conc./assessable | of which same-CCD conc./assess. | events conc./assess. | lineage-merged conc./assess. | median J |
|---|---|---|---|---|---|
| heme | 265/276 (96%) | 111/118 (94%) | 50/51 (98%) | 11/12 (92%) | 0.98 |
| metal:FeS | 186/193 (96%) | 0/0 | 83/84 (99%) | 13/13 (100%) | 1.00 |
| adenine_nucleotide | 72/108 (67%) | 57/89 (64%) | 41/59 (69%) | 6/11 (55%) | 0.64 |
| metal:Ca | 94/96 (98%) | 0/0 | 42/43 (98%) | 9/9 (100%) | 1.00 |
| metal:Zn | 58/58 (100%) | 0/0 | 37/37 (100%) | 12/12 (100%) | 1.00 |
| lipid | 3/3 (100%) | 3/3 (100%) | 3/3 (100%) | 2/2 (100%) | 0.65 |
| FAD/FMN | 23/34 (68%) | 15/26 (58%) | 15/19 (79%) | 2/3 (67%) | 0.56 |
| other_nucleotide | 11/17 (65%) | 1/1 (100%) | 10/16 (62%) | 7/9 (78%) | 0.70 |
| metal:Mg | 19/19 (100%) | 0/0 | 17/17 (100%) | 8/8 (100%) | 1.00 |
| carbohydrate | 3/3 (100%) | 3/3 (100%) | 2/2 (100%) | 2/2 (100%) | 0.81 |
| NAD(P) | 12/16 (75%) | 9/10 (90%) | 6/6 (100%) | 4/4 (100%) | 0.61 |
| SAM/SAH | 8/8 (100%) | 8/8 (100%) | 3/3 (100%) | 2/2 (100%) | 0.98 |
| metal:Mn | 8/8 (100%) | 0/0 | 6/6 (100%) | 3/3 (100%) | 1.00 |
| PLP | 4/4 (100%) | 4/4 (100%) | 2/2 (100%) | 1/1 (100%) | 0.87 |
| metal:Fe | 2/2 (100%) | 0/0 | 2/2 (100%) | 2/2 (100%) | 1.00 |
| CoA | 0/1 (0%) | 0/0 | 0/1 (0%) | 0/1 (0%) | 0.46 |

## Totals (non-metal = moiety question is non-trivial)

| subset | unit | total | assessable | concordant | IO-tier concordant (same pair io_both) |
|---|---|---|---|---|---|
| all small-molecule (any) | site pairs | 978 | 846 | 768 | 351 |
| all small-molecule (any) | PREREG events | 430 (IO 229) | 351 | 319 | 173 |
| all small-molecule (any) | lineage-merged events | 119 (IO 70) | 94 | 84 | 54 |
| non-metal (any) | site pairs | 570 | 470 | 401 | 172 |
| non-metal (primary) | site pairs | 570 | 262 | 211 | 103 |
| non-metal (any) | PREREG events | 225 (IO 135) | 162 | 132 | 88 |
| non-metal (primary) | PREREG events | 225 (IO 135) | 110 | 88 | 60 |
| non-metal (any) | lineage-merged events | 67 (IO 36) | 47 | 37 | 23 |
| non-metal (primary) | lineage-merged events | 67 (IO 36) | 29 | 24 | 15 |

**Sensitivity J ≥ 0.7** (post hoc): lineage-merged events concordant 76/94 (IO 49); non-metal 29/47. Non-metal assessable pairs with 0.5 ≤ J < 0.7: 57.
AMENDMENT (post hoc, after first run): cross-CCD comparison limited to CoA, FAD/FMN, NAD(P), PLP, SAM/SAH, adenine_nucleotide, heme, other_nucleotide; lipid/carbohydrate cross-CCD pairs had matched on generic atom names and are now 'not comparable'.

**A4 check** (representative pairs; groups = contacted/modelled atoms per A4 chemical group):

- BCAT2/cysM: same_ccd, J = 0.867; ring/methyl 7/7 phosphate 5/5 C4' 1/1 N1 1/1 O3 1/1 | ring/methyl 6/7 phosphate 5/5 C4' 1/1 N1 0/1 O3 1/1
- CKX7/dauA: same_ccd, J = 0.519; isoalloxazine 8/18 adenosine 18/18 ribityl 9/9 diphosphate 8/8 | isoalloxazine 17/18 adenosine 2/18 ribityl 9/9 diphosphate 8/8
- ccpA/HBB: cross_ccd, J = 0.907; porphyrin 32/32 propionates 10/10 Fe 1/1 | porphyrin 31/32 propionates 7/10 Fe 1/1
- PLEKHA8/SPHK1: no_complex_a, J = n/a; - | -

**Caveat (interpretation):** with '≥ 1 site-residue atom within 4.5 Å' a few lining residues already contact most atoms of a small ligand (PLP, nucleotides), so J is permissive; it discriminates mainly for extended ligands (FAD/NAD). A4 (residue-level) called BCAT2/cysM partly offset and CKX7/dauA non-equivalent; here both pass J ≥ 0.5 (CKX7/dauA only marginally; fails J ≥ 0.7). The instance picker (max site contacts over ≤ 4 structures/CCD) also favours concordance. Treat 'concordant' as 'not excluded', not as 'same moiety confirmed'.

## Top concordant lineage-merged events (non-metal; best pair per event by cosine; top 10)

| class | cos | A (gene, species) | B (gene, species) | CCD A/B | J | contacted groups A / B | IO |
|---|---|---|---|---|---|---|---|
| FAD/FMN | 0.911 | CKX7 Q9FUJ1 (ARATH) | dauA Q9HXE3 (PSEAE) | FAD/FAD | 0.52 | isoalloxazine 8/18 adenosine 18/18 ribityl 9/9 diphosphate 8/8 / isoalloxazine 17/18 adenosine 2/18 ribityl 9/9 diphosphate 8/8 |  |
| heme | 0.902 | CYT1 P07143 (YEAST) | GUCY1B1 Q02153 (HUMAN) | HEM/HEM | 1.00 | porphyrin 32/32 propionates 10/10 Fe 1/1 / porphyrin 32/32 propionates 10/10 Fe 1/1 |  |
| heme | 0.894 | Mtco1 P00397 (MOUSE) | CYBRD1 Q53TN4 (HUMAN) | HEA/HEM | 1.00 | porphyrin 30/30 propionates 10/10 Fe 1/1 / porphyrin 30/30 propionates 10/10 Fe 1/1 | Y |
| heme | 0.880 | NSHB1 O04986 (ORYSJ) | Mtco1 P00397 (MOUSE) | HEM/HEA | 0.98 | porphyrin 30/30 propionates 9/10 Fe 1/1 / porphyrin 30/30 propionates 10/10 Fe 1/1 | Y |
| PLP | 0.877 | BCAT2 O15382 (HUMAN) | cysM P9WP53 (MYCTU) | PLP/PLP | 0.87 | ring/methyl 7/7 phosphate 5/5 C4' 1/1 N1 1/1 O3 1/1 / ring/methyl 6/7 phosphate 5/5 C4' 1/1 N1 0/1 O3 1/1 | Y |
| adenine_nucleotide | 0.849 | HSPD1 P10809 (HUMAN) | nadE P18843 (ECOLI) | ADP/AMP | 0.84 | - / - | Y |
| heme | 0.843 | AHB1 O24520 (ARATH) | CYBRD1 Q53TN4 (HUMAN) | HEM/HEM | 0.98 | porphyrin 32/32 propionates 9/10 Fe 1/1 / porphyrin 32/32 propionates 10/10 Fe 1/1 | Y |
| carbohydrate | 0.841 | Gpi P06745 (MOUSE) | HK1 P19367 (HUMAN) | G6P/G6P | 0.81 | - / - | Y |
| lipid | 0.837 | NPC2 P61916 (HUMAN) | HHAT Q5VTY9 (HUMAN) | CLR/CLR | 0.60 | - / - |  |
| SAM/SAH | 0.835 | DOT1A Q581Z0 (TRYB2) | SMYD3 Q9H7B4 (HUMAN) | SAH/SAH | 1.00 | - / - |  |
