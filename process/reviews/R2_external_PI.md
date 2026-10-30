# R2 — External PI review of DESIGN.md v2 + PREREG.md

## Round-1 points: status
| R1 point | Status |
|---|---|
| 1 Site-level descent | Addressed for ortholog/paralog (A1, sequence alignment). **Not specified for remote homologs** (see change 2). |
| 2 Three-way split | Addressed (Q4, E2, A3). |
| 3 One primary estimand, rate ratios | Addressed (PREREG E1–E3, RR_c curves). |
| 4 Hidden-homology audit | Addressed (20k sample, correction). |
| 5 Independent events | Addressed (family pair × ligand class). |
| 6 Experimental ligand tier + base rates | Addressed. |
| 7 Trim A1; cut Dollo/TimeTree | Addressed; site age is still in, but first in the cut order. |
| 8 AF3 ≤ 12 jobs with decoy | Addressed (PREREG criteria are good). |
| 9 Tool positive control in-atlas | Addressed (named panel). |

## Remaining or new problems, ranked (concrete changes)
1. **E2 in the pair view is fixed in advance by τ.** TAU_PRIMARY is the 99.9th percentile of *unrelated* pairs, so
   about 1e-3 of roughly 1e12 unrelated pairs land above τ. That is about 1e9 pairs, orders of magnitude more than all
   homologous pairs combined. The pair-view "ancestry fraction" will therefore be about 0 whatever the biology is.
   **Change:** declare the **per-site nearest-neighbour view** (top-1 / top-10 composition, hidden-homology
   corrected) the primary answer to "how common". Keep the pair view as a stated base-rate statement ("per pair,
   homologs are RR× more likely to be similar"). Record this in PREREG now, before any tables are computed.
2. **Site equivalence for the remote-homolog tier is undefined.** A Foldseek hit at the protein level (E < 1e-3)
   or a shared PANTHER family can come from a domain that is *not* the pocket domain. **Change:** for remote
   homologs, require the same CATH superfamily for the *pocket domain*, or site equivalence through the Foldseek/
   TM-align residue alignment of the pocket domains (same Jaccard ≥ 0.3). Otherwise label the pair
   "homologous protein, non-equivalent site" and exclude it from descent.
3. **E3 is confounded by size.** Same ligand class and high cosine both track site volume (TOOLS caveat 3). **Change:**
   use Mantel–Haenszel strata = ligand class × site-volume quintile (both sites in the same bin, or bin of the mean),
   and report the size-only baseline OR beside it. Without this a significant OR is predictable from size alone.
4. **The "unrelated" definition depends on whether all-vs-all Foldseek finishes.** If the run falls back to
   "candidates only", the unrelated tier silently changes meaning. **Change:** freeze the fallback in PREREG.
   Unrelated = no Foldseek hit in the *exhaustive pairwise* Foldseek/TM-align run on every pair entering E2-NN, E3
   and the catalogue, with TM < 0.5 on the pocket domains.
5. **Freeze the remaining free parameters in PREREG:** the independent-origin rule (which LCA levels count as
   "≥ 2 deep levels"), the hidden-homology correction formula, the Ancestra–OMA gate threshold and the fallback
   if the gate fails (PANTHER family as the family label), and the ligand-class ChEBI mapping file version.
   *Rationale: these are the remaining forking paths.*
6. **The family cap in A2** ("capped per family by uniform subsampling with recorded weights") needs a fixed cap
   value in PREREG. Otherwise plant paralog families can drive the bootstrap.

## Cut for 13:00
- Cut A1 **site age** now, not on slippage. It is not needed for any question, and the independent-origin tier
  already uses deep conservation.
- Cut the CSLS sensitivity: TOOLS already says it penalises homologs. A size-only baseline is enough.
- Run the root-family-weighted sensitivity only for the NN view (one table).
- Keep the ECOD layer optional. The CATH topology from TED plus the Foldseek recheck is sufficient for the
  same-fold tier.

Otherwise none needed. v2 is a sound, feasible design once changes 1–3 are in PREREG.
