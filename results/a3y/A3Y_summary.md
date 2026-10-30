# A3Y: NN view split into descent / ligand-supported analogy / unexplained / undetermined (EXPLORATORY, not pre-registered)

Status: exploratory; independently re-implemented (results/a3y/VERIFICATION.txt, matches to 3 decimals). Code: scripts/a3y/a3y_nn_ligand_split.py (log: logs/a3y/run.log).
Tables: a3y_split.tsv (long, with CIs), a3y_wide.tsv (point estimates + conditional obs/exp rates), a3y_info.json.
Inputs: data/large/a2/fallback/nn_pairs.npz (A2 top-1, PREREG A.6 fallback classes), A3 `Labels` (experimental non-generic
classes), A1 site records (SITE_EQUIV_JACCARD = 0.3), tau = 0.7826 (results/a2/tau.json).

**Design.** Queries = 8,743 sites with >= 1 experimental non-generic ligand class. NN views: (a) top-1 cross-protein NN among
ALL 1.78 M sites (A2); (b) top-1 cross-protein NN among the 8,743 labelled sites (fp32 cosine, CPU). Categories:
descent = ortholog + paralog (same/between species) + remote homolog (orthologs/between-species paralogs covered by an A1
protein pair split into site-equivalent vs not; everything else "homologous, unmapped"); undetermined = undetermined +
same_fold_unclear; unrelated split into ligand-supported = sum over unrelated NN pairs with an experimentally labelled partner
of (same_i - exp_i) / N and unexplained = rest of unrelated (chance-level sharing, no sharing, or unlabelled partner).
exp_i = share of same class over random unrelated, cross-protein, labelled partners in the query's volume quintile (seed 0;
300 per query, >= 210 after excluding ribosomal partners; 41 queries with no partners [mostly no UniProt row, A.16] never
have an unrelated labelled NN, checked). CI: 1,000 cluster bootstraps of query sites by Ancestra root family (seed 0), exp_i fixed.
Small-molecule = A3 definition (excl. nucleic_acid, peptide, 'other'); queries restricted to small-molecule-labelled sites.
Ribosomal (rule in code): UniProt recommended name matches "ribosomal (subunit) protein" without enzyme/factor keywords, or a
Pfam "Ribosom*" family with an uninformative name -> 5,916 proteins, 1,121 labelled sites; "without" drops pairs with either side ribosomal.

**Split (share of query sites [95% CI])**
| NN view | outcome | ribo | cos filter | n | descent (site-equiv.) | ligand-supported excess | unexplained | undetermined |
|---|---|---|---|---|---|---|---|---|
| all sites | any non-generic | with | all | 8,743 | 0.693 [0.672,0.714] (0.153) | 0.001 [0.001,0.002] | 0.263 [0.245,0.281] | 0.043 |
| all sites | any non-generic | with | cos>=tau | 8,471 | 0.709 [0.687,0.728] (0.158) | 0.001 [0.001,0.002] | 0.248 [0.232,0.268] | 0.042 |
| all sites | any non-generic | without | all | 7,598 | 0.713 [0.690,0.733] (0.155) | 0.000 [0.000,0.001] | 0.248 [0.230,0.269] | 0.038 |
| all sites | small molecule | with | all | 4,817 | 0.754 [0.730,0.777] (0.160) | 0.000 [0.000,0.001] | 0.216 [0.196,0.238] | 0.030 |
| all sites | small molecule | without | cos>=tau | 4,639 | 0.773 [0.749,0.795] (0.165) | 0.000 [0.000,0.001] | 0.198 [0.178,0.221] | 0.028 |
| labelled only | any non-generic | with | all | 8,743 | 0.438 [0.406,0.475] (0.050) | 0.097 [0.084,0.112] | 0.433 [0.405,0.461] | 0.031 |
| labelled only | any non-generic | with | cos>=tau | 5,039 | 0.611 [0.573,0.645] (0.078) | 0.111 [0.092,0.132] | 0.255 [0.233,0.280] | 0.024 |
| labelled only | any non-generic | without | all | 7,259 | 0.465 [0.427,0.500] (0.045) | 0.049 [0.040,0.058] | 0.450 [0.420,0.483] | 0.035 |
| labelled only | any non-generic | without | cos>=tau | 4,029 | 0.664 [0.629,0.697] (0.074) | 0.047 [0.036,0.059] | 0.262 [0.235,0.290] | 0.027 |
| labelled only | small molecule | with | all | 4,817 | 0.508 [0.463,0.552] (0.049) | 0.047 [0.037,0.059] | 0.406 [0.370,0.445] | 0.039 |
| labelled only | small molecule | without | all | 4,694 | 0.519 [0.472,0.561] (0.050) | 0.046 [0.037,0.058] | 0.395 [0.361,0.438] | 0.040 |
| labelled only | small molecule | without | cos>=tau | 2,848 | 0.685 [0.640,0.723] (0.074) | 0.049 [0.036,0.064] | 0.237 [0.207,0.271] | 0.029 |
Remaining rows (all 16 combinations, plus descent non-equivalent / unmapped) in a3y_split.tsv. Site-equivalent descent is a
lower bound: A1 covers few of the NN homolog pairs (unmapped homologous 0.53 of queries in the all-sites view; A1-mapped but
non-equivalent only 0.008).

**Conditional rates among unrelated NN pairs with a labelled partner** (a3y_wide.tsv; observed vs expected same class):
all-sites view: partner labelled for only 0.26% of queries (obs 0.65 vs exp 0.17, any class; tiny n). Labelled-only view:
any class 0.37 vs 0.18 (with ribosomal), 0.29 vs 0.20 (without); small molecule 0.16 vs 0.06 (with), 0.17 vs 0.07 (without);
at cos>=tau: any 0.49 vs 0.19, small molecule 0.23-0.24 vs 0.06-0.07.

**Findings (exploratory; descriptive)**
1. Among ALL sites, the top-1 NN of a labelled site is a homolog for ~0.69 (0.75 for small-molecule sites); the unrelated
   ~0.26 is almost entirely "unexplained" because its NN partner has no experimental label (99% of unrelated partners), so
   ligand support is not assessable in this view - the ~0.001 excess reflects label coverage, not absence of analogy.
2. Restricting the search to labelled sites, ligand-supported analogy above chance = 0.097 [0.084,0.112] of queries; about
   half is ribosomal (0.049 without ribosomal proteins); small-molecule classes 0.047 [0.037,0.059], unaffected by the
   ribosomal exclusion. With cos >= tau it is 0.11 (any) / 0.05 (small molecule), and unexplained drops to ~0.24-0.26.
3. Even in the labelled-only view, unexplained (unrelated NN without above-chance shared ligand) ~0.40-0.45 exceeds
   ligand-supported analogy ~8-9 fold for small molecules.

**Caveats.** Labelled-only NN is a forced choice within a small set (8.7k), so its partners are often far (only 5,039/8,743
reach cos >= tau); expected_i ignores the cosine selection (volume quintile is the only matching); the split of unrelated
into supported vs unexplained relies on PREREG A.6 fallback "unrelated" (annotation-based; hidden homology h ~0.002 in A2);
bootstrap does not resample random partners; ribosomal rule is name/Pfam-based and not externally validated.
