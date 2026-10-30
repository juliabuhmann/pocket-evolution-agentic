# R1 review — data engineering / compute / algorithms (DESIGN draft v1)
## Verdict
Feasible, with changes. The pocket/kNN side is cheap. Three real risks: (1) AF3 is NOT installed and the GPUs here are
Quadro RTX 6000 (CC 7.5, Turing), not 4090s; (2) kNN top-200 truncation corrupts the "high-similarity" decomposition;
(3) ligand/TED/positive-control coverage is thin, so the convergence side must be sized for small n.
## What is on disk (verified)
- data/large: fp16.npy 1.37 GB (1,788,750 x 384), knn_idx 1.43 GB (int32), knn_sim 0.72 GB (fp16), pocket_meta.parquet
  (cols: pocket_id, accession, fragment, taxid, burrow_score, volume, site_volume, plddt, residues "A:20 A:39 ...", centre).
- 453,269 proteins, 3.95 pockets/protein (median 3, max 406). 16,636 pockets are fragment >1 (large proteins, AFDB F2..Fn):
  residue numbers are fragment-local -> must be offset (AFDB fragments are 1400-aa windows with 200 stride; check) before any
  mapping to UniProt/TED/BioLiP. Not mentioned in DESIGN §2. Species mix: soybean 172k, maize 107k, 39947 (rice) 99k, zebrafish 99k,
  human 90k, Arabidopsis 86k, mouse 82k, rat 81k -> plants+rodents dominate.
- Ancestra: running (started 19:47, 32 threads). stage families done in 479 s (RSS 2.8 GB); now "scores". Benchmark in TOOLS.md:
  816k proteins/8 thr = 2.65 h; with 32 thr expect finish ~21:30-22:30, not guaranteed (merge stage scales poorly). No output yet.
- Tools: foldseek 10.941cd33 and mmseqs present in conda_envs/ancestra (yes). Bio/parasail are NOT installed in ancestra env
  (pocketcompare env has faiss, pandas, pyarrow); alignment library must be installed (uv pip install parasail biopython) or avoided.
- Static data: SIFTS (2 tsv), BioLiP.txt.gz (989k rows), M-CSA, OMA flat files, AFDB clusters v6, NCBI taxdump, TED subset
  (794,612 domains, 401,328 of 453,269 atlas proteins = 88.5 %; TED is on AFDB **v4** accessions/coordinates, atlas is **v6**).
  coverage.tsv: UniProt annot 93.8 %, Pfam 79.6 %, Gene3D 66.8 %, UniProt binding site 13.4 % (ChEBI 12.9 %), BioLiP 2.9 %,
  OMA entry 67 %, in OMA group 57 %, AFDB cluster 85 %, M-CSA 436 accessions (0.1 %).
- Not on disk: TimeTree, Omelchenko analogous-enzyme list, Riziotis pair list, CATH/ECOD definitions beyond TED labels, any
  AF3 database (uniref/mgnify/pdb_seqres), AF3 python env.
- AFDB v6 structures: per-proteome tars (143 GB total, cif.gz + pdb.gz per entry, tar random access needs an index; swissprot
  tars 28/40 GB). Reading ~100k structures out of tars is I/O-bound but OK (build one tar index per proteome once).
## Scale estimates per step
| step | size | cost | verdict |
|---|---|---|---|
| Site merging (Jaccard>=0.5 within protein) | 1.79M pockets, <=406/protein, mostly <10 | numpy/numba per protein, minutes | OK (do on residue sets, not pandas apply) |
| kNN directed pairs | 358M; ~200-250M undirected after symmetrisation; minus same-protein | int32 numpy arrays, 1.4 GB each | OK in RAM if chunked; NEVER pandas-merge on 358M rows with object keys |
| Exact all-pairs scan (proposed) | 1.6e12 unordered pairs x 384 | ~1.2 PFLOP fp16; RTX6000 ~40-60 TFLOP/s realistic -> ~10-25 min over 4 GPUs incl. thresholding | OK, see change 1 |
| Ortholog protein pairs (Ancestra) | est. 5-30 M (553k proteins, ~10-50 orthologs/protein across 46 sp; plant/rodent blow-ups) | read OrthoXML/pairs file once | size unknown until run ends |
| Ortholog site pairs | x (sites_A x sites_B) ~16 -> 100-500 M if all-vs-all | too big to fully materialise with alignment | sample (change 3) |
| Pairwise alignment for residue mapping | 5-10 M pairs x ~400x400 aa | parasail ~1e4 pairs/s/core -> 10 M / 64 cores ~ 15-30 min incl. python overhead; ~1 h with Biopython | OK with parasail; Biopython too slow beyond ~1 M |
| Random-pair null (>=10 M) | trivial (gather + dot) | seconds on GPU | OK, but see change 2 on stratification |
## Foldseek
- Installed (conda_envs/ancestra/bin/foldseek). All-vs-all on 453k chains is unnecessary and not requested.
- Define candidates: pairs that are "unrelated" by sequence/CATH/Pfam AND above a similarity threshold AND both ligand-labelled.
  Expected size: unknown, plausibly 1e4-1e6 site pairs, 1e4-1e5 unique domains/proteins. Pairwise foldseek per pair is wrong
  (per-process overhead). Right mode: createdb on unique candidate chains/domains; `foldseek search` (default prefilter+3Di+TM
  aln, `-e 1e-2 --max-seqs 2000 -a`) candidates vs the same DB (or vs all 401k TED-covered atlas chains for a stronger
  "no detectable homolog" claim); then look up pair membership in the result. 100k x 100k default search on 64 CPUs ~ 10-40 min;
  --exhaustive-search 1 on all candidate pairs only if candidate list <~ 50k pairs (then `foldseek` with --alignment-type 2, TM).
- TED domain-level Foldseek: feasible only for a bounded set (<~100k domains). Needs cutting domains out of v6 cif/pdb in tars
  using TED ranges. Caveat: TED ranges are from v4 models; v6 may have different sequences/numbering for some proteins -> check
  per-protein UniProt length/sequence identity between v4 TED chain and v6 before cutting (not done anywhere yet). For first
  pass use whole-chain Foldseek + TED CATH T-level labels; do domain-level only for the 3-5 deep-dive pairs (TM-align on cut domains).
- Per-chain TM-scores of whole multi-domain chains under-detect shared domains; use `--alignment-type 2` + report max of
  query/target coverage, and use TED domain labels (CATH superfamily) as the primary ancestry call.
## AF3 co-folding (highest risk)
- repos/alphafold3 is only a source clone: no venv, no jax, no built C++ extension, no run. Weights: data/af3_models/af3.bin
  (1.15 GB, already decompressed, Jun 4 date) exists. Install (uv sync + cmake build + jax[cuda12] wheels) is 30-90 min of
  unknown-failure work. Start it NOW on a side agent, with MSA/template pipeline disabled (use precomputed JSON).
- Hardware: nvidia-smi shows 4 x Quadro RTX 6000 24 GB, compute capability 7.5, not RTX 4090 (8.9). AF3 docs
  (docs/performance.md l.238-255, 306) warn of numerical issues on CC 7.x: need XLA_FLAGS=--xla_disable_hlo_passes=
  custom-kernel-fusion-rewriter and xla attention (no flash), bf16 is emulated -> slower (guess 2-4x). Per job
  (<=500 tokens + ligand, 5 samples): ~3-8 min + 1-3 min compile per token bucket. 40 jobs / 4 GPUs ~ 1-2 h wall if
  install works; 24 GB limits tokens to ~1000-1300. Treat as unverified until a smoke test runs (use a human protein with a known
  PDB ligand complex first).
- MSA coverage: precomputed only human (20,293 files) and yeast (6,039). Proteins from other species have no MSA; there is
  no AF3 sequence database on disk (fetch_databases.sh = ~250 GB, violates budget). Options: restrict deep dives to
  human/yeast proteins (+ one partner from any species with ColabFold-server MSA converted to AF3 unpaired-MSA JSON; internet
  works), or run MSA-free (poor, flag). The cached MSAs are for AFDB v4 sequences: verify exact string equality to the v6
  sequence of each target before use (DESIGN says it; make it an assert in the job-builder).
## Coverage gaps and pitfalls for the convergence arm
1. Ligand-labelled sites are a small subset (UniProt ChEBI binding 12.9 % of proteins; BioLiP 2.9 %). Pairs needing labels on
   both sides AND unrelated AND high similarity may be only dozens-hundreds; and experimental-only (ECO:0000269 / PDB) smaller.
   Pre-compute these counts from the existing tables before committing to the A3 design; A3 must report CIs for small n.
2. BioLiP/SIFTS to UniProt residue mapping: pdb_chain_uniprot gives only range start/end offsets (no per-residue map;
   insertion codes, gaps, tags break offsets). Safer: align BioLiP receptor sequence (BioLiP column "receptor sequence") to the
   UniProt sequence, take identity as QC, and drop chains below ~90 % identity. Add as a script with a toy test.
3. UniProt binding-site positions refer to the UniProt 2026_03 canonical sequence; AFDB v6 may differ (6.2 % of atlas
   accessions have no UniProt annotation row, other differences untested). Add length/sequence-identity check per accession
   (FASTA is already downloaded) and drop mismatches.
4. M-CSA has only 436 atlas accessions -> positive controls (Riziotis convergent pairs) will have n < ~20 pairs with both
   members in the 46 proteomes; Omelchenko list is not on disk (needs curation/retrieval). Say so; do not promise recall numbers.
6. TimeTree is not fetched. Use NCBI-taxonomy LCA rank or Ancestra guide-tree level as an ordinal axis.
## Memory / algorithmic pitfalls
- All arrays fit RAM (total <6 GB); problems come from pairs: 358M-row DataFrames (each int64 col 2.9 GB, joins x3-5 copies).
  Use int32 numpy, np.memmap, chunk by query block, map protein->(family id, HOG id, CATH T id) via small lookup arrays.
- fp16 cosines: resolution ~5e-4 near 0.8-1.0; near-duplicate pairs tie; use fp32 accumulation for the thresholds and null,
  keep fp16 only for storage (matmul with fp16 inputs + fp32 accumulate on Turing is fine).
- Top-200 lists are saturated by same-protein/site duplicates, in-species paralogs and rodent/human orthologs; true cross-family
  neighbours are pushed out for queries in big families. After removing same-protein pairs the effective list is often < 200
  distinct families. Consequence: class shares "among top-200" are biased toward ancestry.
## Proposed changes (ranked)
1. **Replace/augment kNN-based pair universe by exact threshold enumeration on GPU.** Stream 1.79M x 1.79M blocks (fp16 in,
   fp32 acc), (a) accumulate a full similarity histogram (exact null, no 10 M sampling noise; per-query CSLS term r_q = mean of
   top-10 from existing kNN), (b) emit every pair above the global thresholds (99.99th pct ~ 1.6e8 pairs; fit in 2-3 GB as
   int32+int32+fp16), and (c) per-class histograms by looking up class on emitted pairs. This removes the 200-neighbour
   truncation and makes "fraction of high-similarity pairs by class" exact. ~15-30 min coding + 10-25 min run. Keep kNN for
   rank-based definition (a) only.
2. **Compute class priors analytically, not by uniform sampling.** P(class | random) comes from counts: ortholog pairs (list),
   family pair counts sum_f n_f^2, etc. A uniform 10 M sample holds only ~100s of ortholog pairs. For the sim-distribution of
   each class, sample stratified per class (e.g. 1 M each). Needed for the "enrichment" ratio to have non-degenerate denominators.
3. **A1 ortholog scale cap.** Do not materialise all site pairs. Pipeline: (i) all 1:1 orthologs for 8-10 focal species pairs
   (human-mouse/rat/zebrafish/yeast/fly/Arabidopsis...) and (ii) per LCA level a stratified random 200-500k protein pairs
   (+ matched-identity paralog pairs). Use Ancestra's family MSA (famsa) for residue mapping if the run keeps it
   (check data/ancestra/run_accurate/ after finish); else parasail. Estimate ~2-5 M alignments, < 30 min.
4. **Start the AF3 install + smoke test immediately** (side agent, GPU 3), CC 7.5 flags above, with a go/no-go at ~00:00. If no-go:
   deep dives use structure/pocket superposition + literature + PDB complexes (BioLiP) as evidence, and AF3 is declared not done.
   Also check `pip` internet access for jax wheels now.
5. **Foldseek once, in batch, on candidate domains** (see Foldseek), not per-pair; no all-vs-all; TED-domain cutting only for deep dives.
6. **Pre-count the convergence-eligible set** (unrelated + both ligand-labelled + above threshold) as soon as classes exist
   (~by 01:00) and set A3/A4 ambitions from that number. Add mapping QC (item 2, 3 above) before labels are used.
7. **Insure Ancestra**: 32 of 64 CPUs idle. Launch `fast` preset on 24 threads now (1.75 h vs 2.65 h benchmark) as fallback, or
   at least prepare the OMA/eggNOG/PANTHER-based fallback classifier (UniProt xrefs already on disk: OMA 49 %, eggNOG 54 %,
   PANTHER 80 %). Decision rule: if `accurate` has not finished by 00:30, switch to `fast`/xref-based.
## What to cut if time runs short (in order)
1. AF3 cofolding (keep 1-2 smoke-tested cases only, or none). 2. Phylogenetic-profile/Dollo gain-loss in A1. 3. M-CSA/Omelchenko
recall controls beyond a descriptive table. 4. Domain-level Foldseek and per-class ligand curves (keep global calibration).
5. Weighting variants (iii), keep (i) and (ii). Never cut: relationship classifier tests, null/enrichment, experimental-only
ligand replication, independent re-verification.
## Critical path
Ancestra finish (~21:30-22:30, risk) -> ortholog/family tables -> relationship-class lookup per protein pair -> exact GPU scan
(+ decomposition A2) -> convergence candidate pre-count -> Foldseek batch on candidates -> ligand calibration A3 -> deep-dive
selection (~06:00) -> structure analysis (+ AF3 if smoke test passes) -> independent verification (10:00) -> REPORT (12:30).
Parallel, off critical path: site merging, TED/Gene3D domain assignment, ligand mapping, A1 alignments, AF3 install.
Timeline in DESIGN §7 is realistic only if AF3 is treated as optional and the GPU scan (change 1) replaces sampling.
