# Tools: BURROW, pocketcompare, the AFDB pocket atlas, Ancestra

What each tool does, how to run it here, what its authors validated, and the caveats that matter for
**separating pocket similarity due to shared ancestry (orthology/homology) from convergence**.
Numbers are quoted from the tool repos (paths relative to `repos/`). All four tools were built by AI agents
and their documentation says no human has checked them. Anything marked *checked here* was rerun in this
workspace on 2026-10-28; everything else is taken from the docs and has not been re-verified.

Repos are pinned in `scripts/setup_repos.sh`. Environments are built by `scripts/install_envs.sh`:

```bash
bash scripts/install_envs.sh all                       # idempotent; logs to /tmp/install_envs_logs
source conda_envs/pocketcompare/bin/activate           # burrow + pocketcompare (uv venv, Python 3.12)
conda activate "$PWD/conda_envs/ancestra"              # Ancestra + diamond/mmseqs2/famsa/FastTree/foldseek
```

---

## 1. BURROW: pocket finder (`repos/burrow`)

- **What it does.** Finds and ranks ligand-binding pockets in PDB/mmCIF files and AF models. It uses no
  neural network: a 1 Å solvent grid (LIGSITE PSP ≥ 2), 84 analytic per-point features (ray-cast buriedness,
  depth, chemistry), a LightGBM point scorer, and a LightGBM pocket ranker on 76 pocket descriptors
  (`docs/METHOD.md`). Ligands, waters, ions and glycans are stripped.
- **AF mode** (`--af-mode`, `docs/AF_MODE.md`). Prunes runs of residues with pLDDT < 50 and soft-occludes
  low-pLDDT atoms. The authors report that its recall equals simply dropping pockets with pLDDT < 70; its real
  value is removing hallucinated pockets (6.6 % → 0.1 % on training data, out-of-fold).
- **CLI.** `burrow predict <files|dirs> --out OUT [--af-mode] [--preset default|accurate|fast] [--output-rule region] [--device cuda:0]`.
  Writes `<stem>.csv` (`rank,score,center_x,center_y,center_z,residues`) and `<stem>.points.csv`.
  For this project you do not call it directly: `pocketcompare describe` runs it internally with a pinned
  model and settings.
- **Validated** (`README.md`):

  | Benchmark | BURROW | Comparators |
  |---|---|---|
  | LIGYSIS top-N+2, DCC ≤ 12 Å | 72.5 % | fpocket+PRANK 60.4, P2Rank 52.6 |
  | AF set, 2,526 AFDB v6 models | 64.5 % | P2Rank 13.1 points lower |

- **Limitations.**
  - Much of the margin comes from ion sites; on non-ion ligands the gain is +2.2.
  - No gain on apo/cryptic sites or on interfaces.
  - About 70 % of known ligand sites are found in AF models, so **absence of a pocket is weak evidence of
    absence**. This matters for presence/absence phylogenetic profiles.

## 2. pocketcompare: pocket fingerprint and similarity (`repos/pocketcompare`)

- **What it does.** Turns each pocket into a **384-d unit vector** (frozen method
  `pocketcompare-final:A4b:n1_linear|raw`, v1.0.0). Similarity is the dot product (= cosine).
  1. BURROW pockets (default preset, `all` ranker, region output rule) are merged into units.
  2. The described site is "sph8": all buried grid points within 8 Å of the buriedness-weighted pocket centre.
  3. A 627-d hand-crafted descriptor is built (typed cavity histograms, 28 typed pair-distance distributions,
     USR moments, global/size terms, lining chemistry).
  4. Three linear heads (627 → 128) are applied; their outputs are L2-normalised, concatenated and scaled by 1/√3.
  5. Training (`docs/METHOD.md`): InfoNCE + BCE on BLiPS ligand-sharing pairs, ligand-shell vs detected-pocket
     pairs and AF-dimer interface pairs. **Pairs from the same homology group were masked out as negatives.**
  - No sequence, fold or ligand identity goes into the vector. Config/model files are checked by sha256 on load.
- **CLI.**

  ```bash
  pocketcompare describe model.cif.gz --af-mode -o q.parquet          # all pockets of a structure
  pocketcompare describe x.cif --residues A:43,A:45 --locate burrow -o s.parquet   # a known site, DB-comparable
  pocketcompare compare a.parquet b.parquet --top 5 -o pairs.tsv
  pocketcompare index fps.parquet -o idx/ --kind flat|ivfpq
  pocketcompare search q.parquet idx/ -k 50 [--rerank 100] [--exclude-self] -o hits.tsv
  ```

  - Python: `pocketcompare.fpindex.read_table(path)` returns (meta DataFrame, float32 (n, 384), method record).
  - `describe` does **not** apply the atlas keep-filters (score ≥ 0.03, mean lining pLDDT ≥ 70).
- **Validated** (pre-registered, homology-controlled splits: no test protein has a training homologue at
  MMseqs2 ≥ 30 % identity or Foldseek TM ≥ 0.5; `docs/RESULTS.md`):

  | Test | pocketcompare | Baseline | Outcome |
  |---|---|---|---|
  | TOUGH-M1 test (fold-unrelated ligand-sharing pairs), detected pockets | ROC-AUC 0.699 | BURROW descriptors 0.546; global TM-score 0.439 | +0.154 [+0.050, +0.289], robust |
  | Temporal hold-out (PDB after 2025-11-12, 6,171 pairs) | 0.752 | 0.671 | replicates |
  | ProSPECCTs P5.2/P6.2/P7 | 0.740 | 0.718 | not supported (p = 0.27) |
  | AF model vs holo crystal (BLiPS-test) | 0.723 vs 0.728 | – | no AF penalty |
  | Blind proteome search, hit@100 of ~14k pockets | 0.078 | chance ≈ 0.007 | low early precision |
  | Unseen ligand chemotypes | 0.685 | BURROW descriptors 0.770 | worse than baseline |

  - The independent verifier re-derived the headline numbers (`pocketcompare-agents/reports/verification_final.md`).
  - Statistical power was low: the minimum detectable effect is ≈ 0.12 AUC.
- **Runtime.** 0.13–0.42 s per structure; about 380 structures/s on one 64-core node with 4 GPUs.
  An exact FAISS search over 116k pockets takes 7.3 ms per query.

### Caveats for orthology vs convergence

1. **The method was optimised for the convergence regime, and it is weaker than sequence/fold methods at
   homology.** It was trained with homologous pairs masked and evaluated on fold-unrelated pairs.
   - On homology-dominated benchmarks it loses to fold and sequence methods: Vertex 0.822 vs Foldseek-TM 0.910
     and ESM-2 0.837; PPIPS ortholog interfaces MRR 0.683 vs ESM-2 0.954.
   - Pocket similarity is therefore **not a proxy for orthology**. Orthology must come from Ancestra
     (sequence), and homology must be checked independently (MMseqs2/Foldseek).
2. **Homology still dominates nearest-neighbour lists**, because homologous proteins have near-identical
   pockets.
   - In the kinase demo with the precursor descriptor, 75 % of the non-self top-10 hits of ATP-site pockets
     were kinase pockets, 16× the size-matched expectation (`pocketcompare-agents/reports/proteome_demo.md`).
   - Raw neighbour statistics are therefore confounded by family size and redundancy. Stratify pairs into
     orthologous / paralogous (same HOG) / homologous-not-same-HOG (MMseqs2/Foldseek hit) / unrelated, and
     compare score distributions within each stratum.
3. **Size bias.** In ligand-defined benchmarks, ligand heavy-atom count alone gives AUC 0.95. The sph8 site
   removes most of this, but site size and similarity are still correlated.
   - Report a size-only baseline (−|Δ log site_volume_A3|).
   - Stratify by size, or use size-matched backgrounds, before claiming convergence.
4. **Hubness.** On the human set, top-10 in-degree skewness is 1.62 (max in-degree 93).
   - CSLS (s − (r_a + r_b)/2, with r = mean top-10 similarity; `pocketcompare.similarity.csls_r`) reduces it
     to 0.55.
   - Use CSLS for kNN graphs and clustering, **not** for retrieval benchmarks: it lowered TOUGH-M1 AUC from
     0.698 to 0.641.
5. **No calibrated threshold.** Human AFDB, pairs from different proteins: median 0.11, p99 0.62, p99.9 0.77.
   Nearest-neighbour median 0.82. Use ranks, per-query z-scores, or an empirical background (random pairs of
   matched size, ideally matched taxon pair). Do not re-normalise the stored vectors.
6. **Compare like with like.** Ligand-shell and detected-pocket vectors of the same site have median cosine
   only 0.87 (p10 0.54–0.65). Always use detected pockets (`--locate burrow`) when querying the atlas.
7. **What is described.**
   - Cofactors and metals are stripped, so heme and NAD sites are described as empty cavities.
   - The fixed 8 Å sphere covers only the core of large sites.
   - One site can be split into 2–3 pockets; merge by residue Jaccard ≥ 0.3–0.5 when you need sites.
   - PPI-modulator pockets are not recognised across families (AUC 0.552).

## 3. The AFDB pocket atlas (`$ATLAS_DIR`, read `POCKETOME.md`)

- **Coverage.** Only **tier 1** exists: 46 AFDB v6 reference proteomes, 162 work units, **555,846 models of
  552,810 accessions** (human has 3,036 extra fragment models across 215 accessions), and **1,788,750 kept
  pockets**. Tiers 2 (Swiss-Prot) and 3 (rest of AFDB) have not been run.
- **Settings** (from Parquet schema metadata):
  - `af_mode=true`, `unit=merged`, `min_points=10`, backend `fast`, `cuda:0`.
  - Keep-filters: BURROW score ≥ 0.03 and mean lining pLDDT ≥ 70.
  - `config_sha256 b3ea8fe9…6a36a0c`, identical to `repos/pocketcompare/configs/final_method.yaml`.
- **Layout.**
  - `pockets/tier1/<unit:06d>.parquet`: one row per pocket. Columns: `pocket_id`
    (`AF-<acc>-F<frag>-model_v6:m<k>`), `accession`, `fragment`, `taxid`, `organism`, `burrow_score`,
    `volume_A3`, `site_volume_A3`, `residues` (`A:20 A:39 …`), `plddt_*`, and `fingerprint` as
    `fixed_size_list<halffloat>[384]`.
  - `structures/tier1/…`: one row per model.
  - `worklist.parquet`: unit → source tar, taxid.
  - `tar_index/<tar>.parquet`: member name → byte offset/size, which allows random access into the AFDB tars.
  - `ncbi/`: `rankedlineage.dmp` and `merged.dmp` only. There are no `nodes.dmp`/`names.dmp`, so it cannot
    build a tree for Ancestra; see §5.
- **Fragments.** Residue numbers are UniProt positions only for F1. Fragments duplicate sites and are not
  deduplicated in the atlas.
- **Recompute check (*checked here*).** `scripts/check_atlas_fingerprint.py --unit U --n N`:
  1. extracts the model from the v6 tar through `tar_index`;
  2. runs `pocketcompare describe --af-mode` on CPU;
  3. joins on `pocket_id`.
  - Units 0 (human), 120 and 161, 3 structures each:
    - every atlas pocket was reproduced;
    - recomputed extra pockets were all ones the keep-filters drop;
    - max |Δ| was 6.07e-5, and every element was within one float16 step of the stored value.
  - 99.7–100 % of float16 elements are bit-identical. The rest differ by exactly one float16 step where the
    float32 value lies on a rounding midpoint, i.e. sub-1e-7 CPU-vs-GPU differences.
  - POCKETOME's "≤ 6e-5" is a rounded figure; the true float16 bound in [0.125, 0.25) is 6.1e-5.
- **Pitfalls** (POCKETOME §6). Taxon sampling is uneven: 46 proteomes, dominated by plants, animals and
  pathogens, with few archaea. Filters remove low-pLDDT and disordered proteins.

## 4. Ancestra: orthology / HOG inference (`repos/ancestra-mvp-ai`, frozen tag `freeze-v1`)

- **What it does.** Infers hierarchical orthologous groups (HOGs) by progressive reconstruction of ancestral
  proteomes. It walks a rooted guide species tree from the leaves up, one level at a time, for all families
  together. It is related to SYNERGY, Hieranoid and OMA/FastOMA.
  - **S0 families.** DIAMOND clustering at 30 % identity / 50 % coverage, then all-vs-representatives search,
    connected components, and Leiden splitting of components > 7,500 genes. No reference database is used.
  - **S2 scoring.** Within families: DIAMOND, then MMseqs2 `align` for the pairs DIAMOND missed (the default
    `hybrid` backend).
  - **S3 merge (numba).**
    - Pair score = bits / max self-score.
    - Mutual-best seeds, in-paralog absorption and fission repair.
    - Ambiguous clusters at divergent nodes are re-decided with local gene trees: FAMSA + FastTree in
      `accurate`, NJ in `fast`.
    - Deep-node species-overlap absorption.
  - **There is no gene-tree/species-tree reconciliation.** The guide tree is fixed input and sets the HOG levels.
    - A random guide tree costs 16.4 F-points on OrthoBench.
    - Use the NCBI taxonomy tree, which the authors recommend.
  - **Optional layers.**
    - Gene order (synteny): tie-breaking and veto.
    - `--family-rescue 3di|both`: Foldseek 3Di. This one lowered OrthoBench test F by 5.0 and is off by default.
- **Inputs.**
  - One FASTA per species: the file stem is the species/leaf name, IDs must be unique across files, and there
    should be one protein per gene.
  - A rooted Newick tree whose leaves match the file stems. Internal node names become HOG levels.
  - Optionally, `--gene-order DIR` with `<species>.parquet` files (columns `protein_id, gene_id, contig, start,
    end, strand, order, contig_n, primary, source`).
- **Outputs.**
  - `hogs.orthoxml`: OrthoXML 0.5, XSD-validated, nested `orthologGroup`/`paralogGroup` with a `TaxRange` at
    every guide-tree level, and readable by pyham.
  - `pairs.tsv`: `gene_a gene_b level`, i.e. pairwise orthologs with the level of their LCA.
  - `orthobench_ogs.txt`: root-level groups.
  - `manifest.json`: versions, per-stage wall time and RSS.
  - `stages/`: resumable checkpoints.
  - `scripts/verify_orthoxml.py OUT` runs 8 integrity checks.
- **CLI.** `ancestra run --proteomes DIR --tree guide.nwk --out OUT --preset accurate|fast --threads N
  [--gene-order DIR]`, `ancestra eval --truth T --pred P`, and
  `python -m ancestra.speciestree ncbi --proteomes *.fa --taxdump DIR --leaf-naming qfo --out guide.nwk`.
  The `qfo` leaf naming expects `UPxxxx_<taxid>` file stems.
- **Validated performance.**

  **OrthoBench test split** (36 RefOGs):

  | Method | F |
  |---|---|
  | Ancestra `accurate` | 76.2 (P 69.5, R 84.2) |
  | Ancestra `fast` | 74.8 |
  | OrthoFinder 3.2 | 69.7 |
  | SonicParanoid2 | 70.4 |
  | OMA HOGs | 60.4 |

  - Ancestra `accurate` minus OrthoFinder is +6.5 pp with 95 % CI [−6.5, +18.1]. This is **not shown
    non-inferior** under the pre-registered −3 pp margin.

  **QfO 2022** (78 proteomes), Ancestra `accurate`:

  | Measure | Ancestra `accurate` | Comparators |
  |---|---|---|
  | SwissTree TPR/PPV | 0.721/0.926 | OrthoFinder 0.825/0.917 |
  | TreeFam-A TPR/PPV | 0.583/0.921 | OrthoFinder 0.737/0.918 |
  | VGNC | 0.980/0.982 | – |
  | GO / EC concordance | 0.475 / 0.899 | – |

  - Ancestra is high-precision but **clearly lower recall than OrthoFinder**.
  - Recall non-inferiority fails against InParanoid 5 and SonicParanoid2.
  - The QfO scores were not independently recomputed; the OrthoBench scores were.
- **Disclosures** (`docs/DISCLOSURES.md`).
  - Dev and test were not blind, and the dev set was reused in 243 runs.
  - S0 family completeness is 0.72 (sequence-similarity ceiling ≈ 0.82), so distant homologs are often split
    into separate families.
  - Output depends slightly on Newick child order.
  - It needs one protein per gene.
  - Gene order gave no measurable gain: −0.1 F when removed on OrthoBench.
- **Runtime** (`results/scaling*/summary.md`; shared nodes):

  | Proteomes / proteins | Preset, threads | Wall | CPU-h | Peak RSS |
  |---|---|---|---|---|
  | 32 / 355k (QfO) | `accurate`, 8 | 0.92 h | 6.0 | 5.7 GB |
  | 64 / 816k (QfO) | `accurate`, 8 | 2.65 h | 16.3 | 25.1 GB |
  | 64 / 816k (QfO) | `fast`, 8 | 1.75 h | 10.6 | 25.1 GB |
  | 125 / 523k (UniProt) | `fast`, 12 | 0.40 h | 3.3 | 7.6 GB |

  - CPU-h scales as proteins^1.16 for `accurate`.
  - The peak RSS is reached in S2.
- **Install / tests / example** (*checked here*; see the summary at the end of this file).

### Caveats for orthology vs convergence

- **What Ancestra gives.**
  - HOGs at every guide-tree level: a HOG at level X is the set of descendants of one ancestral gene in X.
  - Ortholog pairs with their LCA level.
  - Paralogy is implicit (two genes in the same HOG at level X that are not orthologs).
  - This is exactly the "shared ancestry" label we need for pocket pairs, at a chosen depth.
- **Not in the same HOG ≠ unrelated.** Recall is limited: TreeFam-A TPR 0.58 and S0 completeness 0.72.
  - Many truly homologous pairs end up in different root HOGs or families, especially at deep divergences
    (bacteria vs eukaryotes) where pocket similarity is most interesting.
  - A "convergent" call therefore needs an **independent homology screen**: MMseqs2 profile search and
    Foldseek/TM-align on the two proteins, ideally restricted to the pocket-lining domain.
  - Otherwise false-negative orthology will be read as convergence.
- **Precision is high** (PPV ≈ 0.92), so "same HOG" is a reliable positive label for shared ancestry.
- Shared ancestry also includes **paralogs** (same root HOG, different subHOG) and homologs that share only a
  domain. Multidomain proteins can share a pocket domain without sharing a HOG.
  - Classify pocket pairs by domain (e.g. the pocket-lining residues' Pfam/CATH/TED domain), not only by
    protein.
- **Taxonomic depth.** The guide tree spans bacteria, archaea and eukaryotes. Deep levels such as
  "cellular organisms" are where Ancestra is least validated: the deep-node threshold was tuned only on QfO.

## 5. Running Ancestra on tier 1: plan, estimate, run

- **Sequences: take them from the AFDB v6 model files**, not from current UniProt. `scripts/build_ancestra_inputs.py`:
  - reads `_entity_poly.pdbx_seq_one_letter_code_can` and `_ma_target_ref_db_details` (accession, gene name,
    taxid, align begin/end, UniProt CRC64) from every model;
  - stitches human multi-fragment proteins back together;
  - checks every sequence against the CRC64 of the full UniProt sequence.
  - Rationale: protein IDs and numbering then match the atlas 1:1. The current UniProt release (2026_03) has
    drifted from the AFDB v6 snapshot (obsolete accessions, changed sequences).
  - AFDB proteomes are UniProt reference-proteome canonical sets, so they are close to one protein per gene.
    In the test subset there were 2–41 duplicated gene names per proteome, mostly identical paralogs.
  - Caveat: non-human proteins longer than the AFDB length limit have no model and are therefore absent.
    They also have no pockets in the atlas, so the two datasets stay consistent.
  - *Checked here* on HELPY, ECOLI, METJA and HUMAN: 28,233 proteins, 215 stitched human proteins, **0 CRC64
    failures**, 2 min with 4 workers. A first version that missed inline (short) sequences failed 1,008
    proteins; this was fixed.
- **Guide tree.** NCBI taxonomy induced subtree built with Ancestra's own builder from a pinned monthly
  taxdump (`scripts/fetch_taxdump.sh`, `taxdmp_2026-10-01.zip`, md5 in `data/raw/ncbi_taxdump/SOURCE.tsv`).
  - The tree is multifurcating, e.g. the root has bacteria, archaea and eukaryotes as a polytomy. Ancestra
    merges multifurcations k-way.
- **Estimate for 46 proteomes / ~553k proteins.**
  - Interpolating QfO scaling (proteins^1.16) gives ≈ 10 CPU-h for `accurate` (6.0 × (553/355)^1.16 ≈ 10.0;
    16.3 × (553/816)^1.16 ≈ 10.4) and ≈ 6–7 CPU-h for `fast`.
  - Peak RAM is ≈ 12–25 GB. Our set has large plant proteomes (soybean 56k, maize 39k, rice 44k) with big
    gene families. S0 graph cost grows faster than linearly in family size, so budget 40 GB.
  - With 32 threads, wall time is ≈ 1–2 h. The `accurate` merge stage parallelises less well.
  - The run is easily feasible on this node. Disk use is a few GB of DIAMOND/MMseqs2 intermediates.
- **Full inputs built (2026-10-28):** 46 FASTAs, 552,810 proteins (one per accession), 215 stitched
  multi-fragment human proteins, **0 CRC64 failures**; 265 MB in `data/ancestra/inputs/` (git-ignored).
  1,219 (proteome, gene name) groups have >1 accession (most in ARATH 293, 9EURO1 203, SCHPO 89); left as is
  (mostly identical paralogs/name collisions), a minor violation of Ancestra's one-protein-per-gene assumption.
- **Commands** (`scripts/run_ancestra_tier1.sh` wraps the last two steps):

  ```bash
  conda activate "$PWD/conda_envs/ancestra"
  bash scripts/fetch_taxdump.sh data/raw/ncbi_taxdump
  python scripts/build_ancestra_inputs.py --out data/ancestra/inputs --workers 24 --taxdump data/raw/ncbi_taxdump
  bash scripts/run_ancestra_tier1.sh accurate 32 > logs/ancestra/run_accurate.log 2>&1
  # = OMP_NUM_THREADS=32 NUMBA_NUM_THREADS=32 ancestra run --proteomes data/ancestra/inputs/proteomes \
  #     --tree data/ancestra/inputs/guide_tree.nwk --preset accurate --threads 32 --out data/ancestra/run_accurate
  #   then scripts/verify_orthoxml.py on the output
  ```

- **Status:** the `accurate` run was launched in the background on 2026-10-28 (32 threads). Wall time,
  peak RSS and per-stage times will be in `data/ancestra/run_accurate/manifest.json` and the log; the
  estimate above is not yet confirmed.
- **Gene order (synteny).** It is obtainable but heterogeneous, and is not recommended for the first run.
  - The EBI Proteins API `/coordinates` returns the same `gnEntry` XML that `ancestra.genomes_qfo.parse_gcoord`
    parses. `scripts/probe_gene_coordinates.py` shows records for 40 of the 46 taxids
    (`results/feasibility/gene_coord_coverage.tsv`).
  - Six have none: H. pylori, H. influenzae, M. jannaschii, M. tuberculosis H37Rv, S. dysenteriae and
    F. pedrosoi. C. elegans has only 10, T. trichiura 497, Sporothrix 1,784 and T. brucei 4,174.
  - These counts cover all UniProtKB entries of the taxid, so they are an upper bound on coverage.
  - Gaps could be filled from ENA/RefSeq GFFs mapped through UniProt `.idmapping`, or for bacteria through
    ordered locus names.
  - Ancestra treats species without tables as "no synteny evidence". The authors found no measurable accuracy
    gain from gene order, so the cost/benefit favours skipping it.

---

## 6. Local install and test summary (*checked here*, 2026-10-28)

| Check | Result |
|---|---|
| `conda_envs/ancestra` binaries | diamond 2.2.8, mmseqs 18.8cc5c, famsa 2.4.1, FastTree 2.2.0, foldseek 10.941cd33 (match `environment.yml`) |
| Ancestra unit tests (`pytest -q -m "not slow"`) | 147 passed, 6 skipped (need benchmark data), 1 deselected; README says 148/5 |
| `bash example/run_example.sh 8` | OK in 809 s (under concurrent load; README says ~20 s to 2–3 min). Pair P/R/F1 0.9976/0.9122/0.9530 (`accurate`) and 0.9979/0.9148/0.9545 (`fast`), identical to the README. OrthoXML verify PASS (XSD, geneRef, TaxRange=LCA, pyham); QfO/OrthoBench checks skipped (data absent); pairs regenerated byte-identically |
| `pocketcompare --help`, `--version` | works, 1.0.0 |
| Fingerprint recompute vs atlas | PASS on units 0, 120, 161 (section 3) |
