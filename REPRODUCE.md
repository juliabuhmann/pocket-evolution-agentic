# Reproducing the analysis

**Status: the pipeline has NOT been re-run end-to-end in this clean repository.** The order below is taken
from docs/REPORT.md §5 ("Rerun order"), process/RESEARCH_TREE.md and the scripts' own docstrings. Steps
marked *(order inferred, not re-run)* are placed where their inputs are produced, but that placement was not
confirmed by a run. An earlier agent-run partial rerun in the original working copy (A2, A3 and figures; see
process/reviews/REPRO_CHECK.txt) is the only reproduction evidence. In this repository only the toy tests
listed at the end were run.

All commands run from the project root. Unless noted, Python steps use the project venv `.venv/bin/python`.
Hardware used originally: one node with 64 CPU cores, ~500 GB RAM and 4 NVIDIA Quadro RTX 6000 GPUs (24 GB).
GPU steps are marked **[GPU]**. Everything else runs on CPU.

## 0. Setup

| Step | Script(s) | Inputs → outputs | Hardware |
|---|---|---|---|
| External paths | copy `config/paths.example.env` → `config/paths.env`, fill in | local copies of the atlas, AFDB v6 tars, PDB mirror, AF3 weights/MSA caches → read by `scripts/project_paths.py` | – |
| Tool repos | `scripts/setup_repos.sh` | GitHub (burrow, pocketcompare, pocketcompare-agents, ancestra-mvp-ai at pinned commits) → `repos/` | CPU |
| Tool envs | `scripts/install_envs.sh` | `repos/` → `conda_envs/ancestra`, `conda_envs/pocketcompare` | CPU |
| Project venv | `uv venv -p 3.11 .venv && uv pip install -p .venv -r requirements.lock.txt` (the lock pins torch 2.15.0; pick the CUDA wheel index for your GPU). No script creates `.venv`; this command is a suggestion. | → `.venv/` | CPU |
| AF3 (only for step 9) | `scripts/af3/install_af3.sh [clone\|env\|data\|weights]` | upstream alphafold3 v3.0.4, `$AF3_WEIGHTS` → `repos/alphafold3`, `conda_envs/af3`, `data/af3_models/` | CPU |

## 1. Fetch data

| Step | Script(s) | Inputs → outputs | Hardware |
|---|---|---|---|
| Atlas accessions, proteome list | `scripts/00_atlas_accessions.py` | `$ATLAS_DIR`, `$AFDB_V6_DIR` → `data/derived/atlas_accessions.tsv`, `data/derived/proteomes.tsv` | CPU |
| UniProt | `scripts/01_fetch_uniprot.py` | rest.uniprot.org → `data/raw/uniprot/` | CPU, network |
| Static annotations | `scripts/02_fetch_static.sh`, `scripts/02b_fetch_mcsa.py` | SIFTS, Pfam, OMA, BioLiP, AFDB clusters, M-CSA … → `data/raw/` | CPU, network |
| Coverage table | `scripts/03_coverage.py` | `data/raw/` → `data/derived/coverage.tsv` | CPU |
| TED domains | `scripts/04_fetch_ted.sh` | Zenodo 13908086, `data/derived/atlas_accessions.tsv` → `data/derived/atlas_acc.list`, `data/raw/ted/` | CPU, network |
| AFDB cluster subset | `scripts/05_subset_clusters.sh` | `data/raw/afdb_clusters_v6` → subset | CPU |
| Taxonomy | `scripts/fetch_taxdump.sh` | NCBI taxdump archive → `data/raw/ncbi_taxdump/` | CPU, network |
| Ligand references | `scripts/sites/00_fetch_ligand_refs.sh` | ChEBI, BioLiP ligand list → `data/raw/` | CPU, network |
| Homology references | `scripts/homology/fetch_ecod_pfam.sh` | ECOD, Pfam clans → `data/raw/` | CPU, network |
| Checksums | `scripts/checksum_manifest.sh <path> <name>` | → `data/checksums/*.sha256` (compare with the committed manifests) | CPU |
| Fingerprint spot check (optional) | `scripts/check_atlas_fingerprint.py` (pocketcompare env) | `$ATLAS_DIR` → stdout | CPU |

## 2. kNN graph

| Step | Script(s) | Inputs → outputs | Hardware |
|---|---|---|---|
| Exact top-200 cosine kNN | `scripts/build_knn.py --extract`, then `scripts/build_knn.py` | `$ATLAS_DIR/pockets/tier1` → `data/large/pocket_meta.parquet`, `fp16.npy`, `knn_idx.npy`, `knn_sim.npy` | **[GPU]** 4 GPUs, ~5 min |
| kNN check | `scripts/verify_knn.py` | `data/large/` → `results/checks/verify_knn.log` (log not committed) | CPU |
| Exploratory neighbour mix | `analysis/explore_knn.py` | `data/large/`, annotations → `results/explore/knn_relationship_mix.txt` *(order inferred, not re-run)* | CPU |

## 3. Sites and ligand labels

| Step | Script(s) | Inputs → outputs | Hardware |
|---|---|---|---|
| Sites, domains, ligand classes, labels | `scripts/sites/01_fragment_offsets.py` … `06_summary.py` (in numeric order) | atlas, AFDB tars, TED, ChEBI, BioLiP, SIFTS, `data/ligand_class_rules.tsv`, `data/ligand_class_ccd_overrides.tsv` → `data/derived/sites.parquet`, `site_domains.parquet`, `data/ligand_classes.tsv`, `results/sites/summary.md` | CPU (≤ 24 workers) |
| Audits | `scripts/sites/tests/audit_joins.py`, `audit_residue_letters.py` | → `results/sites/audit_*.tsv` | CPU |

## 4. Orthology and homology

| Step | Script(s) | Inputs → outputs | Hardware |
|---|---|---|---|
| Ancestra inputs | `scripts/build_ancestra_inputs.py` | `$ATLAS_DIR`, AFDB v6 sequences, taxdump → `data/ancestra/inputs/` | CPU |
| Ancestra run | `scripts/run_ancestra_tier1.sh accurate 32` (ancestra env) | → `data/ancestra/run_accurate/` (~40 min) | CPU |
| Orthology tables, OMA gate, trap QC | `scripts/orthology/run_all.sh` | Ancestra run, OMA → `data/derived/ortholog_pairs.parquet`, `hog_table.parquet`, `results/orthology/` | CPU |
| Homology labels | `scripts/homology/build_homology_labels.py` | Pfam, ECOD, PANTHER, AFDB clusters … → `data/derived/homology_labels.parquet` | CPU |
| Foldseek DB | `scripts/homology/foldseek_build_db.sh` (alt. `foldseek_extract_atlas.py`) | `$AFDB_V6_DIR` → `data/foldseek/db/` | CPU |
| Foldseek all-vs-all | `scripts/homology/foldseek_allvsall*.sh`, `foldseek_merge_chunks.py` | abandoned in the project (decision D6); only the robustness variant `A2_MODE=allvsall` uses it | **[GPU]** prefilter + CPU |

## 5. Relationship classification

`scripts/orthology/classify.py` (with `orthology.py`, `scripts/homology/pairs.py`) is a library used by A1–A3,
not a separate step; its trap QC runs inside `run_all.sh`.

## 6. A1 – descent by orthology (pre-registered)

`scripts/a1/build_pairs.py` → `run_a1.py` → `fragment_ceiling.py` → `analyze_a1.py`.
Inputs: sites, ortholog tables, AFDB sequences. Outputs: `results/a1/` (A1_summary.md, tables, figures). CPU.

## 7. A2 – how common (pre-registered)

`bash scripts/a2/run_a2.sh` (runs the toy tests, then `01_null_samples.py` … `06_summary.py`; `A2_GPU`
selects the GPU). Inputs: kNN arrays, sites, classifier. Outputs: `results/a2/`. **[GPU]** 1 GPU, ~15 min.
Then: `scripts/homology/nn_foldseek_check.py` → `results/a2/nn_foldseek_check/` (CPU, Foldseek),
`scripts/homology/remote_detection_diagnosis.py` *(order inferred, not re-run)*.
Exploratory follow-ups: `scripts/a2x/a2x_nn_strata.py` → `a2x_figs_summary.py` (`results/a2x/`);
`scripts/a2y/01–03` (`results/a2y/`; 02 uses Foldseek); `scripts/a2z/01_undetermined_nn.py` (`results/a2z/`)
*(a2z order inferred, not re-run)*.

## 8. A3 – analogy among unrelated pockets (pre-registered)

`bash scripts/a3/run_a3.sh` (toy tests, then `01_build_pairs.py` … `08_summary.py`). Outputs: `results/a3/`.
**[GPU]** 1 GPU, ~30 min. Controls: `scripts/controls/check_panel.py`, `scripts/controls/triad_control.py`
→ `results/controls/`. Exploratory: `scripts/a3x/01–03` (BioLiP + `$PDB_MIRROR` via scripts/a4/common_a4.py)
→ `results/a3x/`; `scripts/a3y/a3y_nn_ligand_split.py` **[GPU]** → `results/a3y/`.

## 9. A4 deep dives and AF3 co-folding

| Step | Script(s) | Inputs → outputs | Hardware |
|---|---|---|---|
| Deep dives | `scripts/a4/01_unrelatedness.py` … `05_compile.py`, `06_aars_failure.py`, `07_review_checks.py <project root>` | `results/a3/deep_dive_shortlist.tsv`, AFDB tars, `$PDB_MIRROR`, BioLiP, SIFTS → `results/a4/` | CPU |
| AF3 inputs | `scripts/af3/a4_site_residues.py`, `a4_build_inputs.sh` (uses `make_input.py`; `colabfold_msa.py` for proteins without cached MSAs) | `scripts/af3/a4_jobs.tsv`, `$AF3_MSA_CACHE_HUMAN`, `$AF3_MSA_CACHE_YEAST` → `data/large/` | CPU, network |
| AF3 inference | `scripts/af3/run_af3.sh <gpu> <in> <out>` (optionally `stage_env_local.sh` first) | → AF3 models (never committed) | **[GPU]** ~8 min/job, 12 jobs |
| AF3 evaluation | `scripts/af3/a4_evaluate.py`, `a4_pdb_compare.py`, `ligand_contacts.py`, `timing_summary.py` | AF3 outputs, PDBe → `results/a4/af3/` | CPU, network |

## 10. Stress test of the crowding result (V1–V3b; PREREG Addenda B–D)

| Step | Script(s) | Outputs | Hardware |
|---|---|---|---|
| V1 orthogonal similarity | `scripts/v1_orthogonal/test_pocketsim.py`, `run_v1.py`, `sensitivity_v1.py`, `summarize_v1.py` | `results/v1_orthogonal/` | CPU |
| V2 rarefaction | `scripts/v2_rarefaction/01_rarefaction.py`, `02_summarize.py` | `results/v2_rarefaction/` | CPU |
| V3 re-rank | `scripts/v3_rerank/test_rerank.py`, `run_v3.py` | `results/v3_rerank/` | CPU |
| V3b geometry re-rank | `scripts/v3b_geometry_rerank/run_v3b.py` | `results/v3b_geometry_rerank/` | CPU |

## 11. Independent verification

Verifier code written by separate agents without reading the producer code:
`results/a1/verification/`, `results/a2/verification/` (`verify_a2.py` **[GPU]**), `results/a3/verification/`,
`scripts/verification_independent/` (`verify_a/b/c.py`, `lineage*.py`, `v1_check.py` … `v3b_check.py`;
`v2_check.py` uses torch). Reports: `results/*/VERIFICATION*`, `results/a4/REVIEW.md`.
Run after the step each one checks *(order inferred, not re-run)*. Some verifier code was not committed in the
original project (docs/REPORT.md §5).

## 12. Figures

`scripts/report/make_figures.py` (figures 1–5) and `scripts/report/make_fig6_validation.py` (figure 6), from
`results/` tables → `figures/*.png` (150 dpi). CPU.

## 13. Briefing

`scripts/briefing/build.py` compiles `docs/briefing/briefing.typ` (+ `validation.typ`) with Typst into
`docs/briefing/briefing.pdf`. Numbers in the .typ source are transcribed by hand from docs/REPORT.md and
process/CLAIMS.md. Reference checking for process/LITERATURE.md: `scripts/literature/verify_refs.py`.

## Toy tests run in this repository

Run once while preparing this repository, with the original project venv (Python 3.11.16, packages as in
requirements.lock.txt), as `python <file>` from the root, with no data present (no `data/raw/`, `repos/`):

- exit 0: `scripts/sites/tests/test_sites.py`, `scripts/a1/tests/test_a1_core.py`, `scripts/a2/tests/test_a2lib.py`,
  `scripts/a3/tests/test_a3lib.py`, `scripts/v2_rarefaction/tests/test_v2lib.py`, `scripts/v3_rerank/test_rerank.py`,
  `scripts/homology/tests_pairs.py`.
- fail for missing inputs: `scripts/sites/tests/test_ligands.py` (needs `data/raw/chebi/`),
  `scripts/orthology/tests/test_classify.py` (needs `data/raw/pfam/`), `scripts/orthology/tests/test_tables.py`
  (needs the Ancestra example output in `repos/ancestra-mvp-ai/`).
- `scripts/v1_orthogonal/test_pocketsim.py` exits 1 on one check ("random median < 0.5" for the S_pm score). The
  same failure is recorded in the original run (`results/v1_orthogonal/toy_tests.txt`), so it is not caused by
  the move to this repository.

## Data licences

The code in this repository is MIT-licensed (LICENSE). Third-party data (AlphaFold DB, the pocket atlas, PDB,
UniProt, BioLiP, ChEBI, OMA, TED, ECOD, Pfam, NCBI taxonomy, AF3 weights, cached MSAs) keep their own licences
and terms; see docs/DATA.md. Restricted data (AF3 weights, BioLiP, lab-internal MSA caches) are not included and
must not be redistributed.

### Research briefing (docs/paper/)
`uv run --no-project --with typst==0.15.0 python scripts/briefing/build_paper.py` compiles
`docs/paper/pocket_evolution_briefing.typ` into `docs/paper/pocket_evolution_briefing.pdf`. The figures it uses come from
`figures/` and `results/a4/pocket_chemistry.png`. Its numbers were transcribed from docs/REPORT.md, process/CLAIMS.md
and the results files (claim IDs in brackets); the build only typesets them.
