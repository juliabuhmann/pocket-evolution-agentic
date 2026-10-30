# AlphaFold3 protein + ligand co-folding: setup

Status (2026-10-28): installed, and one smoke test passed (human CDK2 P24941 + ATP + 2 MG, seeds 1 and 2).
Nothing beyond that test has been validated yet.

## Components

| item | value |
|---|---|
| AF3 code | github.com/google-deepmind/alphafold3, tag v3.0.4 = `85c4d20505fd5cef05eac22b534d4e793971ae69` → `repos/alphafold3` (gitignored) |
| env | `conda_envs/af3` (uv venv, uv-managed Python 3.12 in `conda_envs/uv_python`), `uv sync --frozen` against upstream `uv.lock` (jax[cuda12]==0.10.2) |
| CCD data | `build_data` (downloads the wwPDB CCD at install time, so the CCD version is the one current on 2026-10-28; the pickles live inside the env) |
| weights | `$AF3_WEIGHTS` (af3.bin.zst) (sha256 `74d02586…1f33ff`) → `data/af3_models/af3.bin` (sha256 `df8bbf26…e1f9b`, gitignored; AF3 weights terms: non-commercial, no redistribution) |
| cached MSAs/templates | `$AF3_MSA_CACHE_HUMAN/`, `$AF3_MSA_CACHE_YEAST/` (lab-internal caches, 2025-05 / 2025-06): `<acc_lower>_data.json.gz` = AF3 data-pipeline output (dialect alphafold3, version 2, unpairedMsa/pairedMsa/templates inline) plus `.af3io_data_index.json` (sequence → file) |

Existing installs checked: no shared AF3 code. A sibling workspace (`discoveryphase_dimer_pockets/envs/af3_venv`) has an
AF3 venv, but its only logged run failed, so this project uses its own env.

## Setup (rerunnable)

```bash
bash scripts/af3/install_af3.sh all   # clone@pin, env, build_data, weights, jax GPU check (~10 min)
```
Logs: `logs/af3/install_env.log`, `build_data.log`, `weights.log`.

## Usage

```bash
# 1. input json (checks that the cached sequence == the AFDB v6 sequence in data/ancestra/inputs/proteomes/*.fa)
conda_envs/af3/bin/python scripts/af3/make_input.py --acc P24941 --ligand ATP --ion MG --ion MG \
    --seeds 1 --out data/large/af3_inputs/p24941_atp_mg.json
# 2. inference on GPU <idx> (a file, or a directory of jsons so start-up is paid only once)
scripts/af3/run_af3.sh 0 data/large/af3_inputs/p24941_atp_mg.json data/large/af3_out/<run>
# 3. sanity check: residues within 4 Å of the ligand
conda_envs/af3/bin/python scripts/af3/ligand_contacts.py <out>/<job>/<job>_model.cif --ligand ATP
```
`make_input.py` looks up `<acc>_data.json.gz` first. If that file is missing or its sequence differs, it does an
exact-sequence lookup in `.af3io_data_index.json`. If neither matches, it exits with an error. `--allow-single-sequence`
writes empty MSAs and no templates instead (MSA-free mode, expect worse accuracy).
Inputs are about 30 MB each because MSAs are inlined. Keep them in `data/large/`, which is gitignored and
holds lab-internal data.

## Turing (Quadro RTX 6000, CC 7.5) settings (in `run_af3.sh`)

- `--flash_attention_implementation=xla`: Triton flash attention needs CC ≥ 8.0.
- `XLA_FLAGS=--xla_disable_hlo_passes=custom-kernel-fusion-rewriter`: AF3 `docs/known_issues.md` says CC 7.x GPUs
  give clashing garbage without it.
- The log contains many `tokamax ... NotImplementedError: Not supported on Quadro RTX 6000` tracebacks. They are
  harmless: tokamax logs the failed Triton GLU kernel and then falls back to the XLA implementation. The run still
  finishes.
- bf16 has no native support on Turing, and XLA handles it without error.

## Smoke test: CDK2 (P24941, 298 aa) + ATP + 2 MG, 331 tokens → bucket 512

| | run 1 (cold, prealloc off, GPU 0) | run 2 (warm caches, prealloc on, GPU 1) |
|---|---|---|
| total wall | 20 min 44 s | 8 min 16 s |
| Python/JAX start-up + param load | ~16 min | ~5.5 min |
| featurisation | 21 s | 14 s |
| inference (1 seed, 5 samples) | 225 s (includes XLA compile) | 140 s |
| peak GPU memory | 8.4 GB (true need, `XLA_PYTHON_CLIENT_PREALLOCATE=false`) | 23 GB (preallocated 95 %) |
| ranking_score (5 samples) | 0.940–0.945 | 0.943–0.946 |
| ptm / iptm, has_clash | 0.95 / 0.94, 0 | similar |

The top-ranked model in both seeds puts ATP in the canonical site. Residues within 4 Å: Gly-rich loop
I10–G16, V18, A31, K33, gatekeeper F80, hinge E81–L83, D86, K89, catalytic D127/K129, Q131, N132, L134, and DFG D145.
MG contacts N132 and D145. These are the expected CDK2 ATP-site residues; we only checked this by eye against known
kinase anatomy, with no comparison to a PDB structure. Logs: `logs/af3/test_p24941_atp_mg*.log`.
Outputs: `data/large/af3_out/test_*`.

**Runtime planning for 20–40 jobs.** Start-up time comes from reading the 6.8 GB env from the Lustre workspace FS.
It took 5–15 min per process, depending on cache state and FS load, so put each GPU's jobs in one `--input_dir` run.
Per job after start-up: ~2.5–4 min for ≤512 tokens with 1 seed. Larger buckets (768/1024/…) trigger one recompile
each and will be slower. This was not measured. Across 4 GPUs, 40 jobs of ≤512 tokens at 1 seed should take about
30–45 min. Each seed adds about one inference time.

## Data pipeline (proteins without cached MSAs)

Not available locally. No AF3 genetic databases (UniRef90, MGnify, BFD, UniProt, PDB seqres/mmCIF; ~630 GB
unpacked) were found in the shared project and lab storage areas of the cluster, and HMMER is not installed. Internet access works (via proxy), so it is possible
to build HMMER 3.4 with the seq_limit patch as in `repos/alphafold3/docker/Dockerfile` and run
`repos/alphafold3/fetch_databases.sh <db_dir>`. This was not done: ~252 GB download, 7 TB free on the FS. After that,
run `run_alphafold.py --run_data_pipeline --norun_inference --db_dir=<db_dir>` on CPU and write the results into the
workspace. Fallback for now: `make_input.py --allow-single-sequence`.

A4 deep dives (2026-10-28) instead used the public ColabFold MMseqs2 server for the two M. tuberculosis proteins:
`scripts/af3/colabfold_msa.py --acc <ACC>` writes `data/af3_msas/<ACC>.a3m` (+ `.meta.json`), and
`make_input.py --unpaired-msa-a3m` uses it as unpairedMsa (no pairedMsa, no templates). This is a different MSA
source from the cached human MSAs (UniRef30/ColabFoldDB vs AF3's own pipeline), and there are no templates.

## Caveats

- Lustre stalls: on 2026-10-28 ~23:00 a start-up from `conda_envs/af3` hung >25 min in page-fault IO. Fix:
  `scripts/af3/stage_env_local.sh <local_dir>` (copies env + Python to node-local disk, ~9 min) and then
  `AF3_ENV=<local_dir>/af3 scripts/af3/run_af3.sh ...`. After that, start-up took ~1 min.

- Cached MSAs were computed for AFDB v4 sequences (PROMPT.md). `make_input.py` refuses a mismatch, so check its
  stdout for which lookup path it used.
- `run_af3.sh` sets `CUDA_DEVICE_ORDER=PCI_BUS_ID` so that the GPU index matches `nvidia-smi`.
- For 24 GB cards, AF3 `docs/performance.md` suggests unified memory / smaller shard specs above ~1,500 tokens.
  This was not tested here.
