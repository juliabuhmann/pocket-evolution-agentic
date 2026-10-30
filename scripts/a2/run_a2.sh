#!/usr/bin/env bash
# A2 pipeline (DESIGN v2 A2). Mode via env A2_MODE (scripts/a2/common_a2.py):
#   fallback (default) PREREG A.6 fallback classification, primary results -> results/a2/
#   allvsall           robustness check with data/foldseek/allvsall_hits.parquet -> results/a2/allvsall_check/
# GPU: A2_GPU (default 3). CPU threads for Foldseek: A2_THREADS (default 12).
# Usage: bash scripts/a2/run_a2.sh [--skip-foldseek]
set -euo pipefail
cd "$(dirname "$0")/../.."
source .venv/bin/activate
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
mkdir -p logs/a2
python scripts/a2/tests/test_a2lib.py > logs/a2/toy_tests.log 2>&1
python scripts/a2/01_null_samples.py > logs/a2/01_null_samples.log 2>&1
python scripts/a2/02_stratified.py > logs/a2/02_stratified.log 2>&1
python scripts/a2/03_e1_e2.py > logs/a2/03_e1_e2.log 2>&1
python scripts/a2/04_nn_view.py > logs/a2/04_nn_view.log 2>&1
if [[ "${1:-}" != "--skip-foldseek" ]]; then
  python scripts/a2/05_hidden_homology.py > logs/a2/05_hidden_homology.log 2>&1
fi
python scripts/a2/06_summary.py > logs/a2/06_summary.log 2>&1
