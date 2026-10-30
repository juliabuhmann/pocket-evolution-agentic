#!/usr/bin/env bash
# A3 pipeline (DESIGN v2 A3; PREREG E3, A.3, A.6, A.8, A.13, A.15). Requires results/a2/tau.json and
# data/large/a2/fallback/null_seed0.npz from scripts/a2/01_null_samples.py (A2_MODE=fallback).
# GPU: A3_GPU (default 3), < 8 GB. CPU: <= 8 processes; pairwise Foldseek 12 threads.
# Usage: bash scripts/a3/run_a3.sh
set -euo pipefail
cd "$(dirname "$0")/../.."
source .venv/bin/activate
export OMP_NUM_THREADS=8 PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
mkdir -p logs/a3
python scripts/a3/tests/test_a3lib.py > logs/a3/toy_tests.log 2>&1
python scripts/a3/01_build_pairs.py > logs/a3/01_build_pairs.log 2>&1
python scripts/a3/02_foldseek_recheck.py --sens > logs/a3/02_foldseek_recheck.log 2>&1
python scripts/a3/03_e3.py > logs/a3/03_e3.log 2>&1
python scripts/a3/04_catalogue.py > logs/a3/04_catalogue.log 2>&1
python scripts/a3/05_independent_origin.py > logs/a3/05_independent_origin.log 2>&1
python scripts/a3/06_controls.py > logs/a3/06_controls.log 2>&1
python scripts/a3/07_calibration.py > logs/a3/07_calibration.log 2>&1
python scripts/a3/08_summary.py > logs/a3/08_summary.log 2>&1
