#!/usr/bin/env bash
# Run Ancestra (frozen freeze-v1) on the 46 tier-1 pocket-atlas proteomes. Inputs from
# scripts/build_ancestra_inputs.py. No gene-order input (see docs/TOOLS.md section 5).
#   bash scripts/run_ancestra_tier1.sh [PRESET=accurate] [THREADS=32]
# Output: data/ancestra/run_<preset>/ (git-ignored); log: logs/ancestra/run_<preset>.log
set -euo pipefail
cd "$(dirname "$0")/.."
PRESET="${1:-accurate}"; THREADS="${2:-32}"
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$PWD/conda_envs/ancestra"
export OMP_NUM_THREADS="$THREADS" NUMBA_NUM_THREADS="$THREADS"
IN=data/ancestra/inputs; OUT=data/ancestra/run_$PRESET
mkdir -p logs/ancestra
/usr/bin/time -v ancestra run --proteomes $IN/proteomes --tree $IN/guide_tree.nwk \
    --preset "$PRESET" --threads "$THREADS" --out "$OUT"
python repos/ancestra-mvp-ai/scripts/verify_orthoxml.py "$OUT" --json "$OUT/verify.json"
