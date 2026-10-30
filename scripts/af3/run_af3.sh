#!/usr/bin/env bash
# Run AlphaFold3 v3.0.4 inference only (no data pipeline) on one input json or a directory of jsons.
# Usage: scripts/af3/run_af3.sh <gpu_index> <input.json|input_dir> <output_dir> [extra run_alphafold.py flags]
# Turing (Quadro RTX 6000, CC 7.5) settings, per AF3 docs/performance.md + docs/known_issues.md:
#   --flash_attention_implementation=xla  (Triton flash attention needs CC >= 8.0)
#   XLA_FLAGS=--xla_disable_hlo_passes=custom-kernel-fusion-rewriter  (CC 7.x gives clashing garbage without it)
# Writes <output_dir>/<job>.time.log (wall time, max RSS) and <job>.gpumem.csv (nvidia-smi, 2 s interval).
# Env overrides: AF3_ENV (default conda_envs/af3; see stage_env_local.sh), XLA_PYTHON_CLIENT_PREALLOCATE (default true), XLA_CLIENT_MEM_FRACTION (0.95), JAX_COMPILATION_CACHE_DIR.
set -euo pipefail
WS="$(cd "$(dirname "$0")/../.." && pwd)"
[[ $# -ge 3 ]] || { sed -n 2,3p "$0"; exit 1; }
GPU="$1"; IN="$2"; OUT="$3"; shift 3
AF3_ENV="${AF3_ENV:-$WS/conda_envs/af3}"; AF3_SRC="$WS/repos/alphafold3"; MODEL_DIR="$WS/data/af3_models"
export XLA_FLAGS="--xla_disable_hlo_passes=custom-kernel-fusion-rewriter ${AF3_EXTRA_XLA_FLAGS:-}"
export XLA_PYTHON_CLIENT_PREALLOCATE="${XLA_PYTHON_CLIENT_PREALLOCATE:-true}"
export XLA_CLIENT_MEM_FRACTION="${XLA_CLIENT_MEM_FRACTION:-0.95}"
export JAX_COMPILATION_CACHE_DIR="${JAX_COMPILATION_CACHE_DIR:-$WS/data/af3_models/jax_cache}"
export CUDA_DEVICE_ORDER=PCI_BUS_ID   # make CUDA indices match nvidia-smi indices
export CUDA_VISIBLE_DEVICES="$GPU"
if [[ -d "$IN" ]]; then INFLAG="--input_dir=$IN"; TAG="$(basename "$IN")"; else INFLAG="--json_path=$IN"; TAG="$(basename "$IN" .json)"; fi
mkdir -p "$OUT"
nvidia-smi -i "$GPU" --query-gpu=timestamp,memory.used,utilization.gpu --format=csv,noheader -l 2 > "$OUT/$TAG.gpumem.csv" &
MON=$!; trap 'kill $MON 2>/dev/null || true' EXIT
# CUDA_VISIBLE_DEVICES restricts JAX to one device, which is then device 0 inside the process.
/usr/bin/time -v -o "$OUT/$TAG.time.log" "$AF3_ENV/bin/python" "$AF3_SRC/run_alphafold.py" \
  $INFLAG --output_dir="$OUT" --model_dir="$MODEL_DIR" \
  --norun_data_pipeline \
  --flash_attention_implementation=xla \
  --jax_compilation_cache_dir="$JAX_COMPILATION_CACHE_DIR" \
  "$@"
echo "wall: $(grep 'Elapsed' "$OUT/$TAG.time.log")"
echo "peak GPU MiB (nvidia-smi): $(awk -F', ' '{gsub(/ MiB/,"",$2); if($2+0>m)m=$2+0} END{print m}' "$OUT/$TAG.gpumem.csv")"
