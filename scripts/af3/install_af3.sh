#!/usr/bin/env bash
# Install AlphaFold3 (inference only) into conda_envs/af3 following the upstream
# docker/Dockerfile recipe (uv sync --frozen against the repo's uv.lock), build the
# CCD-derived chemical component data, and decompress the model weights.
# Usage: bash scripts/af3/install_af3.sh [clone|env|data|weights|all]   (default: all)
# Not installed: HMMER + genetic databases (data pipeline); see docs/AF3.md.
set -euo pipefail
WS="$(cd "$(dirname "$0")/../.." && pwd)"
AF3_URL="https://github.com/google-deepmind/alphafold3.git"
AF3_COMMIT="${AF3_COMMIT:-85c4d20505fd5cef05eac22b534d4e793971ae69}"   # tag v3.0.4
AF3_SRC="$WS/repos/alphafold3"
AF3_ENV="$WS/conda_envs/af3"
PY_VERSION="3.12"                                                     # pyproject: requires-python >=3.12
WEIGHTS_SRC="${AF3_WEIGHTS:-}"   # af3.bin.zst; required only for the weights step (see config/paths.example.env)
WEIGHTS_DIR="$WS/data/af3_models"
ME="${USER:-$(id -un)}"
# uv caches on node-local /tmp (disposable); uv-managed python lives inside the env dir so the
# venv does not depend on the container's /usr/lib python.
export UV_CACHE_DIR="${UV_CACHE_DIR:-/tmp/$ME/uv_cache}"
export UV_PYTHON_INSTALL_DIR="$WS/conda_envs/uv_python"
export UV_LINK_MODE=copy
export UV_PROJECT_ENVIRONMENT="$AF3_ENV"

clone() {
  [[ -d "$AF3_SRC/.git" ]] || git clone -q "$AF3_URL" "$AF3_SRC"
  git -C "$AF3_SRC" fetch -q --tags origin
  git -C "$AF3_SRC" checkout -q "$AF3_COMMIT"
  echo "alphafold3 @ $(git -C "$AF3_SRC" rev-parse HEAD)"
}

env() {
  uv python install --managed-python "$PY_VERSION"
  [[ -x "$AF3_ENV/bin/python" ]] || uv venv --managed-python --python "$PY_VERSION" "$AF3_ENV"
  # --frozen: exact upstream lockfile (jax[cuda12]==0.10.2 etc.); --no-editable and bytecode precompilation
  # as in the Dockerfile (without .pyc, the first python start on this FS took ~10 min)
  (cd "$AF3_SRC" && uv sync --frozen --no-editable --compile-bytecode --python "$AF3_ENV/bin/python")
}

data() {
  # Downloads the wwPDB CCD (components.cif) and writes ccd.pickle / chemical_component_sets.pickle
  # into the installed package.
  "$AF3_ENV/bin/build_data"
}

weights() {
  : "${WEIGHTS_SRC:?set AF3_WEIGHTS to the AlphaFold3 weights file af3.bin.zst (see config/paths.example.env)}"
  mkdir -p "$WEIGHTS_DIR"
  if [[ ! -s "$WEIGHTS_DIR/af3.bin" ]]; then
    zstd -d -T8 "$WEIGHTS_SRC" -o "$WEIGHTS_DIR/af3.bin.tmp" && mv "$WEIGHTS_DIR/af3.bin.tmp" "$WEIGHTS_DIR/af3.bin"
  fi
  sha256sum "$WEIGHTS_SRC" "$WEIGHTS_DIR/af3.bin"
}

check() {
  CUDA_VISIBLE_DEVICES="${GPU:-0}" "$AF3_ENV/bin/python" -c "import jax, alphafold3; print('jax', jax.__version__, jax.devices())"
}

case "${1:-all}" in
  clone) clone ;; env) env ;; data) data ;; weights) weights ;; check) check ;;
  all) clone; env; data; weights; check ;;
  *) echo "unknown step $1"; exit 1 ;;
esac
