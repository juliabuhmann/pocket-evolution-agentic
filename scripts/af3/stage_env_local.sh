#!/usr/bin/env bash
# Copy the AF3 venv (+ its uv-managed Python) from the Lustre workspace to a node-local disk and relink it.
# Why: on 2026-10-28 ~23:00 a run_alphafold.py start-up from conda_envs/af3 stalled >25 min in Lustre page-fault IO
# (cl_sync_io_wait, ~6 major faults/s) while sequential reads were fast, so a local copy avoids random small reads.
# Usage: scripts/af3/stage_env_local.sh <local_dir>; then AF3_ENV=<local_dir>/af3 scripts/af3/run_af3.sh ...
set -euo pipefail
WS="$(cd "$(dirname "$0")/../.." && pwd)"; L="$1"; mkdir -p "$L"
PYREL=cpython-3.12-linux-x86_64-gnu
tar -C "$WS/conda_envs" -cf - uv_python/$PYREL af3 | tar -C "$L" -xf -
ln -sfn "$L/uv_python/$PYREL/bin/python3.12" "$L/af3/bin/python"
sed -i "s#^home = .*#home = $L/uv_python/$PYREL/bin#" "$L/af3/pyvenv.cfg"
"$L/af3/bin/python" -c "import sys, alphafold3; print(sys.prefix, alphafold3.__file__)"
