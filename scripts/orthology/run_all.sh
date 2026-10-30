#!/usr/bin/env bash
# Orthology layer on the real Ancestra `accurate` run (order matters). Run from the project root with .venv.
# Status: first attempt; each step prints its own consistency checks.
set -euo pipefail
PY=.venv/bin/python
D=scripts/orthology
$PY $D/build_orthology_tables.py --run data/ancestra/run_accurate --out data/derived 2>&1 | tee logs/orthology_tables.log
$PY $D/oma_gate.py 2>&1 | tee logs/orthology_oma_gate.log
if [ -f data/derived/homology_labels.parquet ]; then
  $PY $D/classify.py --trap-qc 2>&1 | tee logs/orthology_trap_qc.log
fi
