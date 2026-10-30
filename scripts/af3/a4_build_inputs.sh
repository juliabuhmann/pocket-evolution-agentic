#!/usr/bin/env bash
# Build the 12 A4 AF3 deep-dive input jsons from scripts/af3/a4_jobs.tsv (PREREG "AF3 success criteria").
# Status: first attempt. Ligand / decoy choices and their rationale: results/a4/af3/AF3_SUMMARY.md.
# msa_source=cache -> shared human AF3 MSA cache (sequence-checked by make_input.py);
# msa_source=colabfold -> data/af3_msas/<acc>.a3m from scripts/af3/colabfold_msa.py (fetched if missing; no templates).
# Usage: scripts/af3/a4_build_inputs.sh [seeds...]   (default seeds: 1 2)
set -euo pipefail
WS="$(cd "$(dirname "$0")/../.." && pwd)"; cd "$WS"
PY=conda_envs/af3/bin/python
SEEDS=("${@:-1 2}"); SEEDS=(${SEEDS[@]})
OUT=data/large/af3_inputs/a4; mkdir -p "$OUT"
tail -n +2 scripts/af3/a4_jobs.tsv | while IFS=$'\t' read -r case acc site role lig n msa; do
  name="a4_${case,,}_${acc,,}_${role}_${lig,,}"
  args=(--acc "$acc" --name "$name" --seeds "${SEEDS[@]}" --out "$OUT/$name.json")
  for _ in $(seq "$n"); do args+=(--ligand "$lig"); done
  if [[ "$msa" == colabfold ]]; then
    [[ -s data/af3_msas/$acc.a3m ]] || $PY scripts/af3/colabfold_msa.py --acc "$acc"
    args+=(--unpaired-msa-a3m "data/af3_msas/$acc.a3m")
  fi
  $PY scripts/af3/make_input.py "${args[@]}"
done
