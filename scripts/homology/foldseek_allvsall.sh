#!/usr/bin/env bash
# Foldseek all-vs-all of the atlas DB (GPU ungapped prefilter + CPU structural alignment).
# Usage: foldseek_allvsall.sh bench [N_QUERIES]   # random subset of queries vs full DB, for runtime extrapolation
#        foldseek_allvsall.sh full                # all queries, split across GPUS
# Env: GPUS (default "0 1 2"; GPUS=cpu -> one CPU job with k-mer prefilter at sensitivity SENS, default 7.5), THREADS total CPU threads (default 24), MAX_SEQS (default 2000), EVALUE (PREREG 1e-3)
set -euo pipefail
cd "$(dirname "$0")/../.."
FS=${FOLDSEEK:-$PWD/conda_envs/ancestra/bin/foldseek}
MODE=${1:-bench}
NQ=${2:-5000}
GPUS=(${GPUS:-0 1 2})
THREADS=${THREADS:-24}
MAX_SEQS=${MAX_SEQS:-2000}
EVALUE=${EVALUE:-1e-3}   # PREREG FOLDSEEK_EVALUE
SEED=${SEED:-0}          # PREREG SEEDS[0]
DBDIR=${DBDIR:-data/foldseek/db}   # set to a node-local copy for speed (Lustre I/O was the bottleneck)
DB=$DBDIR/atlas
DBPAD=$DBDIR/atlas_pad
W=${WROOT:-data/foldseek}/run_${MODE}${RUN_TAG:-}
FMT=query,target,evalue,bits,alntmscore,qtmscore,ttmscore,prob
mkdir -p "$W" logs/homology
SENS=${SENS:-7.5}
if [ "${GPUS[0]}" = cpu ]; then TDB=$DB; SEARCH_OPTS=(-s "$SENS"); else TDB=$DBPAD; SEARCH_OPTS=(--gpu 1); fi
NG=${#GPUS[@]}
TPG=$(( THREADS / NG ))

# query split: bench = random NQ entries (seed SEED) split over GPUs; full = all entries split over GPUs
python3 - "$DB.index" "$W" "$MODE" "$NQ" "$SEED" "$NG" <<'EOF'
import sys, random
idx, w, mode, nq, seed, ng = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
keys = [l.split("\t")[0] for l in open(idx)]
if mode == "bench":
    random.Random(seed).shuffle(keys)
    keys = keys[:nq]
keys = sorted(keys, key=int)
for g in range(ng):
    with open(f"{w}/q{g}.keys", "w") as fo:
        fo.write("\n".join(keys[g::ng]) + "\n")
print(f"{len(keys)} queries in {ng} splits")
EOF

start=$(date +%s)
for g in $(seq 0 $((NG-1))); do
  (
    $FS createsubdb "$W/q$g.keys" "$DB" "$W/q$g" --subdb-mode 1 > "$W/q$g.createsubdb.log" 2>&1
    $FS createsubdb "$W/q$g.keys" "${DB}_ss" "$W/q${g}_ss" --subdb-mode 1 >> "$W/q$g.createsubdb.log" 2>&1
    $FS createsubdb "$W/q$g.keys" "${DB}_ca" "$W/q${g}_ca" --subdb-mode 1 >> "$W/q$g.createsubdb.log" 2>&1
    $FS createsubdb "$W/q$g.keys" "${DB}_h" "$W/q${g}_h" --subdb-mode 1 >> "$W/q$g.createsubdb.log" 2>&1
    CUDA_VISIBLE_DEVICES=${GPUS[$g]} /usr/bin/time -v $FS search "$W/q$g" "$TDB" "$W/aln$g" "$W/tmp$g" \
      "${SEARCH_OPTS[@]}" -a -e "$EVALUE" --max-seqs "$MAX_SEQS" --threads "$TPG" > "$W/search$g.log" 2>&1
    $FS convertalis "$W/q$g" "$TDB" "$W/aln$g" "$W/hits$g.tsv" --format-output "$FMT" --threads "$TPG" \
      > "$W/convert$g.log" 2>&1
    rm -rf "$W/tmp$g"
  ) &
done
wait
end=$(date +%s)
echo "mode=$MODE wall_s=$((end-start)) queries=$(cat $W/q*.keys | wc -l) gpus=${GPUS[*]} threads=$THREADS max_seqs=$MAX_SEQS" | tee "$W/timing.txt"
