#!/usr/bin/env bash
# Chunked, resumable Foldseek all-vs-all of the atlas DB (no TM-score columns).
# Per stream (one GPU): a prefilter loop (GPU ungappedprefilter, same flags as `foldseek search --gpu 1`)
# runs one chunk ahead of an align loop (CPU structurealign -> convertalis -> parquet), so GPU and CPU overlap.
# Each finished chunk: data/foldseek/allvsall_chunks/chunk_<s>_<c>.parquet + .done marker; finished chunks are skipped on rerun.
# Env: GPUS (default "0 1 2"), ALN_THREADS per stream (default 3; + 1 prefilter thread per stream = 12 total),
#      CHUNK (queries per chunk, default 5000), DBDIR (node-local DB copy), WORK (node-local scratch),
#      QUERY_INDEX (index file whose keys are the queries; default all of the DB; for tests).
set -uo pipefail
cd "$(dirname "$0")/../.."
PROJ=$PWD
FS=${FOLDSEEK:-$PROJ/conda_envs/ancestra/bin/foldseek}
GPUS=(${GPUS:-0 1 2})
ALN_THREADS=${ALN_THREADS:-3}
CHUNK=${CHUNK:-5000}
MAX_SEQS=${MAX_SEQS:-2000}
EVALUE=${EVALUE:-1e-3}   # PREREG FOLDSEEK_EVALUE
DBDIR=${DBDIR:-data/foldseek/db}
WORK=${WORK:-/tmp/$(id -un)_fs/run_full}
OUTD=${OUTD:-$PROJ/data/foldseek/allvsall_chunks}
LOGD=${LOGD:-$PROJ/logs/foldseek}
DB=$DBDIR/atlas; DBPAD=$DBDIR/atlas_pad
FMT=query,target,evalue,bits,prob,alnlen,qstart,qend,tstart,tend,fident
PY=$PROJ/.venv/bin/python
NS=${#GPUS[@]}
mkdir -p "$WORK" "$OUTD" "$LOGD"

# chunk lists: all DB keys, round-robin over streams, then CHUNK-sized chunks
python3 - "${QUERY_INDEX:-$DB.index}" "$WORK" "$NS" "$CHUNK" <<'EOF'
import sys, os
idx, w, ns, ch = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
keys = sorted((l.split("\t")[0] for l in open(idx)), key=int)
for s in range(ns):
    ks = keys[s::ns]
    for c in range(0, len(ks), ch):
        p = f"{w}/s{s}_c{c // ch:03d}.keys"
        if not os.path.exists(p):
            open(p, "w").write("\n".join(ks[c:c + ch]) + "\n")
print(len(keys), "queries")
EOF

prefilter_loop() {  # $1 stream
  local s=$1 gpu=${GPUS[$1]}
  for k in "$WORK"/s${s}_c*.keys; do
    local c=${k%.keys}; local tag=$(basename "$c")
    [ -f "$OUTD/chunk_$tag.done" ] && continue
    [ -f "$c.pref.done" ] && continue
    # wait until the align loop has at most one chunk queued (bounds local disk use)
    while [ "$(ls "$WORK"/s${s}_c*.pref.done 2>/dev/null | wc -l)" -ge 2 ]; do sleep 20; done
    for x in "" _ss _ca _h; do $FS createsubdb "$k" "$DB$x" "${c}_q$x" --subdb-mode 1 -v 1; done
    CUDA_VISIBLE_DEVICES=$gpu $FS ungappedprefilter "${c}_q_ss" "${DBPAD}_ss" "${c}_pref" \
      --sub-mat 'aa:3di.out,nucl:3di.out' -c 0 -e 1.79769e+308 --cov-mode 0 --comp-bias-corr 1 \
      --comp-bias-corr-scale 0.15 --min-ungapped-score 30 --max-seqs "$MAX_SEQS" --gpu 1 --threads 1 -v 2 \
      && touch "$c.pref.done"
  done
  touch "$WORK/s${s}.prefilter_finished"
}

align_loop() {  # $1 stream
  local s=$1
  for k in "$WORK"/s${s}_c*.keys; do
    local c=${k%.keys}; local tag=$(basename "$c")
    [ -f "$OUTD/chunk_$tag.done" ] && continue
    while [ ! -f "$c.pref.done" ]; do sleep 15; done
    local t0=$(date +%s)
    $FS structurealign "${c}_q" "$DBPAD" "${c}_pref" "${c}_aln" --tmscore-threshold 0 --lddt-threshold 0 \
        --sort-by-structure-bits 1 --alignment-type 2 -a -e "$EVALUE" \
        --threads "$ALN_THREADS" -v 2 \
    && $FS convertalis "${c}_q" "$DBPAD" "${c}_aln" "${c}.tsv" --format-output "$FMT" \
        --threads "$ALN_THREADS" -v 2 \
    && $PY - "${c}.tsv" "$OUTD/chunk_$tag.parquet" "$EVALUE" <<'EOF' \
    && touch "$OUTD/chunk_$tag.done" && rm -f "${c}"_q* "${c}"_pref* "${c}"_aln* "${c}.tsv"* "$c.pref.done"
import sys, duckdb
tsv, out, ev = sys.argv[1], sys.argv[2], float(sys.argv[3])
cols = "{'query':'VARCHAR','target':'VARCHAR','evalue':'DOUBLE','bits':'INTEGER','prob':'FLOAT','alnlen':'INTEGER'," \
       "'qstart':'INTEGER','qend':'INTEGER','tstart':'INTEGER','tend':'INTEGER','fident':'FLOAT'}"
con = duckdb.connect(); con.execute("SET threads=1")
con.execute(f"COPY (SELECT * FROM read_csv('{tsv}', delim='\t', header=false, columns={cols}) "
            f"WHERE query <> target AND evalue < {ev}) TO '{out}.tmp' (FORMAT parquet, COMPRESSION zstd)")
import os; os.replace(out + ".tmp", out)
EOF
    if [ -f "$OUTD/chunk_$tag.done" ]; then echo "$(date '+%F %T') stream $s $tag done in $(( $(date +%s) - t0 )) s align+convert"
    else echo "$(date '+%F %T') stream $s $tag FAILED"; fi
  done
}

for s in $(seq 0 $((NS-1))); do
  prefilter_loop "$s" > "$LOGD/prefilter_s$s.log" 2>&1 &
  align_loop "$s" > "$LOGD/align_s$s.log" 2>&1 &
done
wait
n=$(ls "$OUTD"/*.done | wc -l); t=$(ls "$WORK"/*.keys | wc -l)
echo "$(date '+%F %T') finished: $n / $t chunks done" | tee "$LOGD/finished.txt"
