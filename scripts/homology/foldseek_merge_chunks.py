#!/usr/bin/env python
"""Merge finished all-vs-all chunks (data/foldseek/allvsall_chunks/chunk_*.parquet with a .done marker)
into data/foldseek/allvsall_hits.parquet.

Columns: query,target,evalue,bits,prob,alnlen,qstart,qend,tstart,tend,fident (Foldseek entry names
AF-<acc>-F<n>-model_v6) + query_acc,target_acc. Self hits dropped, E < PREREG FOLDSEEK_EVALUE re-applied.
Refuses to run on an incomplete set unless --allow-partial (then the output lists the chunks used).
Not yet run on the full output.
"""
import argparse
import glob
import os

import duckdb

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
FOLDSEEK_EVALUE = 1e-3  # PREREG

ap = argparse.ArgumentParser()
ap.add_argument("--chunks", default=os.path.join(ROOT, "data/foldseek/allvsall_chunks"))
ap.add_argument("--keys", default=f"/tmp/{os.environ.get('USER', 'user')}_fs/run_full",
                help="dir with s*_c*.keys (to count expected chunks)")
ap.add_argument("--out", default=os.path.join(ROOT, "data/foldseek/allvsall_hits.parquet"))
ap.add_argument("--allow-partial", action="store_true")
ap.add_argument("--threads", type=int, default=8)
a = ap.parse_args()

done = sorted(glob.glob(os.path.join(a.chunks, "chunk_*.done")))
files = [d[:-5] + ".parquet" for d in done]
expected = len(glob.glob(os.path.join(a.keys, "s*_c*.keys"))) or None
print(f"chunks done {len(files)} / expected {expected}")
if expected is not None and len(files) < expected and not a.allow_partial:
    raise SystemExit("incomplete; use --allow-partial")
con = duckdb.connect()
con.execute(f"SET threads={a.threads}")
flist = "[" + ",".join(f"'{f}'" for f in files) + "]"
con.execute(f"""
COPY (
  SELECT *, split_part(query,'-',2) AS query_acc, split_part(target,'-',2) AS target_acc
  FROM read_parquet({flist})
  WHERE query <> target AND evalue < {FOLDSEEK_EVALUE}
  ORDER BY query_acc, target_acc
) TO '{a.out}' (FORMAT parquet, COMPRESSION zstd, ROW_GROUP_SIZE 1000000)
""")
with open(a.out + ".chunks.txt", "w") as fo:
    fo.write("\n".join(os.path.basename(f) for f in files) + "\n")
n, nq, npair = con.execute(
    f"SELECT count(*), count(DISTINCT query), "
    f"count(DISTINCT (least(query_acc,target_acc), greatest(query_acc,target_acc))) "
    f"FROM read_parquet('{a.out}') WHERE query_acc <> target_acc").fetchone()
print(f"cross-protein rows {n}, queries with hits {nq}, unordered accession pairs {npair}")
