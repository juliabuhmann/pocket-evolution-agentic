"""Summarise AF3 run time per A4 co-folding job from the run logs (first pass, not independently checked).

Inputs (written by scripts/af3/run_af3.sh):
  logs/af3/a4_run_gpu*.log                       glog lines "Processing <job>, random_seed=1", "Got bucket size B for input
                                                 with N tokens", and (when present) "Running model inference with seed s
                                                 took X seconds"
  data/large/af3_out/a4/<job>/<job>_model.cif   mtime = end of the job (written after the last seed)
  data/large/af3_out/a4/*.time.log              /usr/bin/time -v of each process (start-up included)
Job wall time = model.cif mtime - timestamp of the job's first "Processing" line (excludes process start-up and weight
loading, which happen once per process). The 13th, killed duplicate job has no model.cif written by it and is skipped
(its directory already holds the output of the completed run, which is earlier than the kill).
Output: results/a4/af3/af3_timing.tsv and a printed summary.
"""
import datetime as dt, glob, os, re
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
LOGS = sorted(glob.glob(os.path.join(ROOT, "logs", "af3", "a4_run_gpu*.log")))
OUT_DIR = os.path.join(ROOT, "data", "large", "af3_out", "a4")
OUT = os.path.join(ROOT, "results", "a4", "af3", "af3_timing.tsv")
YEAR = 2026  # glog timestamps carry no year; the runs are dated 2026-10-28/29 in AF3_SUMMARY.md

RE_PROC = re.compile(r"^I(\d{4}) (\d\d:\d\d:\d\d\.\d+) .*Processing (\S+), random_seed=1")
RE_BUCKET = re.compile(r"Got bucket size (\d+) for input with (\d+) tokens")
RE_INF = re.compile(r"Running model inference with seed (\d+) took ([\d.]+) seconds")
RE_DONE = re.compile(r"Fold job (\S+) done")

rows = []
for log in LOGS:
    gpu = re.search(r"gpu(\d+)", log).group(1)
    cur, pending, by_job = None, [], {}
    for line in open(log, errors="replace"):
        m = RE_PROC.search(line)
        if m:
            md, t = m.group(1), m.group(2)
            start = dt.datetime.strptime(f"{YEAR}{md} {t}", "%Y%m%d %H:%M:%S.%f")
            cur = {"job": m.group(3), "gpu": gpu, "start": start, "inference_s": []}
            rows.append(cur)
            continue
        # stdout ("took", "Fold job done") is block-buffered and interleaves late with the glog stderr lines, so
        # inference times are attached to the job named by the next "Fold job <job> done" line, not to `cur`
        if m := RE_INF.search(line):
            pending.append(float(m.group(2)))
        elif m := RE_DONE.search(line):
            by_job[m.group(1)] = pending; pending = []
        elif cur is not None and (m := RE_BUCKET.search(line)) and "bucket" not in cur:
            cur["bucket"], cur["tokens"] = int(m.group(1)), int(m.group(2))
    for r in rows:
        if r["gpu"] == gpu and r["job"] in by_job:
            r["inference_s"] = by_job[r["job"]]

recs = []
for r in rows:
    cif = os.path.join(OUT_DIR, r["job"], f"{r['job']}_model.cif")
    if not os.path.exists(cif):
        continue
    end = dt.datetime.fromtimestamp(os.path.getmtime(cif))
    wall = (end - r["start"]).total_seconds()
    if wall <= 0:  # output predates this start: the killed duplicate run
        continue
    inf = r["inference_s"]
    recs.append({"job": r["job"], "gpu": r["gpu"], "tokens": r.get("tokens"), "bucket": r.get("bucket"),
                 "n_seeds_timed": len(inf), "inference_s_seed1": inf[0] if inf else None,
                 "inference_s_seed2": inf[1] if len(inf) > 1 else None, "job_wall_s": round(wall, 1)})
df = pd.DataFrame(recs).sort_values(["gpu", "job"])
df.to_csv(OUT, sep="\t", index=False)

proc = []
for f in sorted(glob.glob(os.path.join(OUT_DIR, "*.time.log"))):
    txt = open(f).read()
    m = re.search(r"Elapsed \(wall clock\) time .*: (\S+)", txt)
    if m:
        parts = [float(x) for x in m.group(1).split(":")]
        sec = sum(p * 60 ** i for i, p in enumerate(reversed(parts)))
        proc.append((os.path.basename(f), sec))

print(df.to_string(index=False))
print("\njobs:", len(df), "| median job wall (s) by bucket:", df.groupby("bucket").job_wall_s.median().to_dict())
inf = pd.concat([df.inference_s_seed1, df.inference_s_seed2]).dropna()
print("per-seed inference (5 samples), s: n=%d median %.1f range %.1f-%.1f" % (len(inf), inf.median(), inf.min(), inf.max()))
print("process wall (start-up included):", proc)
print("first-to-last job span (s):", (max(r["start"] for r in rows) - min(r["start"] for r in rows)).total_seconds())
