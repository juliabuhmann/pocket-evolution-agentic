#!/usr/bin/env python
"""Fetch an unpaired MSA (A3M) for one UniProt accession from the public ColabFold MMseqs2 server.

Status: first attempt (A4 AF3 deep dives); not validated against a local AF3 data pipeline.

Used for proteins without a cached AF3 data-pipeline entry (docs/AF3.md: no local genetic DBs). Only public
UniProt sequences are sent. The query sequence is read from the AFDB v6-derived proteome FASTAs (same source as
make_input.py), so the MSA query equals the sequence that AF3 folds.

Server API (ColabFold `run_mmseqs2`, mode "env" = UniRef30 + ColabFoldDB env):
  POST {HOST}/ticket/msa (q=>101\\nSEQ, mode=env) -> {id,status}; poll GET {HOST}/ticket/{id};
  GET {HOST}/result/download/{id} -> tar.gz with uniref.a3m and bfd.mgnify30.metaeuk30.smag30.a3m.
Output: data/af3_msas/<acc>.a3m = query first, then the hits of both files (duplicate query rows dropped,
NUL separators removed), plus <acc>.a3m.meta.json (host, mode, ticket, n_seqs, date).

  python scripts/af3/colabfold_msa.py --acc P9WP53
"""
import argparse
import datetime
import io
import json
import os
import sys
import tarfile
import time
import urllib.parse
import urllib.request

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from make_input import DEFAULT_FASTA_GLOB, read_fasta_seq  # noqa: E402

WS = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
HOST = "https://api.colabfold.com"
MODE = "env"
A3M_FILES = ["uniref.a3m", "bfd.mgnify30.metaeuk30.smag30.a3m"]
POLL_S = 10
USER_AGENT = "discoveryphase_universesimilarity/af3-a4 (academic, colabfold_msa.py)"


def http(url, data=None):
    req = urllib.request.Request(url, data=data, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=120) as r:
        return r.read()


def parse_a3m(text):
    recs, h, s = [], None, []
    for line in text.replace("\x00", "").splitlines():
        if line.startswith(">"):
            if h is not None:
                recs.append((h, "".join(s)))
            h, s = line[1:].strip(), []
        elif line.strip():
            s.append(line.strip())
    if h is not None:
        recs.append((h, "".join(s)))
    return recs


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--acc", required=True)
    ap.add_argument("--outdir", default=os.path.join(WS, "data/af3_msas"))
    ap.add_argument("--fasta-glob", default=DEFAULT_FASTA_GLOB)
    a = ap.parse_args()
    seq, fasta = read_fasta_seq(a.acc, a.fasta_glob)
    if seq is None:
        sys.exit(f"ERROR: {a.acc} not in {a.fasta_glob}")
    body = urllib.parse.urlencode({"q": f">101\n{seq}\n", "mode": MODE}).encode()
    out = json.loads(http(f"{HOST}/ticket/msa", body))
    while out.get("status") in ("UNKNOWN", "RUNNING", "PENDING", "RATELIMIT"):
        time.sleep(POLL_S)
        out = json.loads(http(f"{HOST}/ticket/{out['id']}")) if "id" in out else json.loads(
            http(f"{HOST}/ticket/msa", body))
    if out.get("status") != "COMPLETE":
        sys.exit(f"ERROR: ColabFold server status {out}")
    tar = tarfile.open(fileobj=io.BytesIO(http(f"{HOST}/result/download/{out['id']}")), mode="r:gz")
    rows, seen = [(a.acc, seq)], {seq}
    counts = {}
    for name in A3M_FILES:
        recs = parse_a3m(tar.extractfile(name).read().decode())
        if not recs or recs[0][1] != seq:
            sys.exit(f"ERROR: first record of {name} is not the query sequence")
        n = 0
        for h, s in recs[1:]:
            if s not in seen:
                seen.add(s)
                rows.append((h, s))
                n += 1
        counts[name] = n
    os.makedirs(a.outdir, exist_ok=True)
    path = os.path.join(a.outdir, f"{a.acc}.a3m")
    with open(path, "w") as fh:
        fh.write("".join(f">{h}\n{s}\n" for h, s in rows))
    meta = {"acc": a.acc, "query_len": len(seq), "query_fasta": os.path.relpath(fasta, WS), "host": HOST,
            "mode": MODE, "ticket": out["id"], "n_hits_per_file": counts, "n_seqs_total": len(rows),
            "date_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")}
    with open(path + ".meta.json", "w") as fh:
        json.dump(meta, fh, indent=1)
    print(json.dumps(meta))


if __name__ == "__main__":
    main()
