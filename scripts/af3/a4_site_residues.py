#!/usr/bin/env python
"""Export BURROW site lining residues for the A4 AF3 jobs (scripts/af3/a4_jobs.tsv) from data/derived/sites.parquet.

Run in conda_envs/pocketcompare (has pyarrow); output read by scripts/af3/a4_evaluate.py (conda_envs/af3, no pandas).
Residue numbers are 1-based positions in the AFDB v6 model, which is the sequence AF3 folds (make_input.py).
"""
import json
import os

import pandas as pd

WS = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
jobs = pd.read_csv(os.path.join(WS, "scripts/af3/a4_jobs.tsv"), sep="\t")
sites = pd.read_parquet(os.path.join(WS, "data/derived/sites.parquet"), columns=["site_id", "accession", "residues"])
sites = sites[sites.site_id.isin(set(jobs.site_id))]
assert set(sites.site_id) == set(jobs.site_id), set(jobs.site_id) - set(sites.site_id)
out = {r.site_id: {"accession": r.accession, "residues": sorted(int(x) for x in r.residues)}
       for r in sites.itertuples()}
os.makedirs(os.path.join(WS, "results/a4/af3"), exist_ok=True)
with open(os.path.join(WS, "results/a4/af3/site_residues.json"), "w") as fh:
    json.dump(out, fh, indent=1)
print({k: len(v["residues"]) for k, v in out.items()})
