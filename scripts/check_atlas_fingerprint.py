#!/usr/bin/env python
"""Recompute pocketcompare fingerprints for AFDB models and compare them with the atlas rows.

Status: a consistency check, not a validation of the method. For each selected structure it
  1. reads the model file's byte range from the AFDB v6 tar (via the atlas tar_index),
  2. runs `pocketcompare describe <model> --af-mode` (the settings recorded in the atlas schema metadata),
  3. joins on pocket_id and reports max |delta| between the recomputed float32 vector and the stored float16 copy.

Run inside the pocketcompare env:
  conda_envs/pocketcompare/bin/python scripts/check_atlas_fingerprint.py --unit 0 --n 2 --workdir /tmp/fpcheck
"""
import argparse
import json
import os
import subprocess
import sys

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # scripts/
from project_paths import env_path  # noqa: E402  (external data locations; see config/paths.example.env)
ATLAS = env_path("ATLAS_DIR")
# POCKETOME.md section 3 states "max error 6e-5 vs float32" for the float16 copy. The exact bound is
# float16 round-to-nearest: |delta| <= half the float16 spacing (= 2^-14 ~ 6.1e-5 for 0.125 <= |x| < 0.25).
# Observed (2026-10-28): ~0.3% of elements differ by exactly one float16 step, always where the recomputed
# float32 value sits within ~2% of a rounding midpoint, i.e. sub-1e-7 float32 differences between our CPU
# recompute and the atlas run (backend "fast", cuda:0). We therefore test element-wise against one float16
# step (spacing) at the stored value and report the fraction of bit-identical float16 elements.
# Atlas keep-filters (schema metadata "pocketcompare_afdb".filters); `describe` itself does not apply them.
MIN_SCORE, MIN_PLDDT = 0.03, 70.0


def ulp16(x):
    x16 = np.abs(x).astype(np.float16)
    return np.spacing(x16).astype(np.float32) * (1 + 1e-3)


def fp_matrix(col):
    return np.asarray(col.combine_chunks().flatten()).reshape(-1, 384).astype(np.float32)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--unit", type=int, default=0, help="tier-1 work unit to sample from")
    ap.add_argument("--n", type=int, default=2, help="number of structures (first N with kept pockets)")
    ap.add_argument("--accession", default=None, help="check this accession instead (must be in --unit)")
    ap.add_argument("--workdir", default="/tmp/fpcheck")
    a = ap.parse_args()
    os.makedirs(a.workdir, exist_ok=True)

    wl = pd.read_parquet(f"{ATLAS}/worklist.parquet")
    unit = wl[(wl.tier == 1) & (wl.unit_id == a.unit)].iloc[0]
    tar = unit["source"]
    pfile = f"{ATLAS}/pockets/tier1/{a.unit:06d}.parquet"
    pt = pq.read_table(pfile)
    meta = json.loads(pt.schema.metadata[b"pocketcompare"])
    print("atlas method record:", {k: meta.get(k) for k in ("method", "config_sha256", "af_mode", "unit", "min_points")})
    df = pt.drop(["fingerprint"]).to_pandas()
    fps = fp_matrix(pt["fingerprint"])
    accs = [a.accession] if a.accession else list(dict.fromkeys(df.accession))[: a.n]

    idx = pd.read_parquet(f"{ATLAS}/tar_index/{os.path.basename(tar)}.parquet").set_index("name")
    filt = json.loads(pt.schema.metadata[b"pocketcompare_afdb"])["filters"]
    assert (filt["min_score"], filt["min_plddt"]) == (MIN_SCORE, MIN_PLDDT), filt
    worst, all_ok = 0.0, True
    for acc in accs:
        sub = df[df.accession == acc]
        stem = sub.pocket_id.iloc[0].split(":")[0]
        name = f"{stem}.cif.gz"
        off, size = int(idx.loc[name, "offset_data"]), int(idx.loc[name, "size"])
        model = os.path.join(a.workdir, name)
        with open(tar, "rb") as fh:
            fh.seek(off)
            data = fh.read(size)
        with open(model, "wb") as out:
            out.write(data)
        outp = os.path.join(a.workdir, f"{stem}.parquet")
        subprocess.run(["pocketcompare", "describe", model, "--af-mode", "-o", outp], check=True,
                       stdout=subprocess.DEVNULL)
        rt = pq.read_table(outp)
        rdf = rt.drop(["fingerprint"]).to_pandas()
        rfp = fp_matrix(rt["fingerprint"])
        rpos = {p: i for i, p in enumerate(rdf.pocket_id)}
        missing = [p for p in sub.pocket_id if p not in rpos]
        d, within, same = [], True, []
        for i, p in zip(sub.index, sub.pocket_id):
            if p in rpos:
                delta = np.abs(rfp[rpos[p]] - fps[i])
                d.append(delta.max())
                within &= bool((delta <= ulp16(fps[i])).all())
                same.append((rfp[rpos[p]].astype(np.float16) == fps[i].astype(np.float16)).mean())
        # recomputed pockets absent from the atlas must be ones the atlas keep-filters drop
        extra = rdf[~rdf.pocket_id.isin(sub.pocket_id)]
        extra_ok = bool(((extra.burrow_score < MIN_SCORE) | (extra.plddt_mean < MIN_PLDDT)).all())
        m = float(max(d)) if d else float("nan")
        worst = max(worst, m) if d else worst
        all_ok &= within and extra_ok and not missing
        print(f"{stem}: atlas pockets={len(sub)} recomputed={len(rdf)} matched={len(d)} missing={len(missing)} "
              f"extra={len(extra)} (all filtered out: {extra_ok}) max|delta|={m:.2e} "
              f"within 1 fp16 step: {within} bit-identical fp16: {np.mean(same):.4f}")
    ok = all_ok
    print(f"overall max|delta| = {worst:.2e} -> {'PASS' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
