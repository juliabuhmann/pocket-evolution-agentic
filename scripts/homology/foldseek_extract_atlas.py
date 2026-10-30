#!/usr/bin/env python
"""Extract AFDB v6 PDB models of atlas accessions from the proteome tars.

Inputs (paths are CLI arguments with project defaults):
  --acc    data/derived/atlas_acc.list   (one UniProt accession per line)
  --prot   data/derived/proteomes.tsv     (proteome, taxid, mnemonic) -> tar name
  --tardir $AFDB_V6_DIR (environment variable; see config/paths.example.env)
Output: <out>/<proteome>/AF-<acc>-F<n>-model_v6.pdb.gz  (all fragments F1..Fn kept)
        <out>/extract_manifest.tsv  (accession, fragment, member, proteome)

PDB (not mmCIF) members are taken; each tar holds both formats of the same model.
Runs one process per tar.
"""
import argparse
import csv
import os
import re
import tarfile
from multiprocessing import Pool

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
MEMBER_RE = re.compile(r"AF-([A-Z0-9]+)-F(\d+)-model_v(\d+)\.pdb\.gz$")


def extract_one(args):
    tar_path, proteome, out_dir, accs = args
    dest = os.path.join(out_dir, proteome)
    os.makedirs(dest, exist_ok=True)
    rows = []
    with tarfile.open(tar_path, "r:") as tf:
        for m in tf:
            mm = MEMBER_RE.search(m.name)
            if not mm or mm.group(1) not in accs:
                continue
            target = os.path.join(dest, os.path.basename(m.name))
            if not (os.path.exists(target) and os.path.getsize(target) == m.size):
                with tf.extractfile(m) as src, open(target, "wb") as fo:
                    fo.write(src.read())
            rows.append((mm.group(1), int(mm.group(2)), os.path.basename(m.name), proteome))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--acc", default=os.path.join(ROOT, "data/derived/atlas_acc.list"))
    ap.add_argument("--prot", default=os.path.join(ROOT, "data/derived/proteomes.tsv"))
    ap.add_argument("--tardir", default=os.environ.get("AFDB_V6_DIR"), required=not os.environ.get("AFDB_V6_DIR"))
    ap.add_argument("--out", default=os.path.join(ROOT, "data/foldseek/pdb"))
    ap.add_argument("--procs", type=int, default=16)
    a = ap.parse_args()

    accs = {l.strip() for l in open(a.acc) if l.strip()}
    jobs = []
    with open(a.prot) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            tar = os.path.join(a.tardir, f"{r['proteome']}_{r['taxid']}_{r['mnemonic']}_v6.tar")
            if not os.path.exists(tar):
                raise FileNotFoundError(tar)
            jobs.append((tar, r["proteome"], a.out, accs))
    # largest tars first for load balance
    jobs.sort(key=lambda j: -os.path.getsize(j[0]))
    os.makedirs(a.out, exist_ok=True)
    rows = []
    with Pool(a.procs) as pool:
        for res in pool.imap_unordered(extract_one, jobs):
            rows.extend(res)
            print(f"{res[0][3] if res else '?'}: {len(res)} models", flush=True)
    rows.sort()
    with open(os.path.join(a.out, "extract_manifest.tsv"), "w") as fo:
        fo.write("accession\tfragment\tmember\tproteome\n")
        for r in rows:
            fo.write("\t".join(map(str, r)) + "\n")
    found = {r[0] for r in rows}
    missing = sorted(accs - found)
    print(f"accessions requested {len(accs)}, found {len(found)}, models {len(rows)}, missing {len(missing)}")
    with open(os.path.join(a.out, "missing_accessions.txt"), "w") as fo:
        fo.write("\n".join(missing) + ("\n" if missing else ""))


if __name__ == "__main__":
    main()
