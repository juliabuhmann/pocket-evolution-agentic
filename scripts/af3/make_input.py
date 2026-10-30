#!/usr/bin/env python
"""Build an AlphaFold3 input JSON (protein + CCD ligand(s) [+ ions]) for `run_alphafold.py --norun_data_pipeline`.

Status: first attempt; checked on one human kinase (see docs/AF3.md), not yet on a broad set.

Steps
  1. Reference sequence: read the accession's sequence from our AFDB v6-derived proteome FASTAs
     (data/ancestra/inputs/proteomes/*.fa, built by scripts/build_ancestra_inputs.py from the AFDB v6 models).
  2. Cached AF3 data pipeline output (MSAs + templates): look for `<acc_lower>_data.json.gz` in the
     cache dirs; REQUIRE that its protein sequence equals the reference sequence. If the accession file
     is missing or its sequence differs, fall back to an exact-sequence lookup in each cache dir's
     `.af3io_data_index.json` (sequence -> file). The sibling project found 3/208 accession hits with a
     different sequence, so the sequence check is mandatory.
  3. If no cached entry matches: use --unpaired-msa-a3m if given (no templates, no paired MSA); otherwise
     exit with an error, unless --allow-single-sequence, in which case the
     protein gets empty MSAs and no templates (AF3 "MSA-free" mode; expect lower accuracy).
  4. Add ligands (one chain per CCD code, `ccdCodes`) and ions (also CCD ligands, e.g. MG, ZN), set the
     model seeds, write JSON.

Usage
  python scripts/af3/make_input.py --acc P24941 --ligand ATP --ion MG --seeds 1 \
      --out data/large/af3_inputs/p24941_atp.json
"""
import argparse
import glob
import gzip
import json
import os
import string
import sys

WS = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DEFAULT_FASTA_GLOB = os.path.join(WS, "data/ancestra/inputs/proteomes/*.fa")
# Precomputed AF3 MSAs/templates (PROMPT.md, "Co-folding resources"); read-only.
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # scripts/
from project_paths import env_path  # noqa: E402  (external data locations; see config/paths.example.env)
DEFAULT_CACHE_DIRS = [
    env_path("AF3_MSA_CACHE_HUMAN"),
    env_path("AF3_MSA_CACHE_YEAST"),
]
INDEX_NAME = ".af3io_data_index.json"
# AF3 input dialect; version 2 is what the cached files use and v3.0.4 accepts it.
DIALECT, VERSION = "alphafold3", 2


def read_fasta_seq(acc, fasta_glob):
    """Return the sequence for `acc` (header '>ACC') from the proteome FASTAs, or None."""
    target = acc.upper()
    for path in sorted(glob.glob(fasta_glob)):
        with open(path) as fh:
            hit, seq = False, []
            for line in fh:
                if line.startswith(">"):
                    if hit:
                        return "".join(seq), path
                    hit = line[1:].split()[0].upper() == target
                elif hit:
                    seq.append(line.strip())
            if hit:
                return "".join(seq), path
    return None, None


def load_json_gz(path):
    with gzip.open(path, "rt") as fh:
        return json.load(fh)


def cached_protein(data, path):
    prots = [s["protein"] for s in data["sequences"] if "protein" in s]
    if len(prots) != 1:
        sys.exit(f"ERROR: expected exactly one protein entity in {path}, found {len(prots)}")
    return prots[0]


def find_cached(acc, seq, cache_dirs):
    """Return (protein_entry, path, how) for a cached entry whose sequence == seq, else (None, None, reason)."""
    reasons = []
    for d in cache_dirs:
        p = os.path.join(d, f"{acc.lower()}_data.json.gz")
        if os.path.exists(p):
            prot = cached_protein(load_json_gz(p), p)
            if prot["sequence"] == seq:
                return prot, p, "accession"
            reasons.append(f"{p}: sequence differs (cached len {len(prot['sequence'])}, ref len {len(seq)})")
    for d in cache_dirs:
        idx = os.path.join(d, INDEX_NAME)
        if not os.path.exists(idx):
            continue
        with open(idx) as fh:
            p = json.load(fh).get("protein", {}).get(seq)
        if p:
            prot = cached_protein(load_json_gz(p), p)
            if prot["sequence"] == seq:  # re-check: the index could be stale
                return prot, p, "sequence-index"
    reasons.append("no exact-sequence entry in any cache index")
    return None, None, "; ".join(reasons)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--acc", required=True, help="UniProt accession (as in the AFDB v6 proteome FASTAs)")
    ap.add_argument("--ligand", action="append", default=[], help="CCD code; repeat for several ligand copies/types")
    ap.add_argument("--ion", action="append", default=[], help="ion CCD code (e.g. MG, ZN); repeatable")
    ap.add_argument("--seeds", type=int, nargs="+", default=[1], help="modelSeeds (default: 1)")
    ap.add_argument("--name", help="job name (default: <acc>_<ligands>)")
    ap.add_argument("--out", required=True, help="output .json path")
    ap.add_argument("--fasta-glob", default=DEFAULT_FASTA_GLOB)
    ap.add_argument("--cache-dir", action="append", help="AF3 data-json cache dir(s); default: shared human+yeast")
    ap.add_argument("--unpaired-msa-a3m",
                    help="if no matching cached MSA: use this A3M (first record must equal the reference sequence; "
                         "e.g. from scripts/af3/colabfold_msa.py) as unpairedMsa, with no pairedMsa and no templates")
    ap.add_argument("--allow-single-sequence", action="store_true",
                    help="if no matching cached MSA: use empty MSAs/templates instead of failing")
    a = ap.parse_args()

    seq, fasta = read_fasta_seq(a.acc, a.fasta_glob)
    if seq is None:
        sys.exit(f"ERROR: {a.acc} not found in {a.fasta_glob}")
    prot, src, how = find_cached(a.acc, seq, a.cache_dir or DEFAULT_CACHE_DIRS)
    chain_ids = iter(string.ascii_uppercase)
    pid = next(chain_ids)
    if prot is not None:
        entity = {"protein": {"id": pid, "sequence": seq,
                              "modifications": prot.get("modifications") or [],
                              "unpairedMsa": prot["unpairedMsa"], "pairedMsa": prot["pairedMsa"],
                              "templates": prot["templates"]}}
        msa_note = f"cached ({how}): {src}"
    elif a.unpaired_msa_a3m:
        with open(a.unpaired_msa_a3m) as fh:
            a3m = fh.read()
        first = a3m.split(">", 2)[1].split("\n", 1)[1].replace("\n", "")
        if first != seq:
            sys.exit(f"ERROR: first record of {a.unpaired_msa_a3m} != reference sequence of {a.acc}")
        entity = {"protein": {"id": pid, "sequence": seq, "modifications": [],
                              "unpairedMsa": a3m, "pairedMsa": "", "templates": []}}
        msa_note = f"A3M ({a.unpaired_msa_a3m}; no cache match: {how}; no templates)"
    elif a.allow_single_sequence:
        entity = {"protein": {"id": pid, "sequence": seq, "modifications": [],
                              "unpairedMsa": "", "pairedMsa": "", "templates": []}}
        msa_note = f"SINGLE-SEQUENCE (no cache match: {how})"
    else:
        sys.exit(f"ERROR: no cached MSA with matching sequence for {a.acc}: {how}\n"
                 "Use --allow-single-sequence or run the AF3 data pipeline (docs/AF3.md).")

    seqs = [entity]
    for code in a.ligand + a.ion:
        seqs.append({"ligand": {"id": next(chain_ids), "ccdCodes": [code.upper()]}})
    name = a.name or "_".join([a.acc.lower()] + [c.lower() for c in a.ligand + a.ion])
    job = {"dialect": DIALECT, "version": VERSION, "name": name, "modelSeeds": a.seeds,
           "sequences": seqs, "bondedAtomPairs": None, "userCCD": None}
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with open(a.out, "w") as fh:
        json.dump(job, fh)
    n_msa = entity["protein"]["unpairedMsa"].count(">")
    print(f"{name}: len={len(seq)} ref={os.path.basename(fasta)} msa={msa_note} "
          f"unpaired_seqs={n_msa} templates={len(entity['protein']['templates'])} "
          f"ligands={a.ligand} ions={a.ion} seeds={a.seeds} -> {a.out}")


if __name__ == "__main__":
    main()
