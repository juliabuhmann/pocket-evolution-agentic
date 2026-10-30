#!/usr/bin/env python
"""Build Ancestra inputs for the tier-1 pocket-atlas proteomes: one FASTA per proteome + NCBI guide tree.

Status: first attempt; tested on a subset of proteomes only (see docs/TOOLS.md). Run on all 46 on 2026-10-28: 552,810 proteins, 0 CRC64 failures.

Design choice (documented in docs/TOOLS.md, section "Ancestra on tier 1"):
  sequences are read from the AFDB v6 model files themselves (the same files the pocket atlas was
  computed from), not from the current UniProt release, so protein IDs and residue numbering match the
  atlas 1:1. Per model we read `_entity_poly.pdbx_seq_one_letter_code_can`, and from
  `_ma_target_ref_db_details` the accession, gene name, taxid, `seq_db_align_begin/end` and the UniProt
  CRC64 `seq_db_sequence_checksum` of the full sequence. Long human proteins split into overlapping
  fragments (F1..Fn) are stitched back via seq_db_align_begin and the result is checked against the
  CRC64 of the full UniProt sequence; a protein that fails the check is reported and skipped.

Outputs (under --out):
  proteomes/<UPID>_<taxid>.fa      one protein per accession; stem = QfO naming that
                                   `ancestra.speciestree ncbi --leaf-naming qfo` expects
  proteins.tsv                     accession, proteome, taxid, gene_name, length, n_fragments, crc64_ok
  guide_tree.nwk                   NCBI-taxonomy induced tree (if --taxdump given)

  python scripts/build_ancestra_inputs.py --out data/ancestra/inputs --workers 16 \
      --taxdump data/raw/ncbi_taxdump [--only HELPY,ECOLI]
"""
import argparse
import gzip
import os
import re
import sys
from concurrent.futures import ProcessPoolExecutor

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # scripts/
from project_paths import env_path  # noqa: E402  (external data locations; see config/paths.example.env)
ATLAS = env_path("ATLAS_DIR")
# NCBI taxonomy dump with nodes.dmp/names.dmp (the atlas ncbi/ dir only has rankedlineage.dmp + merged.dmp,
# which lack unranked clades and parent links that the Ancestra tree builder needs).
TAXDUMP_URL = "https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz"


# --- UniProt CRC64 (ISO 3309 polynomial; same algorithm as Bio.SeqUtils.CheckSum.crc64) -------------
def _crc_table():
    tab = []
    for i in range(256):
        lo, hi = i, 0
        for _ in range(8):
            r = lo & 1
            lo >>= 1
            if hi & 1:
                lo |= 1 << 31
            hi >>= 1
            if r:
                hi ^= 0xD8000000
        tab.append(hi)
    return tab


_TAB = _crc_table()


def crc64(seq: str) -> str:
    lo = hi = 0
    for c in seq:
        shr = (hi & 0xFF) << 24
        t_hi, t_lo = hi >> 8, (lo >> 8) | shr
        idx = (lo ^ ord(c)) & 0xFF
        hi, lo = t_hi ^ _TAB[idx], t_lo
    return f"{hi:08X}{lo:08X}"


# --- mmCIF field extraction (AFDB files are machine-written; simple regex parsing suffices) ----------
# value is either a ;-delimited text block (long sequences) or inline on the same line (short ones)
_SEQ = re.compile(r"^_entity_poly\.pdbx_seq_one_letter_code_can[ \t]*(?:\n;(.*?)\n;|([A-Z]+)[ \t]*$)", re.S | re.M)


def _field(txt: str, key: str) -> str:
    m = re.search(rf"^_ma_target_ref_db_details\.{key}\s+(.+?)\s*$", txt, re.M)
    if not m:
        return ""
    v = m.group(1).strip()
    return v[1:-1] if v[:1] in "\"'" and v[-1:] == v[:1] else v


def parse_model(txt: str) -> dict:
    m = _SEQ.search(txt)
    seq = re.sub(r"\s+", "", m.group(1) or m.group(2)) if m else ""
    return {"accession": _field(txt, "db_accession"), "gene_name": _field(txt, "gene_name"),
            "taxid": _field(txt, "ncbi_taxonomy_id"), "begin": int(_field(txt, "seq_db_align_begin") or 1),
            "end": int(_field(txt, "seq_db_align_end") or 0), "crc64": _field(txt, "seq_db_sequence_checksum"),
            "seq": seq}


def stitch(frags: list[dict]) -> tuple[str, bool]:
    """Overlapping windows -> full sequence; returns (sequence, windows_consistent)."""
    frags = sorted(frags, key=lambda f: f["begin"])
    full, ok = "", True
    for f in frags:
        b = f["begin"] - 1
        if b > len(full):
            return "", False  # gap: cannot reconstruct
        ok &= full[b:b + len(f["seq"])] == f["seq"][: max(0, len(full) - b)]
        full = full[:b] + f["seq"] if b + len(f["seq"]) > len(full) else full
    return full, ok


def process_tar(tar: str) -> tuple[str, list[dict]]:
    idx = pd.read_parquet(f"{ATLAS}/tar_index/{os.path.basename(tar)}.parquet")
    idx = idx[idx.name.str.endswith(".cif.gz")].sort_values("offset_data")
    recs = []
    with open(tar, "rb") as fh:
        for name, off, size in zip(idx.name, idx.offset_data, idx["size"]):
            fh.seek(int(off))
            r = parse_model(gzip.decompress(fh.read(int(size))).decode())
            r["fragment"] = int(re.search(r"-F(\d+)-", name).group(1))
            r["model"] = name
            recs.append(r)
    return tar, recs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--only", default="", help="comma-separated proteome codes (e.g. HELPY,ECOLI) for a test run")
    ap.add_argument("--taxdump", default="", help="dir with nodes.dmp/names.dmp/merged.dmp (from TAXDUMP_URL)")
    a = ap.parse_args()

    wl = pd.read_parquet(f"{ATLAS}/worklist.parquet")
    wl = wl[wl.tier == 1]
    tars = sorted(wl.source.unique())
    if a.only:
        codes = set(a.only.split(","))
        tars = [t for t in tars if os.path.basename(t).split("_")[2] in codes]
    os.makedirs(f"{a.out}/proteomes", exist_ok=True)

    rows, fails = [], 0
    with ProcessPoolExecutor(a.workers) as ex:
        for tar, recs in ex.map(process_tar, tars):
            stem = "_".join(os.path.basename(tar).split("_")[:2])  # UPxxxx_<taxid>
            by_acc: dict[str, list] = {}
            for r in recs:
                by_acc.setdefault(r["accession"], []).append(r)
            with open(f"{a.out}/proteomes/{stem}.fa", "w") as out:
                for acc, fr in by_acc.items():
                    seq, consistent = stitch(fr) if len(fr) > 1 else (fr[0]["seq"], True)
                    ok = consistent and crc64(seq) == fr[0]["crc64"]
                    rows.append({"accession": acc, "proteome": stem, "taxid": fr[0]["taxid"],
                                 "gene_name": fr[0]["gene_name"], "length": len(seq),
                                 "n_fragments": len(fr), "crc64_ok": ok})
                    if not ok:
                        fails += 1
                        print(f"WARN {stem} {acc}: sequence check failed (n_fragments={len(fr)}); skipped",
                              file=sys.stderr)
                        continue
                    out.write(f">{acc}\n")
                    out.writelines(seq[i:i + 60] + "\n" for i in range(0, len(seq), 60))
            print(f"{stem}: {len(by_acc)} proteins from {len(recs)} models", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(f"{a.out}/proteins.tsv", sep="\t", index=False)
    print(f"total proteins {len(df)}, sequence-check failures {fails}, "
          f"multi-fragment proteins {(df.n_fragments > 1).sum()}")

    if a.taxdump:
        sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "repos", "ancestra-mvp-ai"))
        from ancestra.speciestree import ncbi_tree, qfo_leaf_taxids, write_tree
        import glob
        fas = sorted(glob.glob(f"{a.out}/proteomes/*.fa"))
        t = ncbi_tree(qfo_leaf_taxids(fas), a.taxdump)
        write_tree(t, f"{a.out}/guide_tree.nwk", lengths=False)
        print("guide tree:", f"{a.out}/guide_tree.nwk")


if __name__ == "__main__":
    main()
