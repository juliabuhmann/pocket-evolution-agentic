"""Shared helpers for the site-building pipeline (scripts/sites/).

Status: first attempt; behaviour covered only by the toy tests in scripts/sites/tests/.

Parameters are read from the frozen PREREG.md table (single source of truth) instead of being
re-typed here; paths are resolved relative to the project root.
"""
import glob
import gzip
import os
import re
import sys

import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # scripts/
from project_paths import env_path  # noqa: E402  (external data locations; see config/paths.example.env)
ATLAS = env_path("ATLAS_DIR")
AFDB_V6 = env_path("AFDB_V6_DIR")
P = lambda *a: os.path.join(ROOT, *a)  # noqa: E731

POCKET_META = P("data", "large", "pocket_meta.parquet")
DERIVED = P("data", "derived")
PROTEINS_TSV = P("data", "ancestra", "inputs", "proteins.tsv")      # accession -> proteome, n_fragments
V6_FASTA_GLOB = P("data", "ancestra", "inputs", "proteomes", "*.fa")  # AFDB v6 sequences (CRC64-checked)
UNIPROT_FASTA_GLOB = P("data", "raw", "uniprot", "fasta", "*.fasta.gz")  # UniProt release in RELEASE.txt
UNIPROT_ANNOT = P("data", "derived", "uniprot_annot_atlas.parquet")
MAX_WORKERS = 24  # project-wide CPU budget for this task (other agents share the node)


def prereg_params(path: str = P("process", "PREREG.md")) -> dict:
    """Parse the '| name | value | origin |' table of PREREG.md into {name: value} (numbers converted)."""
    out = {}
    for line in open(path):
        m = re.match(r"^\|\s*([A-Z][A-Z0-9_]+)\s*\|\s*([^|]+?)\s*\|", line)
        if not m:
            continue
        v = m.group(2).replace(",", "")
        try:
            out[m.group(1)] = int(v) if re.fullmatch(r"-?\d+", v) else float(v)
        except ValueError:
            out[m.group(1)] = m.group(2)
    return out


def parse_residues(s: str) -> list[tuple[str, int]]:
    """'A:53 A:79' -> [('A', 53), ('A', 79)]. Insertion codes are not used by AFDB models."""
    out = []
    for tok in s.split():
        ch, num = tok.split(":")
        out.append((ch, int(num)))
    return out


def read_fasta(path: str) -> dict:
    op = gzip.open if path.endswith(".gz") else open
    seqs, acc, buf = {}, None, []
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if acc:
                    seqs[acc] = "".join(buf)
                h = line[1:].split()[0]
                acc = h.split("|")[1] if h.count("|") >= 2 else h  # sp|P12345|NAME or bare accession
                buf = []
            else:
                buf.append(line.strip())
    if acc:
        seqs[acc] = "".join(buf)
    return seqs


def read_fasta_glob(pattern: str) -> dict:
    seqs = {}
    for f in sorted(glob.glob(pattern)):
        seqs.update(read_fasta(f))
    return seqs


# ---- AFDB v6 model access (tar + byte-offset index produced by the atlas pipeline) ---------------
_TAR_IDX: dict = {}


def tar_for_proteome(proteome_stem: str) -> str:
    """'UP000005640_9606' -> AFDB v6 tar path."""
    hits = glob.glob(os.path.join(AFDB_V6, f"{proteome_stem}_*_v6.tar"))
    if len(hits) != 1:
        raise FileNotFoundError(f"{proteome_stem}: {hits}")
    return hits[0]


def tar_index(tar: str) -> pd.DataFrame:
    if tar not in _TAR_IDX:
        idx = pd.read_parquet(f"{ATLAS}/tar_index/{os.path.basename(tar)}.parquet")
        _TAR_IDX[tar] = idx[idx.name.str.endswith(".cif.gz")].set_index("name")
    return _TAR_IDX[tar]


def read_model(tar: str, name: str) -> str:
    r = tar_index(tar).loc[name]
    with open(tar, "rb") as fh:
        fh.seek(int(r.offset_data))
        return gzip.decompress(fh.read(int(r["size"]))).decode()


_SEQ = re.compile(r"^_entity_poly\.pdbx_seq_one_letter_code_can[ \t]*(?:\n;(.*?)\n;|([A-Z]+)[ \t]*$)", re.S | re.M)


def _cif_field(txt: str, key: str) -> str:
    m = re.search(rf"^{re.escape(key)}\s+(.+?)\s*$", txt, re.M)
    return m.group(1).strip().strip("\"'") if m else ""


def model_ref(txt: str) -> dict:
    """Model sequence + _struct_ref_seq alignment of model numbering (auth) to UniProt numbering."""
    m = _SEQ.search(txt)
    seq = re.sub(r"\s+", "", m.group(1) or m.group(2)) if m else ""
    g = lambda k: _cif_field(txt, k)  # noqa: E731
    return {"model_seq": seq,
            "db_align_beg": int(g("_struct_ref_seq.db_align_beg")),
            "db_align_end": int(g("_struct_ref_seq.db_align_end")),
            "auth_align_beg": int(g("_struct_ref_seq.pdbx_auth_seq_align_beg")),
            "auth_align_end": int(g("_struct_ref_seq.pdbx_auth_seq_align_end")),
            "accession": g("_struct_ref_seq.pdbx_db_accession")}


def model_name(accession: str, fragment: int, version: int = 6) -> str:
    return f"AF-{accession}-F{fragment}-model_v{version}.cif.gz"


def offset_of(ref: dict) -> int:
    """UniProt position = model auth_seq_id + offset (a single ungapped segment in AFDB models)."""
    return ref["db_align_beg"] - ref["auth_align_beg"]


def prereg_seeds(path: str = P("process", "PREREG.md")) -> list[int]:
    m = re.search(r"SEEDS\s*=\s*\[([\d,\s]+)\]", open(path).read())
    return [int(x) for x in m.group(1).split(",")]
