"""Shared helpers for A4 deep dives (scripts/a4/*).

Cases are rows of results/a3/deep_dive_shortlist.tsv, selected by their A3 event id (column `event`); every accession,
site id and ligand label is read from that file, never typed here. Structures: AFDB v6 models (full-atom mmCIF) read
from the AFDB tars via scripts/sites/common.py; experimental structures from the local PDB mirror (PDB_MIRROR).
Status: first attempt, not independently verified.
"""
from __future__ import annotations

import gzip
import os
import subprocess
import sys

import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
P = lambda *a: os.path.join(ROOT, *a)  # noqa: E731
sys.path.insert(0, P("scripts", "sites"))
import common as S  # noqa: E402  (scripts/sites/common.py: AFDB tar access)

SHORTLIST = P("results", "a3", "deep_dive_shortlist.tsv")
RES = P("results", "a4")
MODELS = P("data", "large", "a4", "models")
sys.path.insert(0, P("scripts"))
from project_paths import env_path  # noqa: E402  (see config/paths.example.env)
PDB_MIRROR = env_path("PDB_MIRROR")  # layout <id[1:3]>/<id>.cif.gz
STRUCT_BIN = P("conda_envs", "usalign", "bin")   # USalign / TMalign (conda: bioconda usalign, tmalign)
FOLDSEEK = P("conda_envs", "ancestra", "bin", "foldseek")
N_CPU = 8

# case name -> A3 event id (results/a3/deep_dive_shortlist.tsv, column `event`), as requested for A4
CASES = {
    "plp_bcat2_cysm": "C3.20.10.10|C3.40.50.1100|PLP",
    "zn_end_hagh": "C3.20.20.150|C3.60.15.10|metal:Zn",
    "fad_ckx7_daua": "C3.50.50.60|F294|FAD/FMN",
    "heme_ccpa_hbb": "C1.10.490.10|C1.10.760.10|heme",
    "lipid_plekha8_sphk1": "C1.10.3520.10|C2.60.200.40|lipid",
}
CONTACT_CUTOFF = 4.5  # Å heavy-atom ligand contact (same as PREREG AF3 contact criterion)

for d in (RES, MODELS):
    os.makedirs(d, exist_ok=True)


def case_row(case: str) -> pd.Series:
    sl = pd.read_csv(SHORTLIST, sep="\t")
    r = sl[sl.event == CASES[case]]
    assert len(r) == 1, (case, len(r))
    return r.iloc[0]


def case_dir(case: str) -> str:
    d = os.path.join(RES, case)
    os.makedirs(d, exist_ok=True)
    return d


_SITES = None


def sites() -> pd.DataFrame:
    global _SITES
    if _SITES is None:
        _SITES = pd.read_parquet(P("data", "derived", "sites.parquet"),
                                 columns=["site_id", "accession", "taxid", "residues", "n_res", "site_volume_A3",
                                          "rep_pocket_id", "fragments"]).set_index("site_id")
    return _SITES


def site_residues(site_id: str) -> np.ndarray:
    return np.unique(np.asarray(sites().loc[site_id, "residues"], np.int64))


def proteome_stem(acc: str) -> str:
    h = pd.read_parquet(P("data", "derived", "hog_table.parquet"), columns=["accession", "species"])
    s = h.loc[h.accession == acc, "species"]
    if len(s):
        return s.iloc[0]
    tax = int(sites().query("accession == @acc").taxid.iloc[0])
    pr = pd.read_csv(P("data", "derived", "proteomes.tsv"), sep="\t")
    return f"{pr.loc[pr.taxid == tax, 'proteome'].iloc[0]}_{tax}"


def afdb_model(acc: str, fragment: int = 1) -> str:
    """Write the AFDB v6 mmCIF of acc (fragment F1) to MODELS and return the path (UniProt numbering = auth + offset)."""
    out = os.path.join(MODELS, S.model_name(acc, fragment).replace(".gz", ""))
    if not os.path.exists(out):
        tar = S.tar_for_proteome(proteome_stem(acc))
        txt = S.read_model(tar, S.model_name(acc, fragment))
        ref = S.model_ref(txt)
        assert S.offset_of(ref) == 0, (acc, "non-zero UniProt offset; handle fragments explicitly")
        open(out, "w").write(txt)
    return out


def pdb_path(pdb_id: str) -> str:
    p = os.path.join(PDB_MIRROR, pdb_id.lower()[1:3], f"{pdb_id.lower()}.cif.gz")
    return p if os.path.exists(p) else ""


def run(cmd: list[str], **kw) -> str:
    return subprocess.run(cmd, check=True, capture_output=True, text=True, **kw).stdout


def biolip(accs: set[str]) -> pd.DataFrame:
    """BioLiP rows whose UniProt column is in accs (data/raw/biolip/BioLiP.txt.gz; columns per readme.txt)."""
    cols = ["pdb", "chain", "resolution", "bs", "ccd", "lig_chain", "lig_serial", "res_pdb", "res_renum",
            "cat_pdb", "cat_renum", "ec", "go", "aff1", "aff2", "aff3", "aff4", "uniprot", "pubmed", "len", "seq"]
    rows = []
    with gzip.open(P("data", "raw", "biolip", "BioLiP.txt.gz"), "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) > 17 and f[17] in accs:
                rows.append(f[:len(cols)] + [""] * (len(cols) - len(f[:len(cols)])))
    return pd.DataFrame(rows, columns=cols)


# ---- sequences / residue mapping -------------------------------------------------------------------------------
_SEQS: dict = {}


def uniprot_seq(acc: str) -> str:
    """Atlas UniProt sequence (Ancestra input FASTA, data/ancestra/inputs/proteomes = atlas v6 model sequences)."""
    if acc not in _SEQS:
        sys.path.insert(0, P("scripts", "a1"))
        from run_a1 import FASTA_DIR, read_fasta_dir  # noqa: E402
        _SEQS.update(read_fasta_dir(FASTA_DIR, {acc}))
    return _SEQS[acc]


def sg_map(seq_struct: str, seq_ref: str) -> tuple[np.ndarray, float]:
    """Semi-global alignment (free end gaps; BLOSUM62, open 10 / extend 1 as in A1) of a structure chain sequence onto
    a reference sequence. Returns map[i] = 1-based ref position of chain residue i (0-based index; 0 = gap) and the
    identity over aligned columns."""
    import parasail
    r = parasail.sg_trace_striped_sat(seq_struct, seq_ref, 10, 1, parasail.blosum62)
    qa, qb = r.traceback.query, r.traceback.ref
    m, i, j, n_al, n_id = np.zeros(len(seq_struct), np.int64), 0, 0, 0, 0
    for a, b in zip(qa, qb):
        if a != "-" and b != "-":
            m[i] = j + 1; n_al += 1; n_id += a == b
        i += a != "-"; j += b != "-"
    return m, n_id / max(1, n_al)
