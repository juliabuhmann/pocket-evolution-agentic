"""A1 core: global alignment -> residue map, site mapping, site-equivalence rule (DESIGN v2 §4 A1).

Pure functions only (no project data); exercised by the toy tests in scripts/a1/tests/.
Status: first attempt; behaviour covered only by those toy tests.

Conventions
- Residue numbers are 1-based (UniProt / AFDB v6 model numbering).
- `aln_map[i]` = 1-based position in B aligned to position i of A (0 = gap / unaligned); index 0 unused.
- Site-equivalence: the A site's residues are mapped to B (residues falling in gaps are dropped); the mapped set
  is compared with every B site by Jaccard; the A site is "site-equivalent" in B if max Jaccard >= SITE_EQUIV_JACCARD
  (PREREG table). A site with no mapped residue has Jaccard 0.
"""
import os
import sys

import numpy as np
import parasail

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "sites"))
from common import prereg_params  # noqa: E402  (scripts/sites/common.py: PREREG table parser)

PREREG = prereg_params()
SITE_EQUIV_JACCARD = float(PREREG["SITE_EQUIV_JACCARD"])  # 0.3
NEAR_IDENTICAL_ID = float(PREREG["NEAR_IDENTICAL_ID"])    # 0.95 (ceiling set)
# Alignment scoring fixed by the A1 task specification: BLOSUM62, gap open 10, gap extend 1.
GAP_OPEN, GAP_EXTEND = 10, 1
MATRIX = parasail.blosum62


def align(seq_a: str, seq_b: str):
    """Global (Needleman-Wunsch) alignment; returns (aligned_a, aligned_b) strings with '-' gaps."""
    r = parasail.nw_trace_striped_sat(seq_a, seq_b, GAP_OPEN, GAP_EXTEND, MATRIX)
    tb = r.traceback
    return tb.query, tb.ref


def aln_to_map(aln_a: str, aln_b: str):
    """Residue map A->B and B->A from aligned strings, plus number of identical aligned pairs."""
    qa = np.frombuffer(aln_a.encode(), dtype="S1")
    qb = np.frombuffer(aln_b.encode(), dtype="S1")
    ga, gb = qa == b"-", qb == b"-"
    ia = np.cumsum(~ga)  # 1-based position in A at each column (valid where ~ga)
    ib = np.cumsum(~gb)
    both = ~ga & ~gb
    la, lb = int(ia[-1]) if len(ia) else 0, int(ib[-1]) if len(ib) else 0
    m_ab = np.zeros(la + 1, np.int32)
    m_ba = np.zeros(lb + 1, np.int32)
    m_ab[ia[both]] = ib[both]
    m_ba[ib[both]] = ia[both]
    n_ident = int((both & (qa == qb)).sum())
    return m_ab, m_ba, n_ident


def identity(n_ident: int, len_a: int, len_b: int) -> float:
    """Sequence identity = identical aligned positions / length of the shorter sequence (named choice, A1)."""
    return n_ident / max(1, min(len_a, len_b))


def map_site(residues: np.ndarray, aln_map: np.ndarray, shift: int = 0, len_b: int | None = None) -> np.ndarray:
    """Map 1-based residues of A to B; gaps dropped. `shift` adds k to mapped positions (shift-by-k control);
    positions shifted outside 1..len_b are dropped."""
    r = np.asarray(residues, np.int64)
    r = r[(r >= 1) & (r < len(aln_map))]
    m = aln_map[r]
    m = m[m > 0].astype(np.int64)
    if shift:
        m = m + shift
        hi = len_b if len_b is not None else np.iinfo(np.int64).max
        m = m[(m >= 1) & (m <= hi)]
    return np.unique(m)


def jaccard(a: np.ndarray, b: np.ndarray) -> float:
    if len(a) == 0 and len(b) == 0:
        return 0.0
    inter = len(np.intersect1d(a, b, assume_unique=True))
    return inter / (len(a) + len(b) - inter)


def best_match(mapped: np.ndarray, target_sites: list) -> tuple[float, int]:
    """(max Jaccard, index of best target site; -1 if none or Jaccard 0). Ties -> lowest index."""
    best, bi = 0.0, -1
    if len(mapped) == 0:
        return 0.0, -1
    for k, s in enumerate(target_sites):
        j = jaccard(mapped, s)
        if j > best:
            best, bi = j, k
    return best, bi


def is_equivalent(jac: float, threshold: float = SITE_EQUIV_JACCARD) -> bool:
    return jac >= threshold
