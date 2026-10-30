"""Vectorised homology-evidence flags for protein / site pairs (DESIGN §3 "remote homolog" layers).

Usage
-----
    from scripts.homology.pairs import HomologyIndex
    hx = HomologyIndex.from_files()                    # data/derived/homology_labels.parquet (+ Foldseek hits if present)
    ia, ib = hx.encode(acc_a), hx.encode(acc_b)         # accession strings -> int32 codes (-1 = not in atlas)
    flags = hx.pair_flags(ia, ib, cath_sf_a=..., cath_sf_b=...)   # dict name -> np.bool_ array

All set-valued labels are stored as CSR (indptr, int32 label codes). "Shared label" for a pair chunk is computed by
exploding both sides to int64 keys (pair_index * n_labels + label_code), concatenating, sorting and finding adjacent
duplicates (labels are unique within a protein, so a duplicate key means the label occurs on both sides).
Work is done in chunks (default 4M pairs) so peak memory stays at a few GB for ~1e8 pairs.

Flags returned (pairs where either accession is unknown get False):
  shared_panther, shared_cog (eggNOG COG/KOG), shared_pfam_clan (clan, or the family itself when clanless),
  shared_supfam, shared_gene3d (protein-level Gene3D/CATH from UniProt), shared_ecod_h (good-domain ECOD H-group,
  protein level), same_afdb_cluster, foldseek_hit (either direction, E < threshold applied when the hit table was
  built), and — only when site-level CATH labels are passed — shared_cath_sf (C.A.T.H equal) and
  shared_cath_topology (C.A.T equal); with site-level ECOD X-groups passed, shared_ecod_x_site.
Availability flags for the "unrelated" vs "undetermined" call: both_pfam, both_in_foldseek.

Status: toy tests in tests_pairs.py pass (see that file); not yet validated on the full pair universe.
"""
from __future__ import annotations

import os
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
LABELS = os.path.join(ROOT, "data/derived/homology_labels.parquet")
FOLDSEEK_HITS = os.path.join(ROOT, "data/foldseek/allvsall_hits.parquet")
FOLDSEEK_ENTRIES = os.path.join(ROOT, "data/foldseek/atlas_db_accessions.txt")
FOLDSEEK_EVALUE = 1e-3  # PREREG FOLDSEEK_EVALUE

SET_COLUMNS = {
    "shared_panther": "panther",
    "shared_cog": "eggnog_cog",
    "shared_pfam_clan": "pfam_clan_or_fam",
    "shared_supfam": "supfam",
    "shared_gene3d": "gene3d",
    "shared_ecod_h": "ecod_h_good",
    "same_afdb_cluster": "afdb_cluster",  # list of repIds (some accessions have several)
}


@dataclass
class CSR:
    indptr: np.ndarray  # int64, len n_prot+1
    codes: np.ndarray  # int32
    n_labels: int

    @classmethod
    def from_lists(cls, lists) -> "CSR":
        lens = np.fromiter((len(x) for x in lists), dtype=np.int64, count=len(lists))
        flat = [v for x in lists for v in x]
        uniq, codes = np.unique(np.asarray(flat, dtype=object).astype(str), return_inverse=True) if flat else ([], np.zeros(0, int))
        indptr = np.zeros(len(lists) + 1, dtype=np.int64)
        np.cumsum(lens, out=indptr[1:])
        return cls(indptr, codes.astype(np.int32), max(len(uniq), 1))

    def counts(self) -> np.ndarray:
        return np.diff(self.indptr)


def _explode(csr: CSR, prot: np.ndarray, pair_idx: np.ndarray):
    """Return int64 keys pair_idx*n_labels+code for every label of prot[i]."""
    start = csr.indptr[prot]
    cnt = csr.indptr[prot + 1] - start
    tot = int(cnt.sum())
    if tot == 0:
        return np.zeros(0, np.int64)
    rep_pair = np.repeat(pair_idx.astype(np.int64), cnt)
    # position within each protein's label run
    offs = np.arange(tot, dtype=np.int64) - np.repeat(np.cumsum(cnt) - cnt, cnt)
    codes = csr.codes[np.repeat(start, cnt) + offs]
    return rep_pair * csr.n_labels + codes


def shared_any(csr: CSR, a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Bool per pair: label sets of protein a[i] and b[i] intersect. a, b int arrays with valid indices."""
    n = len(a)
    out = np.zeros(n, dtype=bool)
    cnt = csr.counts()
    ok = (cnt[a] > 0) & (cnt[b] > 0)
    idx = np.nonzero(ok)[0]
    if len(idx) == 0:
        return out
    ka = _explode(csr, a[idx], np.arange(len(idx)))
    kb = _explode(csr, b[idx], np.arange(len(idx)))
    k = np.concatenate([ka, kb])
    k.sort(kind="stable")
    dup = k[1:][k[1:] == k[:-1]]
    hit_local = np.unique(dup // csr.n_labels)
    out[idx[hit_local]] = True
    return out


def _site_label_equal(la, lb, transform=None) -> np.ndarray:
    sa = pd.Series(la, dtype=object)
    sb = pd.Series(lb, dtype=object)
    if transform is not None:
        sa, sb = sa.map(transform, na_action="ignore"), sb.map(transform, na_action="ignore")
    good = sa.notna().to_numpy() & sb.notna().to_numpy()
    good &= (sa.astype(str) != "").to_numpy() & (sb.astype(str) != "").to_numpy()
    return good & (sa.to_numpy() == sb.to_numpy())


def cath_topology(s):
    """C.A.T.H superfamily string -> C.A.T topology string."""
    if not isinstance(s, str) or s.count(".") < 2:
        return None
    return ".".join(s.split(".")[:3])


@dataclass
class HomologyIndex:
    accessions: pd.Index
    sets: dict = field(default_factory=dict)  # flag name -> CSR
    foldseek_keys: np.ndarray | None = None  # sorted int64 min*N+max
    in_foldseek: np.ndarray | None = None  # bool per protein

    # ---------- construction ----------
    @classmethod
    def from_frame(cls, df: pd.DataFrame, foldseek_pairs=None, foldseek_accessions=None) -> "HomologyIndex":
        acc = pd.Index(df["accession"].astype(str))
        assert acc.is_unique
        hx = cls(acc)
        for flag, col in SET_COLUMNS.items():
            if col in df:
                vals = [[] if x is None or (isinstance(x, float) and np.isnan(x)) else
                        ([x] if isinstance(x, str) else list(x)) for x in df[col]]
                hx.sets[flag] = CSR.from_lists(vals)
        if foldseek_pairs is not None:
            hx.set_foldseek(*foldseek_pairs)
        if foldseek_accessions is not None:
            hx.in_foldseek = acc.isin(pd.Index(foldseek_accessions))
        return hx

    @classmethod
    def from_files(cls, labels=LABELS, foldseek_hits=FOLDSEEK_HITS, foldseek_entries=FOLDSEEK_ENTRIES,
                   evalue=FOLDSEEK_EVALUE) -> "HomologyIndex":
        df = pd.read_parquet(labels)
        hx = cls.from_frame(df)
        if foldseek_entries and os.path.exists(foldseek_entries):
            ent = [l.strip() for l in open(foldseek_entries) if l.strip()]
            hx.in_foldseek = hx.accessions.isin(pd.Index(ent))
        if foldseek_hits and os.path.exists(foldseek_hits):
            hx.load_foldseek_hits(foldseek_hits, evalue)
        return hx

    def load_foldseek_hits(self, path, evalue=FOLDSEEK_EVALUE):
        """Read Foldseek hit parquet (query/target = AF-<acc>-F<n>-model_v6) and collapse to accession pairs."""
        import duckdb

        con = duckdb.connect()
        con.register("acc", pd.DataFrame({"acc": self.accessions, "i": np.arange(len(self.accessions), dtype=np.int64)}))
        n = len(self.accessions)
        keys = con.execute(
            f"""
            WITH h AS (SELECT DISTINCT split_part(query,'-',2) qa, split_part(target,'-',2) ta
                       FROM read_parquet('{path}') WHERE evalue < {evalue})
            SELECT DISTINCT least(x.i, y.i) * {n} + greatest(x.i, y.i) AS k
            FROM h JOIN acc x ON h.qa = x.acc JOIN acc y ON h.ta = y.acc
            WHERE x.i <> y.i ORDER BY k
            """
        ).fetchnumpy()["k"]
        self.foldseek_keys = np.asarray(keys, dtype=np.int64)

    def set_foldseek(self, a, b):
        a = np.asarray(a, np.int64)
        b = np.asarray(b, np.int64)
        m = (a >= 0) & (b >= 0) & (a != b)
        n = len(self.accessions)
        self.foldseek_keys = np.unique(np.minimum(a[m], b[m]) * n + np.maximum(a[m], b[m]))

    # ---------- queries ----------
    def encode(self, accs) -> np.ndarray:
        return self.accessions.get_indexer(pd.Index(np.asarray(accs, dtype=object).astype(str))).astype(np.int32)

    def _foldseek_hit(self, a, b):
        n = len(self.accessions)
        k = np.minimum(a, b).astype(np.int64) * n + np.maximum(a, b)
        pos = np.searchsorted(self.foldseek_keys, k)
        pos = np.minimum(pos, len(self.foldseek_keys) - 1)
        return (self.foldseek_keys[pos] == k) if len(self.foldseek_keys) else np.zeros(len(a), bool)

    def pair_flags(self, a, b, cath_sf_a=None, cath_sf_b=None, cath_topo_a=None, cath_topo_b=None,
                   ecod_x_a=None, ecod_x_b=None, chunk=4_000_000) -> dict:
        a = np.asarray(a)
        b = np.asarray(b)
        if a.dtype.kind in "OUS":
            a, b = self.encode(a), self.encode(b)
        a = a.astype(np.int64)
        b = b.astype(np.int64)
        n = len(a)
        valid = (a >= 0) & (b >= 0)
        out = {k: np.zeros(n, bool) for k in self.sets}
        if self.foldseek_keys is not None:
            out["foldseek_hit"] = np.zeros(n, bool)
        pfam = self.sets.get("shared_pfam_clan")
        if pfam is not None:
            out["both_pfam"] = np.zeros(n, bool)
        if self.in_foldseek is not None:
            out["both_in_foldseek"] = np.zeros(n, bool)

        for s in range(0, n, chunk):
            sl = slice(s, min(n, s + chunk))
            v = valid[sl]
            vi = np.nonzero(v)[0] + s
            if len(vi) == 0:
                continue
            ca, cb = a[vi], b[vi]
            for k, csr in self.sets.items():
                out[k][vi] = shared_any(csr, ca, cb)
            if self.foldseek_keys is not None:
                out["foldseek_hit"][vi] = self._foldseek_hit(ca, cb)
            if pfam is not None:
                c = pfam.counts()
                out["both_pfam"][vi] = (c[ca] > 0) & (c[cb] > 0)
            if self.in_foldseek is not None:
                out["both_in_foldseek"][vi] = self.in_foldseek[ca] & self.in_foldseek[cb]

        # site-level labels (one label per site; None/'' = missing)
        if cath_sf_a is not None and cath_sf_b is not None:
            out["shared_cath_sf"] = _site_label_equal(cath_sf_a, cath_sf_b)
            if cath_topo_a is None:
                out["shared_cath_topology"] = _site_label_equal(cath_sf_a, cath_sf_b, transform=cath_topology)
        if cath_topo_a is not None and cath_topo_b is not None:
            out["shared_cath_topology"] = _site_label_equal(cath_topo_a, cath_topo_b)
        if ecod_x_a is not None and ecod_x_b is not None:
            out["shared_ecod_x_site"] = _site_label_equal(ecod_x_a, ecod_x_b)
        return out
