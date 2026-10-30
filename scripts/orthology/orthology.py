"""Vectorised protein-pair orthology / paralogy lookups and the PREREG item-9 per-family pair sampler.

Loads data/derived/hog_table.parquet (+ orthology_levels.tsv, species_pair_lca.tsv) built by
build_orthology_tables.py.

    O = OrthologyIndex.load()
    rel = O.relation(idx_a, idx_b)    # int8 codes: see REL_* below; idx = row index into O.acc
    df  = sample_family_pairs(O, cls="paralog_between_species", cap=2000, seed=0)

Ortholog rule (DESIGN §3): A, B in the same Ancestra HOG at the LCA level of their species, different species.
This is checked against Ancestra's flattened pairs in tests/test_tables.py (toy example only so far).

Status: first attempt; only toy-tested.
"""
import os

import numpy as np
import pandas as pd

from common import DERIVED, prereg_params

PREREG = prereg_params()
# PREREG Addendum A item 9: <= 2,000 protein pairs per Ancestra root family per class, seed-0 uniform subsample.
FAMILY_CAP = 2000
SEED_PRIMARY = 0  # PREREG "Seeds": seed 0 for every primary sample

REL_MISSING, REL_SAME, REL_ORTH, REL_PARA_SAME, REL_PARA_BETWEEN, REL_DIFF_FAMILY = -1, 0, 1, 2, 3, 4
REL_NAMES = {REL_MISSING: "missing", REL_SAME: "same_protein", REL_ORTH: "ortholog",
             REL_PARA_SAME: "paralog_same_species", REL_PARA_BETWEEN: "paralog_between_species",
             REL_DIFF_FAMILY: "different_family"}
# Families up to this many possible pairs are enumerated exactly; larger ones are rejection-sampled.
ENUMERATE_MAX_PAIRS = 2_000_000


class OrthologyIndex:
    def __init__(self, hog_table: pd.DataFrame, levels: pd.DataFrame):
        self.acc = hog_table.accession.astype(str).to_numpy()
        self.acc_index = pd.Index(self.acc)
        assert self.acc_index.is_unique
        sp_codes, self.species = pd.factorize(hog_table.species, sort=True)
        self.sp = sp_codes.astype(np.int32)
        self.family = hog_table.root_family.to_numpy(np.int64)
        lv = levels[~levels.is_leaf.astype(bool)].copy()
        self.level_cols = lv.hog_column.tolist()
        self.level_node = lv.node.to_numpy()
        # integer-coded HOG matrix [protein, internal level]; -1 = singleton at that level
        H = np.full((len(hog_table), len(self.level_cols)), -1, dtype=np.int64)
        for k, c in enumerate(self.level_cols):
            codes, _ = pd.factorize(hog_table[c])
            H[:, k] = codes
        self.H = H
        # LCA level column for each species pair (guide-tree LCA)
        self.lca_col = self._species_lca_cols(levels)
        self.taxid = hog_table.taxid.to_numpy()

    def _species_lca_cols(self, levels):
        node2col = {n: k for k, n in enumerate(self.level_node)}
        # LCA of each species pair from species_pair_lca.tsv (guide-tree LCA node)
        S = len(self.species)
        M = np.full((S, S), -1, dtype=np.int64)
        spl = getattr(self, "_spl", None)
        if spl is None:
            return M
        sidx = {s: i for i, s in enumerate(self.species)}
        for r in spl.itertuples():
            if r.species_a in sidx and r.species_b in sidx:
                i, j = sidx[r.species_a], sidx[r.species_b]
                M[i, j] = M[j, i] = node2col[r.lca_node]
        return M

    @classmethod
    def load(cls, derived: str = DERIVED):
        ht = pd.read_parquet(os.path.join(derived, "hog_table.parquet"))
        lv = pd.read_csv(os.path.join(derived, "orthology_levels.tsv"), sep="\t")
        spl = pd.read_csv(os.path.join(derived, "species_pair_lca.tsv"), sep="\t")
        return cls.from_frames(ht, lv, spl)

    @classmethod
    def from_frames(cls, ht, lv, spl):
        obj = cls.__new__(cls)
        obj._spl = spl
        cls.__init__(obj, ht, lv)
        return obj

    def index_of(self, accessions) -> np.ndarray:
        """Row indices for accessions; -1 if not in the Ancestra input."""
        return self.acc_index.get_indexer(pd.Index(accessions))

    def is_ortholog(self, a: np.ndarray, b: np.ndarray) -> np.ndarray:
        a = np.asarray(a, np.int64); b = np.asarray(b, np.int64)
        ok = (a >= 0) & (b >= 0)
        out = np.zeros(len(a), bool)
        aa, bb = a[ok], b[ok]
        sa, sb = self.sp[aa], self.sp[bb]
        diff = sa != sb
        col = self.lca_col[sa, sb]
        ha = self.H[aa, np.maximum(col, 0)]
        hb = self.H[bb, np.maximum(col, 0)]
        out[ok] = diff & (col >= 0) & (ha >= 0) & (ha == hb)
        return out

    def relation(self, a, b) -> np.ndarray:
        """int8 relation code per protein pair (REL_*). -1 when either protein is not in the Ancestra input."""
        a = np.asarray(a, np.int64); b = np.asarray(b, np.int64)
        ok = (a >= 0) & (b >= 0)
        rel = np.full(len(a), REL_MISSING, np.int8)
        aa, bb = np.where(ok, a, 0), np.where(ok, b, 0)
        same = aa == bb
        orth = self.is_ortholog(aa, bb)
        samefam = self.family[aa] == self.family[bb]
        samesp = self.sp[aa] == self.sp[bb]
        r = np.full(len(a), REL_DIFF_FAMILY, np.int8)
        r[samefam & samesp] = REL_PARA_SAME
        r[samefam & ~samesp] = REL_PARA_BETWEEN
        r[orth] = REL_ORTH
        r[same] = REL_SAME
        rel[ok] = r[ok]
        return rel


# ----------------------------------------------------------------------------------------------------
# PREREG item 9 sampler
# ----------------------------------------------------------------------------------------------------
_CLS_CODE = {"ortholog": REL_ORTH, "paralog_same_species": REL_PARA_SAME,
             "paralog_between_species": REL_PARA_BETWEEN}


def _family_members(O: OrthologyIndex):
    order = np.argsort(O.family, kind="stable")
    fam_sorted = O.family[order]
    starts = np.r_[0, np.where(np.diff(fam_sorted) != 0)[0] + 1]
    ends = np.r_[starts[1:], len(order)]
    return order, fam_sorted[starts], starts, ends


def _all_pairs(m: np.ndarray):
    i, j = np.triu_indices(len(m), k=1)
    return m[i], m[j]


def family_class_counts(O: OrthologyIndex, members: np.ndarray) -> dict:
    """Exact number of protein pairs per class inside one root family (enumerates; for testing / small)."""
    a, b = _all_pairs(members)
    rel = O.relation(a, b)
    return {k: int((rel == v).sum()) for k, v in _CLS_CODE.items()}


def sample_family_pairs(O: OrthologyIndex, cls: str, cap: int = FAMILY_CAP, seed: int = SEED_PRIMARY,
                        families=None, min_family_size: int = 2) -> pd.DataFrame:
    """Uniform <= `cap` protein pairs of relationship class `cls` per Ancestra root family (PREREG item 9).

    Returns columns family, idx_a, idx_b, acc_a, acc_b, n_class_in_family, n_sampled, weight
    (weight = n_class_in_family / n_sampled = inverse inclusion probability). Each family uses its own
    generator np.random.default_rng([seed, family]) so results do not depend on family order.
    Families with <= ENUMERATE_MAX_PAIRS possible pairs are enumerated exactly; larger ones are sampled by
    rejection from uniform random pairs, with n_class_in_family estimated from the acceptance rate of
    the draws (flagged `n_is_estimate`) except for paralog_same_species, where it is exact
    (sum_s C(n_s, 2) minus nothing, since same-species pairs are never orthologs)."""
    code = _CLS_CODE[cls]
    order, fams, starts, ends = _family_members(O)
    keep = (ends - starts) >= min_family_size
    if families is not None:
        keep &= np.isin(fams, np.asarray(list(families)))
    out = []
    for f, s, e in zip(fams[keep], starts[keep], ends[keep]):
        m = order[s:e]
        rng = np.random.default_rng([seed, int(f)])
        n = len(m)
        npairs = n * (n - 1) // 2
        if npairs <= ENUMERATE_MAX_PAIRS:
            a, b = _all_pairs(m)
            sel = O.relation(a, b) == code
            a, b = a[sel], b[sel]
            N = len(a)
            if N == 0:
                continue
            if N > cap:
                pick = rng.choice(N, cap, replace=False)
                pick.sort()
                a, b = a[pick], b[pick]
            est = False
        else:
            if code == REL_PARA_SAME:
                cnt = np.bincount(O.sp[m])
                N = int((cnt * (cnt - 1) // 2).sum())
            else:
                N = None
            got_a, got_b, seen = [], [], set()
            draws = acc = 0
            while len(got_a) < cap and draws < 200 * cap:
                k = 4 * cap
                i = rng.integers(0, n, k); j = rng.integers(0, n, k)
                ok = i != j
                i, j = np.minimum(i[ok], j[ok]), np.maximum(i[ok], j[ok])
                rel = O.relation(m[i], m[j])
                draws += len(i)
                hit = rel == code
                acc += int(hit.sum())
                for x, y in zip(i[hit], j[hit]):
                    if (x, y) not in seen and len(got_a) < cap:
                        seen.add((x, y)); got_a.append(m[x]); got_b.append(m[y])
            if not got_a:
                continue
            a, b = np.array(got_a), np.array(got_b)
            if N is None:
                N = int(round(npairs * acc / max(draws, 1)))
            est = code != REL_PARA_SAME
        out.append(pd.DataFrame({"family": f, "idx_a": a, "idx_b": b, "n_class_in_family": max(N, len(a)),
                                 "n_sampled": len(a), "n_is_estimate": est}))
    if not out:
        return pd.DataFrame(columns=["family", "idx_a", "idx_b", "acc_a", "acc_b", "n_class_in_family",
                                     "n_sampled", "n_is_estimate", "weight"])
    df = pd.concat(out, ignore_index=True)
    df["acc_a"] = O.acc[df.idx_a.to_numpy()]
    df["acc_b"] = O.acc[df.idx_b.to_numpy()]
    df["weight"] = df.n_class_in_family / df.n_sampled
    return df
