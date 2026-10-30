"""Relationship classifier for site pairs (DESIGN §3; PREREG items 5, 6, 13, 14, 16).

Classes (first match wins), as int8 codes in CLASS_NAMES:
  0 same_protein             same accession
  1 ortholog                 same Ancestra HOG at the LCA level of the two species, different species
  2 paralog_same_species     same Ancestra root family, not ortholog, same species
  3 paralog_between_species  same Ancestra root family, not ortholog, different species
  4 remote_homolog           different family but any HOMOLOGY_LAYERS shared (protein level), same pocket-domain CATH
                             superfamily (site level), or a Foldseek hit E < FOLDSEEK_EVALUE between the two proteins
  5 same_fold_unclear        none of the above but pocket domains share CATH topology (C.A.T) or ECOD X-group, or
                             pocket-domain TM-score >= SAME_FOLD_TM (item 14) where a structural alignment exists
  6 unrelated                none of the above AND both proteins have a UniProt annotation row (item 16) AND both have
                             Pfam or CATH annotation AND both are in the Foldseek all-vs-all, or the pair itself has
                             an exhaustive pairwise Foldseek check (item 6 fallback)
  7 undetermined             everything else, incl. proteins absent from the Ancestra input

Inputs
  hog_table.parquet etc. (build_orthology_tables.py) via orthology.OrthologyIndex
  data/derived/homology_labels.parquet (scripts/homology/build_homology_labels.py; list columns per accession),
  shared-label flags + all-vs-all Foldseek hits via scripts/homology/pairs.HomologyIndex (Classifier.load default)
  a site table (data/derived/sites.parquet or any frame with `accession` and optional pocket-domain columns
  SITE_CATH_COLS / SITE_ECOD_X_COLS; values like '3.40.50.300'; null = multi-domain/none)
  optional pair-level arrays: foldseek_evalue (NaN = no hit reported), foldseek_checked (bool, item 6),
  tm_pocket (pocket-domain TM-score, NaN = no alignment).

Decisions taken here that the design did not spell out (flagged for review, not tuned on any result):
  * protein-level Gene3D superfamily and ECOD H-group sharing count as remote homology (both are homology-level
    classifications, as are PANTHER / Pfam clan / SUPFAM); Pfam families without a clan count as their own clan.
  * proteins missing from the Ancestra input are 'undetermined' (their family membership is unknown).

Vectorisation: site pairs are reduced to unique protein pairs (np.unique on int64 keys), protein-level layers are
evaluated once per protein pair with sparse row products, then broadcast back.

Status: first attempt; behaviour covered only by the toy tests in tests/test_classify.py.
"""
import os

import numpy as np
import pandas as pd
import scipy.sparse as sp

from common import DERIVED, prereg_params
from orthology import (REL_DIFF_FAMILY, REL_MISSING, REL_ORTH, REL_PARA_BETWEEN, REL_PARA_SAME, REL_SAME,
                       OrthologyIndex)

PREREG = prereg_params()
FOLDSEEK_EVALUE = float(PREREG["FOLDSEEK_EVALUE"])  # 1e-3
SAME_FOLD_TM = 0.5  # PREREG Addendum A items 6 and 14: pocket-domain TM-score >= 0.5 => same-fold-unclear

CLASS_NAMES = ["same_protein", "ortholog", "paralog_same_species", "paralog_between_species", "remote_homolog",
               "same_fold_unclear", "unrelated", "undetermined"]
C = {n: np.int8(i) for i, n in enumerate(CLASS_NAMES)}

# protein-level list columns of homology_labels.parquet whose sharing implies homology (DESIGN §3 remote homolog)
HOMOLOGY_LAYERS = ["panther", "eggnog_cog", "pfam_clan_or_fam", "supfam", "gene3d", "ecod_h_good"]
SCALAR_LAYERS = ["afdb_cluster"]  # same AFDB-Foldseek cluster
# columns accepted from the site table (first present wins)
# site_domains.parquet (scripts/sites/04_pocket_domains.py) uses `pocket_cath` with values 'multi/none', 'unlabelled',
# or a TED CATH label at T (3 parts) or H (4 parts) level; only 4-part labels count as superfamilies.
SITE_CATH_COLS = ["pocket_cath", "pocket_cath_sf", "pocket_domain_cath", "cath_superfamily"]
CATH_SF_RE = r"^\d+\.\d+\.\d+\.\d+$"
CATH_T_RE = r"^\d+\.\d+\.\d+"
SITE_ECOD_X_COLS = ["pocket_ecod_x", "pocket_domain_ecod_x"]
# classifier layer name -> HomologyIndex.pair_flags key (scripts/homology/pairs.py)
LAYER_FLAG = {"panther": "shared_panther", "eggnog_cog": "shared_cog", "pfam_clan_or_fam": "shared_pfam_clan",
              "supfam": "shared_supfam", "gene3d": "shared_gene3d", "ecod_h_good": "shared_ecod_h",
              "afdb_cluster": "same_afdb_cluster"}
ALL_LAYERS = HOMOLOGY_LAYERS + SCALAR_LAYERS + ["site_cath_sf", "foldseek", "site_cath_topology",
                                                "site_ecod_x", "tm_pocket"]


def _csr_from_lists(lists, n_rows):
    """Bool CSR [protein, term] from an iterable of term lists (row order = protein index)."""
    lens = np.fromiter((len(x) for x in lists), dtype=np.int64, count=n_rows)
    flat = [t for x in lists for t in x]
    codes, _ = pd.factorize(pd.Series(flat, dtype=object)) if flat else (np.zeros(0, np.int64), None)
    indptr = np.r_[0, np.cumsum(lens)]
    ncol = int(codes.max()) + 1 if len(codes) else 1
    return sp.csr_matrix((np.ones(len(codes), np.int8), codes, indptr), shape=(n_rows, ncol))


def shares_any(M: sp.csr_matrix, a: np.ndarray, b: np.ndarray, chunk: int = 2_000_000) -> np.ndarray:
    """For each protein pair, True if rows a and b of the bool CSR share >= 1 column."""
    out = np.zeros(len(a), bool)
    for s in range(0, len(a), chunk):
        x = M[a[s:s + chunk]]
        y = M[b[s:s + chunk]]
        out[s:s + chunk] = np.asarray(x.multiply(y).getnnz(axis=1) > 0).ravel()
    return out


def _cath_topology(sf):
    """'3.40.50.300' -> '3.40.50' (C.A.T); None stays None."""
    if not isinstance(sf, str) or not sf:
        return None
    parts = sf.split(".")
    return ".".join(parts[:3]) if len(parts) >= 3 else None


class Classifier:
    def __init__(self, orth: OrthologyIndex, labels: pd.DataFrame, sites: pd.DataFrame | None = None,
                 in_foldseek=None, hx=None):
        """orth: OrthologyIndex; labels: homology_labels frame (accession + list columns + has_uniprot_annot);
        sites: frame with `accession` (+ optional pocket-domain columns); in_foldseek: accessions (iterable) or
        bool array over orth.acc marking proteins included in the Foldseek all-vs-all (None = take it from hx, else
        none known); hx: optional scripts/homology/pairs.HomologyIndex (label sharing + Foldseek hits)."""
        self.O = orth
        self.hx = hx
        self.o2h = hx.accessions.get_indexer(pd.Index(orth.acc)).astype(np.int64) if hx is not None else None
        n = len(orth.acc)
        lab = labels.set_index("accession").reindex(pd.Index(orth.acc))
        present = lab.index.isin(labels.accession)
        self.has_annot = np.asarray(lab.get("has_uniprot_annot", pd.Series(present, index=lab.index))
                                    .fillna(False).astype(bool)) & present
        empty = lambda v: v if isinstance(v, (list, tuple, np.ndarray)) else []  # noqa: E731
        self.M = {}
        for c in HOMOLOGY_LAYERS:
            if c in lab.columns:
                self.M[c] = _csr_from_lists([list(empty(v)) for v in lab[c].to_numpy()], n)
        self.scalar = {}
        for c in SCALAR_LAYERS:
            if c not in lab.columns:
                continue
            v = lab[c].to_numpy()
            if any(isinstance(x, (list, tuple, np.ndarray)) for x in v[:1000]):  # list-valued (several reps)
                self.M[c] = _csr_from_lists([list(empty(x)) for x in v], n)
            else:
                codes, _ = pd.factorize(lab[c])  # -1 for null
                self.scalar[c] = codes.astype(np.int64)
        nonempty = lambda c: (np.diff(self.M[c].indptr) > 0) if c in self.M else np.zeros(n, bool)  # noqa: E731
        self.has_pfam_or_cath = nonempty("pfam_clan_or_fam") | nonempty("gene3d")
        if "has_ted_cath" in lab.columns:
            self.has_pfam_or_cath |= lab["has_ted_cath"].fillna(False).to_numpy(bool)
        if in_foldseek is None and hx is not None and hx.in_foldseek is not None:
            self.in_foldseek = np.where(self.o2h >= 0, hx.in_foldseek[np.maximum(self.o2h, 0)], False)
        elif in_foldseek is None:
            self.in_foldseek = (lab["in_foldseek_allvsall"].fillna(False).to_numpy(bool)
                                if "in_foldseek_allvsall" in lab.columns else np.zeros(n, bool))
        elif isinstance(in_foldseek, np.ndarray) and in_foldseek.dtype == bool:
            self.in_foldseek = in_foldseek
        else:
            self.in_foldseek = orth.acc_index.isin(pd.Index(list(in_foldseek)))
        self.sites = None
        if sites is not None:
            self.set_sites(sites)

    @classmethod
    def load(cls, derived: str = DERIVED, sites_path: str | None = None, in_foldseek=None, use_pairs_module=True):
        """Load real tables. With use_pairs_module, label sharing + Foldseek hits come from
        scripts/homology/pairs.HomologyIndex.from_files() (owned by the homology pipeline)."""
        O = OrthologyIndex.load(derived)
        lab = pd.read_parquet(os.path.join(derived, "homology_labels.parquet"))
        hx = load_homology_index() if use_pairs_module else None
        sites = None
        sp_ = sites_path or os.path.join(derived, "sites.parquet")
        if os.path.exists(sp_):
            sites = pd.read_parquet(sp_, columns=["site_id", "accession"])
            sd = os.path.join(derived, "site_domains.parquet")
            if os.path.exists(sd):
                d = pd.read_parquet(sd)
                sites = sites.merge(d.drop(columns=["accession"]), on="site_id", how="left")
        return cls(O, lab, sites, in_foldseek, hx)

    def set_sites(self, sites: pd.DataFrame):
        """Index a site table: protein index, CATH superfamily / topology codes, ECOD X code per site (-1 = none)."""
        s = {}
        s["prot"] = self.O.index_of(sites.accession.astype(str))
        s["acc_missing_from_ancestra"] = s["prot"] < 0
        cath = next((sites[c] for c in SITE_CATH_COLS if c in sites.columns), None)
        if cath is not None:
            cath = cath.astype(object).where(cath.notna(), None)
            txt = cath.astype(str)
            sf = cath.where(txt.str.match(CATH_SF_RE), None)
            top = cath.where(txt.str.match(CATH_T_RE), None).map(_cath_topology)
            s["cath_sf"] = pd.factorize(sf)[0].astype(np.int64)
            s["cath_top"] = pd.factorize(top)[0].astype(np.int64)
            # proteins with any CATH-labelled pocket domain count as "CATH-annotated" for the unrelated rule
            prot_cath = s["prot"][(s["cath_top"] >= 0) & (s["prot"] >= 0)]
            self.has_pfam_or_cath[prot_cath] = True
        ex = next((sites[c] for c in SITE_ECOD_X_COLS if c in sites.columns), None)
        if ex is not None:
            s["ecod_x"] = pd.factorize(ex.where(ex.notna() & (ex.astype(str) != ""), None))[0].astype(np.int64)
        self.sites = s

    # ---------------------------------------------------------------- protein level
    def protein_level(self, pa_, pb_, hide_layers=()):
        """Per protein pair: (rel code, shared-homology-layer bool, Foldseek-hit bool, unrelated-eligible bool,
        both-in-Foldseek bool). Label sharing / Foldseek come from scripts/homology/pairs.HomologyIndex when the
        classifier was given one (self.hx), else from the classifier's own CSR copies of homology_labels."""
        rel = self.O.relation(pa_, pb_)
        ok = (pa_ >= 0) & (pb_ >= 0)
        a, b = np.where(ok, pa_, 0), np.where(ok, pb_, 0)
        hom = np.zeros(len(a), bool)
        fs_hit = np.zeros(len(a), bool)
        need = ok & (rel == REL_DIFF_FAMILY)
        ia, ib = a[need], b[need]
        h = np.zeros(len(ia), bool)
        if self.hx is not None:
            flags = self.hx.pair_flags(self.o2h[ia], self.o2h[ib])
            for layer, flag in LAYER_FLAG.items():
                if layer not in hide_layers and flag in flags:
                    h |= flags[flag]
            if "foldseek_hit" in flags:
                fs_hit[need] = flags["foldseek_hit"]
        else:
            for c, M in self.M.items():
                if c in hide_layers:
                    continue
                todo = ~h
                if todo.any():
                    h[todo] |= shares_any(M, ia[todo], ib[todo])
            for c, codes in self.scalar.items():
                if c in hide_layers:
                    continue
                h |= (codes[ia] >= 0) & (codes[ia] == codes[ib])
        hom[need] = h
        elig = ok & self.has_annot[a] & self.has_annot[b] & self.has_pfam_or_cath[a] & self.has_pfam_or_cath[b]
        return rel, hom, fs_hit, elig, self.in_foldseek[a] & self.in_foldseek[b] & ok

    # ---------------------------------------------------------------- main entry points
    def classify_sites(self, site_a, site_b, foldseek_evalue=None, foldseek_checked=None, tm_pocket=None,
                       hide_layers=()):
        """Classify site pairs given row indices into the site table passed to set_sites()."""
        assert self.sites is not None, "call set_sites() first"
        site_a = np.asarray(site_a, np.int64); site_b = np.asarray(site_b, np.int64)
        S = self.sites
        site_feats = {}
        if "cath_sf" in S and "site_cath_sf" not in hide_layers:
            x, y = S["cath_sf"][site_a], S["cath_sf"][site_b]
            site_feats["same_sf"] = (x >= 0) & (x == y)
        if "cath_top" in S and "site_cath_topology" not in hide_layers:
            x, y = S["cath_top"][site_a], S["cath_top"][site_b]
            site_feats["same_top"] = (x >= 0) & (x == y)
        if "ecod_x" in S and "site_ecod_x" not in hide_layers:
            x, y = S["ecod_x"][site_a], S["ecod_x"][site_b]
            site_feats["same_x"] = (x >= 0) & (x == y)
        return self._classify(S["prot"][site_a], S["prot"][site_b], site_feats, foldseek_evalue,
                              foldseek_checked, tm_pocket, hide_layers)

    def classify_proteins(self, acc_a, acc_b, **kw):
        """Protein-pair classification (no site-level pocket-domain evidence). acc_* are accessions."""
        return self._classify(self.O.index_of(acc_a), self.O.index_of(acc_b), {}, **kw)

    def _classify(self, pa_, pb_, site_feats, foldseek_evalue=None, foldseek_checked=None, tm_pocket=None,
                  hide_layers=()):
        pa_ = np.asarray(pa_, np.int64); pb_ = np.asarray(pb_, np.int64)
        n = len(pa_)
        N = len(self.O.acc) + 1
        # unique protein pairs (unordered); missing (-1) shifted to 0..N-1 range with +1
        lo, hi = np.minimum(pa_, pb_) + 1, np.maximum(pa_, pb_) + 1
        ukey, inv = np.unique(lo * N + hi, return_inverse=True)
        ua, ub = ukey // N - 1, ukey % N - 1
        rel_u, hom_u, fsh_u, elig_u, infs_u = self.protein_level(ua, ub, hide_layers)
        rel, hom, fsh, elig, infs = rel_u[inv], hom_u[inv], fsh_u[inv], elig_u[inv], infs_u[inv]

        out = np.full(n, C["undetermined"], np.int8)
        known = rel != REL_MISSING
        # remote homology evidence
        remote = hom.copy()
        if "same_sf" in site_feats:
            remote |= site_feats["same_sf"]
        if "foldseek" not in hide_layers:
            remote |= fsh  # all-vs-all hits held by the HomologyIndex (E < FOLDSEEK_EVALUE applied there)
        if foldseek_evalue is not None and "foldseek" not in hide_layers:
            fe = np.asarray(foldseek_evalue, float)
            remote |= np.nan_to_num(fe, nan=np.inf) < FOLDSEEK_EVALUE
        fold = np.zeros(n, bool)
        if "same_top" in site_feats:
            fold |= site_feats["same_top"]
        if "same_x" in site_feats:
            fold |= site_feats["same_x"]
        if tm_pocket is not None and "tm_pocket" not in hide_layers:
            fold |= np.nan_to_num(np.asarray(tm_pocket, float), nan=-1.0) >= SAME_FOLD_TM
        fs_ok = infs.copy()
        if foldseek_checked is not None:
            fs_ok |= np.asarray(foldseek_checked, bool)

        diff = known & (rel == REL_DIFF_FAMILY)
        out[diff & elig & fs_ok] = C["unrelated"]
        out[diff & fold] = C["same_fold_unclear"]
        out[diff & remote] = C["remote_homolog"]
        out[known & (rel == REL_PARA_BETWEEN)] = C["paralog_between_species"]
        out[known & (rel == REL_PARA_SAME)] = C["paralog_same_species"]
        out[known & (rel == REL_ORTH)] = C["ortholog"]
        out[(pa_ == pb_) & (pa_ >= 0)] = C["same_protein"]
        return out

    # ---------------------------------------------------------------- item 5
    def remote_site_equivalent(self, site_a, site_b, mapped_jaccard=None, site_equiv_jaccard=None):
        """PREREG item 5: same pocket-domain CATH superfamily, or Jaccard >= SITE_EQUIV_JACCARD after mapping
        through the Foldseek alignment (mapped_jaccard; NaN = no alignment). Returns bool array."""
        thr = PREREG["SITE_EQUIV_JACCARD"] if site_equiv_jaccard is None else site_equiv_jaccard
        site_a = np.asarray(site_a, np.int64); site_b = np.asarray(site_b, np.int64)
        out = np.zeros(len(site_a), bool)
        if "cath_sf" in self.sites:
            x, y = self.sites["cath_sf"][site_a], self.sites["cath_sf"][site_b]
            out |= (x >= 0) & (x == y)
        if mapped_jaccard is not None:
            out |= np.nan_to_num(np.asarray(mapped_jaccard, float), nan=-1.0) >= thr
        return out


def load_homology_index(**kw):
    """scripts/homology/pairs.HomologyIndex.from_files (imported by path; that module is owned by the homology
    pipeline and not edited here)."""
    import importlib.util
    from common import P
    spec = importlib.util.spec_from_file_location("homology_pairs", P("scripts", "homology", "pairs.py"))
    mod = importlib.util.module_from_spec(spec)
    import sys
    sys.modules["homology_pairs"] = mod  # dataclasses need the module registered
    spec.loader.exec_module(mod)
    return mod.HomologyIndex.from_files(**kw)


def names(codes: np.ndarray) -> np.ndarray:
    return np.asarray(CLASS_NAMES, dtype=object)[codes]


# ---------------------------------------------------------------------------------------------------------
# PREREG item 13: trap QC
# ---------------------------------------------------------------------------------------------------------
# Known-homolog trap pairs named in PREREG item 13, as Pfam clans (Pfam-A.clans.tsv; names checked at runtime):
TRAP_CLAN_PAIRS = [("CL0016", "PKinase", "CL0179", "ATP-grasp"),
                   ("CL0144", "Periplas_BP", "CL0177", "PBP")]
TRAP_MAX_PAIRS = 20_000  # per trap set, seed-0 uniform subsample (cap mirrors PREREG item 7's sample size)


def trap_pairs(clf: Classifier, labels: pd.DataFrame, clans_tsv: str, seed: int = 0,
               max_pairs: int = TRAP_MAX_PAIRS) -> pd.DataFrame:
    """Protein pairs for the trap QC: (clan X member, clan Y member) for TRAP_CLAN_PAIRS, plus protein pairs that
    share a PANTHER family but lie in different Ancestra root families. Returns acc_a, acc_b, trap_set, hide."""
    clans = pd.read_csv(clans_tsv, sep="\t", header=None, usecols=[0, 1, 2], names=["fam", "clan", "clan_name"])
    rng = np.random.default_rng(seed)
    out = []
    lab = labels[["accession", "pfam"]].copy()
    fam2clan = dict(zip(clans.fam, clans.clan))
    lab["clans"] = lab.pfam.map(lambda fs: {fam2clan.get(f) for f in fs} - {None})
    for cx, nx, cy, ny in TRAP_CLAN_PAIRS:
        got = dict(zip(clans.clan, clans.clan_name))
        assert got.get(cx) == nx and got.get(cy) == ny, f"clan ids changed: {cx}/{cy}"
        X = lab.accession[lab.clans.map(lambda s: cx in s and cy not in s)].to_numpy()
        Y = lab.accession[lab.clans.map(lambda s: cy in s and cx not in s)].to_numpy()
        if len(X) == 0 or len(Y) == 0:
            continue
        k = min(max_pairs, len(X) * len(Y))
        i, j = rng.integers(0, len(X), k), rng.integers(0, len(Y), k)
        out.append(pd.DataFrame({"acc_a": X[i], "acc_b": Y[j], "trap_set": f"{nx}_vs_{ny}", "hide": "pfam_clan"}))
    # PANTHER-shared, different root family
    pan = labels[["accession", "panther"]].explode("panther").dropna()
    pan = pan[pan.accession.isin(clf.O.acc_index)]
    pan["fam"] = clf.O.family[clf.O.index_of(pan.accession)]
    grp = pan.groupby("panther")
    cand_a, cand_b = [], []
    for _, g in grp:
        if g.fam.nunique() < 2:
            continue
        acc, fam = g.accession.to_numpy(), g.fam.to_numpy()
        i = rng.integers(0, len(acc), 8); j = rng.integers(0, len(acc), 8)
        ok = fam[i] != fam[j]
        cand_a.extend(acc[i[ok]]); cand_b.extend(acc[j[ok]])
    if cand_a:
        sel = rng.permutation(len(cand_a))[:max_pairs]
        out.append(pd.DataFrame({"acc_a": np.array(cand_a)[sel], "acc_b": np.array(cand_b)[sel],
                                 "trap_set": "panther_shared", "hide": "panther"}))
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame(columns=["acc_a", "acc_b", "trap_set", "hide"])


def trap_qc(clf: Classifier, traps: pd.DataFrame, assume_foldseek_checked: bool = False, **kw) -> pd.DataFrame:
    """Fraction of trap pairs called 'unrelated' with all layers, and with the trap's defining layer hidden
    (Pfam clans: pfam_clan_or_fam; PANTHER: panther). Fixed QC number; the rule is not tuned on it."""
    rows = []
    hide_map = {"pfam_clan": ("pfam_clan_or_fam",), "panther": ("panther",)}
    for (ts, hide), g in traps.groupby(["trap_set", "hide"]):
        for label, hl in (("all_layers", ()), (f"hide_{hide}", hide_map[hide])):
            if assume_foldseek_checked:  # upper bound: every pair treated as Foldseek-checked with no hit
                kw = dict(kw, foldseek_checked=np.ones(len(g), bool))
            c = clf.classify_proteins(g.acc_a.to_numpy(), g.acc_b.to_numpy(), hide_layers=hl, **kw)
            vc = pd.Series(names(c)).value_counts()
            rows.append(dict(trap_set=ts, condition=label, foldseek_assumed_checked=assume_foldseek_checked, n=len(g),
                             frac_unrelated=float((c == C["unrelated"]).mean()),
                             **{f"n_{k}": int(vc.get(k, 0)) for k in CLASS_NAMES}))
    return pd.DataFrame(rows)


def main():
    import argparse
    from common import P
    ap = argparse.ArgumentParser(description="Trap QC (PREREG item 13) on the real tables.")
    ap.add_argument("--trap-qc", action="store_true")
    ap.add_argument("--derived", default=DERIVED)
    ap.add_argument("--out", default=P("results", "orthology", "trap_qc.tsv"))
    a = ap.parse_args()
    if not a.trap_qc:
        ap.print_help()
        return
    clf = Classifier.load(a.derived)
    lab = pd.read_parquet(os.path.join(a.derived, "homology_labels.parquet"), columns=["accession", "pfam", "panther"])
    traps = trap_pairs(clf, lab, P("data", "raw", "pfam", "Pfam-A.clans.tsv.gz"))
    # Foldseek evidence enters only via the HomologyIndex all-vs-all hits; if those are absent the leakage is an
    # upper bound (and pairs outside the all-vs-all are 'undetermined', not 'unrelated').
    q = pd.concat([trap_qc(clf, traps), trap_qc(clf, traps, assume_foldseek_checked=True)], ignore_index=True)
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    q.to_csv(a.out, sep="\t", index=False)
    print(q.to_string(index=False))


if __name__ == "__main__":
    main()
