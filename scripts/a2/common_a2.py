"""Shared loading for A2 (scripts/a2/*): site table, classifier, GPU fingerprints, mode switch.

Mode switch (Foldseek-dependent "unrelated" calls, DESIGN §3 / PREREG A.6 / PI decision 2026-10-28 ~21:45):
  fallback  (default; PRIMARY results -> results/a2/, data/large/a2/fallback/)
            PREREG A.6 fallback: "unrelated" = classifier rule with the annotation layers of
            data/derived/homology_labels.parquet (PANTHER, eggNOG COG, Pfam clan/family, SUPFAM, Gene3D, ECOD H, AFDB
            cluster) + pocket-domain CATH; the "both in the Foldseek all-vs-all" requirement is satisfied by
            membership in the Foldseek DB (data/foldseek/atlas_db_accessions.txt = data/foldseek/db/atlas entries).
            All-vs-all hits are NOT used even if present. Hidden homology among unrelated NN pairs is measured by
            exhaustive pairwise Foldseek on the A.7 sample (05_hidden_homology.py).
  allvsall  (robustness check -> results/a2/allvsall_check/, data/large/a2/allvsall/) additionally uses
            data/foldseek/allvsall_hits.parquet (E < 1e-3 => remote homolog). Requires that file.
  provisional (superseded debugging mode; every pair treated as Foldseek-checked). Because every atlas accession is in
            the Foldseek DB it produced class counts identical to fallback; its outputs were deleted.
Select with env A2_MODE=fallback|allvsall|provisional.

GPU: only the device given by A2_GPU (default 3, per project allocation); set before torch is imported.

Status: first attempt.
"""
from __future__ import annotations

import importlib.util
import json
import os
import sys
import time

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
P = lambda *a: os.path.join(ROOT, *a)  # noqa: E731
os.environ.setdefault("CUDA_VISIBLE_DEVICES", os.environ.get("A2_GPU", "3"))
sys.path.insert(0, P("scripts", "orthology"))
sys.path.insert(0, P("scripts", "a2"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

FOLDSEEK_ALLVSALL = P("data", "foldseek", "allvsall_hits.parquet")
FOLDSEEK_DB_ACCESSIONS = P("data", "foldseek", "atlas_db_accessions.txt")
MODE = os.environ.get("A2_MODE", "fallback")
assert MODE in ("fallback", "allvsall", "provisional"), MODE
RES = {"fallback": P("results", "a2"), "allvsall": P("results", "a2", "allvsall_check"),
       "provisional": P("results", "a2", "provisional")}[MODE]
LARGE = P("data", "large", "a2", MODE)
os.makedirs(RES, exist_ok=True)
os.makedirs(LARGE, exist_ok=True)
BANNER = {"fallback": "PREREG A.6 fallback classification (annotation layers + Foldseek-DB membership; no all-vs-all "
                      "hits); hidden homology via pairwise Foldseek on the A.7 sample",
          "allvsall": "ROBUSTNESS CHECK with Foldseek all-vs-all hits (data/foldseek/allvsall_hits.parquet)",
          "provisional": "PROVISIONAL (superseded) - every pair treated as Foldseek-checked - NOT FOR REPORTING"}[MODE]

from common import prereg_params  # noqa: E402  (scripts/orthology/common.py -> PREREG.md table)

PREREG = prereg_params(P("process", "PREREG.md"))
SEEDS = [0, 1, 2, 3, 4]  # PREREG "Seeds"
SEED_TAU, SEED_PU = SEEDS[0], SEEDS[1]  # PREREG A.2: seed 0 defines tau, seed 1 estimates p_u
NULL_SAMPLE_N = 20_000_000  # PREREG NULL_SAMPLE: >= 20 M random cross-protein site pairs
TAU_PCTS = {"primary": 99.9, "sens_99": 99.0, "sens_99.99": 99.99}  # PREREG TAU_PRIMARY / TAU_SENSITIVITY
N_BOOT = 1000  # PREREG BOOTSTRAP
FAMILY_CAP = 2000  # PREREG A.9
NN_HH_SAMPLE = 20_000  # PREREG A.7: <= 20,000 unrelated NN pairs
VOLUME_QUANTILES = 5  # PREREG A.2 size-adjusted variant: site-volume quintiles
TAU_GRID = np.round(np.linspace(0.50, 1.00, 101), 4)  # curves over tau (absolute cosine grid)

CLASS_NAMES = ["same_protein", "ortholog", "paralog_same_species", "paralog_between_species", "remote_homolog",
               "same_fold_unclear", "unrelated", "undetermined"]


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def write_json(obj, path):
    with open(path, "w") as fo:
        json.dump(obj, fo, indent=2, default=lambda x: x.tolist() if hasattr(x, "tolist") else str(x))


def load_classifier():
    """scripts/orthology/classify.Classifier on the real tables (site table = data/derived/sites.parquet order).
    fallback: HomologyIndex without all-vs-all hits, in_foldseek = Foldseek-DB membership; allvsall: with hits."""
    from classify import CLASS_NAMES as CN, Classifier, load_homology_index
    from orthology import OrthologyIndex
    assert list(CN) == CLASS_NAMES
    if MODE == "allvsall":
        assert os.path.exists(FOLDSEEK_ALLVSALL), "allvsall mode needs " + FOLDSEEK_ALLVSALL
        hx = load_homology_index()
        assert hx.foldseek_keys is not None
    else:
        assert os.path.exists(FOLDSEEK_DB_ACCESSIONS), FOLDSEEK_DB_ACCESSIONS
        hx = load_homology_index(foldseek_hits=None, foldseek_entries=FOLDSEEK_DB_ACCESSIONS)
    d = P("data", "derived")
    O = OrthologyIndex.load(d)
    lab = pd.read_parquet(os.path.join(d, "homology_labels.parquet"))
    sites = pd.read_parquet(os.path.join(d, "sites.parquet"), columns=["site_id", "accession"])
    sd = pd.read_parquet(os.path.join(d, "site_domains.parquet"))
    sites = sites.merge(sd.drop(columns=["accession"]), on="site_id", how="left")
    clf = Classifier(O, lab, sites, None, hx)
    n_in = int(clf.in_foldseek[clf.sites["prot"]].sum())
    log(f"classifier: mode {MODE}; sites whose protein is in the Foldseek DB: {n_in:,}/{len(sites):,}")
    return clf


def classify(clf, a, b, chunk=5_000_000):
    """Classify site pairs (row indices into sites.parquet) in chunks, honouring MODE."""
    out = np.empty(len(a), np.int8)
    for s in range(0, len(a), chunk):
        e = min(len(a), s + chunk)
        kw = {"foldseek_checked": np.ones(e - s, bool)} if MODE == "provisional" else {}
        out[s:e] = clf.classify_sites(a[s:e], b[s:e], **kw)
    return out


class Sites:
    """Per-site arrays aligned with data/derived/sites.parquet row order."""

    def __init__(self, clf=None):
        s = pd.read_parquet(P("data", "derived", "sites.parquet"),
                            columns=["site_id", "accession", "rep_row", "member_rows", "site_volume_A3"])
        d = pd.read_parquet(P("data", "derived", "site_domains.parquet"), columns=["site_id", "pocket_cath"])
        assert (d.site_id.to_numpy() == s.site_id.to_numpy()).all(), "site_domains row order differs"
        self.n = len(s)
        self.site_id = s.site_id.to_numpy()
        self.acc = s.accession.to_numpy()
        self.rep_row = s.rep_row.to_numpy(np.int64)
        self.prot, self.prot_names = pd.factorize(s.accession)
        self.prot = self.prot.astype(np.int64)
        self.logv = np.log(s.site_volume_A3.to_numpy(np.float64))
        qs = np.quantile(self.logv, np.linspace(0, 1, VOLUME_QUANTILES + 1)[1:-1])
        self.vq = np.searchsorted(qs, self.logv, side="right").astype(np.int64)
        # pocket rows -> site
        mr = s.member_rows.to_numpy()
        lens = np.fromiter((len(x) for x in mr), np.int64, len(mr))
        self.row2site = np.full(int(np.concatenate(mr).max()) + 1, -1, np.int64)
        self.row2site[np.concatenate(mr)] = np.repeat(np.arange(self.n), lens)
        # protein -> sites (CSR)
        o = np.argsort(self.prot, kind="stable")
        self.p_order = o
        self.p_ptr = np.r_[0, np.cumsum(np.bincount(self.prot, minlength=len(self.prot_names)))]
        self.n_sites_prot = np.diff(self.p_ptr)
        # bootstrap cluster: pocket-domain CATH superfamily (4-part label), else Ancestra root family (PREREG)
        cath = d.pocket_cath.astype(str)
        is_sf = cath.str.match(r"^\d+\.\d+\.\d+\.\d+$").to_numpy()
        self.cath_sf = np.where(is_sf, cath.to_numpy(), None)
        self.root_family = None
        if clf is not None:
            self.attach_classifier(clf)

    def attach_classifier(self, clf):
        pidx = clf.sites["prot"]
        assert len(pidx) == self.n
        fam = np.where(pidx >= 0, clf.O.family[np.maximum(pidx, 0)], -1 - np.arange(self.n))
        self.root_family = fam
        has_sf = pd.notna(pd.Series(self.cath_sf, dtype=object)).to_numpy()
        lab = np.where(has_sf, ("C" + pd.Series(self.cath_sf, dtype=object).astype(str)).to_numpy(),
                       ("F" + pd.Series(fam).astype(str)).to_numpy())
        self.cluster, self.cluster_names = pd.factorize(lab)
        self.cluster = self.cluster.astype(np.int64)
        self.K = len(self.cluster_names)

    def n_total_cross_protein(self):
        """All unordered cross-protein site pairs: (S^2 - sum n_p^2) / 2 (exact)."""
        S = int(self.n)
        return (S * S - int((self.n_sites_prot.astype(np.int64) ** 2).sum())) // 2

    def site_pairs_of_protein_pairs(self, pa, pb):
        """All site x site pairs for each protein pair (index arrays into the site table) + source pair index."""
        na, nb = self.n_sites_prot[pa], self.n_sites_prot[pb]
        cnt = na * nb
        pair = np.repeat(np.arange(len(pa)), cnt)
        off = np.arange(cnt.sum()) - np.repeat(np.cumsum(cnt) - cnt, cnt)
        ia, ib = off // nb[pair], off % nb[pair]
        sa = self.p_order[self.p_ptr[pa[pair]] + ia]
        sb = self.p_order[self.p_ptr[pb[pair]] + ib]
        return sa, sb, pair


class GPUFingerprints:
    """fp16 fingerprints of every site's representative row on the GPU; fp32 cosine of index pairs."""

    def __init__(self, sites: Sites):
        import torch
        self.torch = torch
        self.dev = torch.device("cuda:0")  # = physical GPU A2_GPU via CUDA_VISIBLE_DEVICES
        fp = np.load(P("data", "large", "fp16.npy"))  # full sequential read (mmap page faults on Lustre are very slow)
        X = torch.from_numpy(np.ascontiguousarray(fp[sites.rep_row])).to(self.dev)
        self.X = X
        # norms in chunks (a full fp32 copy would need ~2.7 GB on a GPU shared with other jobs)
        self.norm = torch.cat([X[i:i + 200_000].float().norm(dim=1) for i in range(0, X.shape[0], 200_000)])

    def cos(self, a, b, chunk=1_000_000):
        t = self.torch
        out = np.empty(len(a), np.float32)
        for s in range(0, len(a), chunk):
            e = min(len(a), s + chunk)
            ia = t.from_numpy(np.asarray(a[s:e], np.int64)).to(self.dev)
            ib = t.from_numpy(np.asarray(b[s:e], np.int64)).to(self.dev)
            d = (self.X[ia].float() * self.X[ib].float()).sum(1) / (self.norm[ia] * self.norm[ib])
            out[s:e] = d.cpu().numpy()
        return out


def random_cross_protein_pairs(sites: Sites, n: int, seed: int):
    """n uniform random unordered cross-protein site pairs (rejection of same-protein draws), seeded."""
    rng = np.random.default_rng(seed)
    A, B, got = [], [], 0
    while got < n:
        k = int((n - got) * 1.01) + 1000
        a = rng.integers(0, sites.n, k); b = rng.integers(0, sites.n, k)
        ok = sites.prot[a] != sites.prot[b]
        A.append(a[ok]); B.append(b[ok]); got += int(ok.sum())
    return np.concatenate(A)[:n], np.concatenate(B)[:n]
