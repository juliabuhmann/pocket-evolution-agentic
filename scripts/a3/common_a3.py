"""Shared loading for A3 (scripts/a3/*). Reuses the A2 site table / GPU fingerprints / classifier wrapper
(scripts/a2/common_a2.py, imported read-only, A2_MODE=fallback = PREREG A.6 fallback classification:
annotation layers + Foldseek-DB membership; no all-vs-all hits) and the A2 tau (results/a2/tau.json).

GPU: physical device A3_GPU (default 3), set before torch import. CPU: torch threads capped at 8.
Status: first attempt.
"""
from __future__ import annotations

import json
import os
import sys
import time

os.environ.setdefault("A2_MODE", "fallback")
os.environ.setdefault("A2_GPU", os.environ.get("A3_GPU", "3"))
os.environ.setdefault("CUDA_VISIBLE_DEVICES", os.environ["A2_GPU"])
os.environ.setdefault("OMP_NUM_THREADS", "8")

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
P = lambda *a: os.path.join(ROOT, *a)  # noqa: E731
sys.path.insert(0, P("scripts", "a3"))
sys.path.insert(0, P("scripts", "a2"))
sys.path.insert(0, P("scripts", "orthology"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import common_a2 as A2  # noqa: E402
import a3lib as L  # noqa: E402

assert A2.MODE == "fallback", A2.MODE
RES = P("results", "a3")
LARGE = P("data", "large", "a3")
LOGS = P("logs", "a3")
for d in (RES, LARGE, LOGS):
    os.makedirs(d, exist_ok=True)
TAU_JSON = P("results", "a2", "tau.json")  # written by scripts/a2/01_null_samples.py (A2 agent)
NULL_SEED0 = P("data", "large", "a2", "fallback", "null_seed0.npz")
SEEDS = [0, 1, 2, 3, 4]  # PREREG
SEED = SEEDS[0]
N_PERM = 1000  # PREREG A.3
N_BOOT = 1000  # PREREG BOOTSTRAP
CLASS_NAMES = A2.CLASS_NAMES
U = CLASS_NAMES.index("unrelated")
NONSPECIFIC_CLASSES = ("other",)  # heterogeneous catch-all bin; excluded from catalogue matches (see A3_summary)
log = A2.log
write_json = A2.write_json


def load_tau():
    t = json.load(open(TAU_JSON))
    assert t["mode"] == "fallback", t["mode"]
    return t


def torch_setup():
    import torch
    torch.set_num_threads(8)
    return torch


class Labels:
    """Per-site ligand-class bitmasks (experimental; inferred-only) aligned with sites.parquet order."""

    def __init__(self):
        lab = pd.read_parquet(P("data", "derived", "site_labels.parquet"),
                              columns=["site_id", "lig_classes_exp", "lig_classes_inf", "has_act_site", "has_mcsa"])
        lig = pd.read_parquet(P("data", "derived", "site_ligands.parquet"))
        self.site_id = lab.site_id.to_numpy()
        classes = sorted(lig.loc[lig.generic == 0, "ligand_class"].unique())
        assert len(classes) <= 62
        self.classes = classes
        self.bit = {c: i for i, c in enumerate(classes)}

        def mask(col):
            m = np.zeros(len(lab), np.int64)
            for i, v in enumerate(lab[col].to_numpy()):
                for c in v:
                    m[i] |= np.int64(1) << self.bit[c]
            return m
        self.exp = mask("lig_classes_exp")
        self.inf = mask("lig_classes_inf")
        self.any = self.exp | self.inf
        self.has_act_site = lab.has_act_site.to_numpy(bool)
        self.has_mcsa = lab.has_mcsa.to_numpy(bool)
        self.nonspecific = np.int64(0)
        for c in NONSPECIFIC_CLASSES:
            if c in self.bit:
                self.nonspecific |= np.int64(1) << self.bit[c]
        self.ligands = lig

    def names(self, m):
        return [c for c in self.classes if (int(m) >> self.bit[c]) & 1]


def burrow_tertiles():
    s = pd.read_parquet(P("data", "derived", "sites.parquet"), columns=["rep_burrow_score"])
    return L.quantile_bins(s.rep_burrow_score.to_numpy(np.float64), L.N_BT)


def unrelated_null_cos():
    z = np.load(NULL_SEED0)
    return np.sort(z["cos"][z["cls"] == U].astype(np.float64))


def null_percentile(sorted_null, x):
    return 100.0 * np.searchsorted(sorted_null, np.asarray(x, np.float64), side="right") / len(sorted_null)
