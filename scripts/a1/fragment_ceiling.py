"""A1 ceiling (b): pocket re-detection between overlapping AFDB fragments of the same human protein.

Long human proteins are modelled as overlapping fragments (fragment_offsets.tsv: model-local numbering + offset =
UniProt numbering). For adjacent fragments i, i+1 and every pocket of one fragment whose lining residues all lie in
the other fragment's window (excluding WINDOW_EDGE residues at each window end, where modelling context differs
most), we ask whether the other fragment has a pocket with residue Jaccard >= SITE_EQUIV_JACCARD. Same sequence,
same numbering, different modelling context -> an upper bound on positional re-detection without any alignment.

Uses pocket-level data (data/large/pocket_meta.parquet), not merged sites (fragment copies were merged into sites
at Jaccard 0.5, which would make this circular).
Output: results/a1/fragment_ceiling.tsv
Status: first attempt; not independently verified.
"""
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from a1_core import SITE_EQUIV_JACCARD, best_match  # noqa: E402

ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
WINDOW_EDGE = 50  # residues trimmed from each end of the partner window (named choice; sensitivity 0 also reported)


def main():
    meta = pd.read_parquet(os.path.join(ROOT, "data", "large", "pocket_meta.parquet"),
                           columns=["accession", "fragment", "residues"])
    fo = pd.read_csv(os.path.join(ROOT, "data", "derived", "fragment_offsets.tsv"), sep="\t")
    fo = fo[fo.window_seq_ok]
    multi = set(fo.accession)
    meta = meta[meta.accession.isin(multi)].copy()
    off = {(a, f): (o, L) for a, f, o, L in zip(fo.accession, fo.fragment, fo.offset, fo.model_len)}
    meta["res"] = [np.unique(np.array([int(t.split(":")[1]) for t in s.split()]) + off[(a, f)][0])
                   for a, f, s in zip(meta.accession, meta.fragment, meta.residues)]
    out = []
    for edge in (WINDOW_EDGE, 0):
        n = hit = 0
        for acc, g in meta.groupby("accession"):
            frs = sorted(g.fragment.unique())
            byf = {f: g[g.fragment == f].res.tolist() for f in frs}
            for f in frs:
                for f2 in (f - 1, f + 1):
                    if (acc, f2) not in off or f2 not in byf:
                        continue
                    o2, L2 = off[(acc, f2)]
                    lo, hi = o2 + 1 + edge, o2 + L2 - edge
                    for r in byf[f]:
                        if r.min() >= lo and r.max() <= hi:
                            j, _ = best_match(r, byf[f2])
                            n += 1
                            hit += j >= SITE_EQUIV_JACCARD
        out.append({"window_edge": edge, "n_pockets": n, "n_redetected": hit, "rate": hit / max(n, 1),
                    "n_proteins": meta.accession.nunique()})
    df = pd.DataFrame(out)
    df.to_csv(os.path.join(ROOT, "results", "a1", "fragment_ceiling.tsv"), sep="\t", index=False)
    print(df.to_string(index=False))


if __name__ == "__main__":
    main()
