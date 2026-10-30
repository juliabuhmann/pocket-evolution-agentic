#!/usr/bin/env python
"""Merge atlas pockets into sites (DESIGN §2.1).

Status: first attempt; merging logic tested on toy data (tests/test_sites.py), full output audited by
tests/audit_joins.py and tests/audit_residue_letters.py.

Per accession: lining residues are converted to UniProt numbering (fragment offsets from
data/derived/fragment_offsets.tsv; fragment 1 of single-fragment models has offset 0, POCKETOME.md §3), then pockets
whose lining-residue Jaccard >= SITE_MERGE_JACCARD (PREREG.md) are merged by single linkage (connected components), across
fragments too. Representative = member with the highest burrow_score (its fingerprint row is the site fingerprint).

Output data/derived/sites.parquet, one row per site:
  site_id, accession, taxid, n_members, member_rows (list, rows of fp16.npy / pocket_meta), rep_row, rep_pocket_id,
  rep_burrow_score, residues (sorted UniProt positions, union over members), n_res, site_volume_A3 (rep),
  volume_A3_rep, plddt_mean (rep), plddt_mean_members, fragments (list), n_fragments
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
from common import DERIVED, POCKET_META, parse_residues, prereg_params  # noqa: E402

SITE_MERGE_JACCARD = prereg_params()["SITE_MERGE_JACCARD"]


def jaccard(a: frozenset, b: frozenset) -> float:
    return len(a & b) / len(a | b) if (a or b) else 0.0


def merge_components(res_sets: list, thr: float) -> list[int]:
    """Single-linkage components of the graph 'Jaccard >= thr'. Returns a component label per input set."""
    n = len(res_sets)
    parent = list(range(n))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i in range(n):
        for j in range(i + 1, n):
            if not res_sets[i] or not res_sets[j] or len(res_sets[i] & res_sets[j]) == 0:
                continue
            if jaccard(res_sets[i], res_sets[j]) >= thr:
                parent[find(i)] = find(j)
    roots = [find(i) for i in range(n)]
    relabel = {r: k for k, r in enumerate(dict.fromkeys(roots))}
    return [relabel[r] for r in roots]


def to_uniprot(residues: str, offset: int) -> frozenset:
    chains = set()
    pos = []
    for ch, num in parse_residues(residues):
        chains.add(ch)
        pos.append(num + offset)
    if len(chains) > 1:
        raise ValueError(f"multi-chain pocket: {residues}")
    return frozenset(pos)


def build_sites(meta: pd.DataFrame, offsets: dict, thr: float) -> pd.DataFrame:
    """meta must carry a 'row' column (row index into fp16.npy). offsets: {(accession, fragment): offset}."""
    meta = meta.sort_values(["accession", "burrow_score"], ascending=[True, False], kind="stable")
    out = []
    for acc, g in meta.groupby("accession", sort=False):
        frs = g.fragment.to_numpy()
        if (frs > 1).any() and not all((acc, int(f)) in offsets for f in set(frs)):
            raise KeyError(f"{acc}: missing fragment offset")
        sets = [to_uniprot(r, offsets.get((acc, int(f)), 0)) for r, f in zip(g.residues, frs)]
        lab = np.asarray(merge_components(sets, thr))
        rows = g.row.to_numpy()
        for k in np.unique(lab):
            idx = np.flatnonzero(lab == k)  # g is sorted by burrow_score desc -> idx[0] is the representative
            rep = idx[0]
            res = sorted(set().union(*[sets[i] for i in idx]))
            out.append({"accession": acc, "taxid": int(g.taxid.iat[rep]), "n_members": len(idx),
                        "member_rows": rows[idx].tolist(), "rep_row": int(rows[rep]),
                        "rep_pocket_id": g.pocket_id.iat[rep], "rep_burrow_score": float(g.burrow_score.iat[rep]),
                        "residues": res, "n_res": len(res), "site_volume_A3": float(g.site_volume_A3.iat[rep]),
                        "volume_A3_rep": float(g.volume_A3.iat[rep]), "plddt_mean": float(g.plddt_mean.iat[rep]),
                        "plddt_mean_members": float(g.plddt_mean.iloc[idx].mean()),
                        "fragments": sorted(set(int(f) for f in frs[idx])), })
    s = pd.DataFrame(out)
    s["n_fragments"] = s.fragments.map(len)
    # site ids: per accession, ordered by representative burrow_score (desc)
    s = s.sort_values(["accession", "rep_burrow_score"], ascending=[True, False], kind="stable").reset_index(drop=True)
    s.insert(0, "site_id", s.accession + "_S" + (s.groupby("accession").cumcount() + 1).astype(str))
    return s


def main():
    cols = ["pocket_id", "accession", "fragment", "taxid", "burrow_score", "volume_A3", "site_volume_A3",
            "plddt_mean", "residues"]
    meta = pd.read_parquet(POCKET_META, columns=cols)
    meta["row"] = np.arange(len(meta), dtype=np.int64)
    off = pd.read_csv(f"{DERIVED}/fragment_offsets.tsv", sep="\t")
    assert off.window_seq_ok.all(), "fragment window check failed; rerun 01_fragment_offsets.py"
    offsets = {(a, int(f)): int(o) for a, f, o in zip(off.accession, off.fragment, off.offset)}
    s = build_sites(meta, offsets, SITE_MERGE_JACCARD)
    s.to_parquet(f"{DERIVED}/sites.parquet", index=False)
    print(f"SITE_MERGE_JACCARD={SITE_MERGE_JACCARD}: {len(meta)} pockets -> {len(s)} sites in "
          f"{s.accession.nunique()} proteins; multi-member sites {(s.n_members > 1).sum()}; "
          f"cross-fragment sites {(s.n_fragments > 1).sum()}")


if __name__ == "__main__":
    main()
