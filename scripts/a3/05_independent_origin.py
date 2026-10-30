"""A3 step 5: independent-origin tier (PREREG Addendum A.8) for catalogue pairs.

A site passes if it is site-equivalent (A1 rule: scripts/a1/a1_core - global BLOSUM62 alignment, map lining residues,
best Jaccard with any partner site >= SITE_EQUIV_JACCARD) in >= 1 Ancestra ortholog whose species pair splits at
rank >= phylum level (split_rank in DEEP_SPLIT_RANKS, data/derived/ortholog_pairs.parquet; e.g. human-fly 'phylum',
yeast-Arabidopsis 'kingdom', E. coli-M. tuberculosis 'kingdom'/'domain' as listed in species_pair_lca.tsv).
Up to MAX_ORTH deep orthologs per protein are tried (highest Ancestra bits first; stop at the first equivalent one).
An event (catalogue unit) is in the independent-origin tier if >= 1 of its site pairs has both sides passing.
Outputs: results/a3/independent_origin_sites.tsv, catalogue_events.tsv gets columns io_*.
Status: first attempt; reuses A1 code read-only.
"""
import os
import sys
from multiprocessing import Pool

import numpy as np
import pandas as pd

from common_a3 import LARGE, P, RES, log

sys.path.insert(0, P("scripts", "a1"))
from a1_core import SITE_EQUIV_JACCARD, align, aln_to_map, best_match, map_site  # noqa: E402
from run_a1 import FASTA_DIR, read_fasta_dir  # noqa: E402

DEEP_SPLIT_RANKS = ("phylum", "kingdom", "domain")  # PREREG A.8 "rank >= phylum-level split"
MAX_ORTH = 5   # deep orthologs tried per protein (compute cap)
N_PROC = 8     # CPU budget
G = {}


def work(task):
    srow, acc, res, partners = task
    best = (0.0, None, None)
    tried = 0
    for pacc, rank in partners:
        if pacc not in G["seq"] or pacc not in G["site_of"]:
            continue
        tried += 1
        m_ab, _, _ = aln_to_map(*align(G["seq"][acc], G["seq"][pacc]))
        j, _ = best_match(map_site(res, m_ab), G["site_of"][pacc])
        if j > best[0]:
            best = (j, pacc, rank)
        if j >= SITE_EQUIV_JACCARD:
            break
    return dict(row=srow, accession=acc, n_deep_orthologs=len(partners), n_tried=tried, best_jaccard=best[0],
                best_partner=best[1], best_partner_split=best[2], equivalent_deep=best[0] >= SITE_EQUIV_JACCARD)


def main():
    cat = pd.read_parquet(f"{LARGE}/catalogue_exp.parquet")
    rows = np.unique(np.r_[cat.row_a.to_numpy(), cat.row_b.to_numpy()])
    sites = pd.read_parquet(P("data", "derived", "sites.parquet"), columns=["accession", "residues"])
    accs = set(sites.accession.to_numpy()[rows])
    op = pd.read_parquet(P("data", "derived", "ortholog_pairs.parquet"), columns=["acc_a", "acc_b", "split_rank", "bits"])
    op = op[op.split_rank.isin(DEEP_SPLIT_RANKS) & (op.acc_a.isin(accs) | op.acc_b.isin(accs))]
    both = pd.concat([op.rename(columns={"acc_a": "q", "acc_b": "t"}), op.rename(columns={"acc_b": "q", "acc_a": "t"})])
    both = both[both.q.isin(accs)].sort_values(["q", "bits", "t"], ascending=[True, False, True])
    partners = {q: list(zip(g.t.head(MAX_ORTH), g.split_rank.head(MAX_ORTH))) for q, g in both.groupby("q")}
    need = accs | set(both.t)
    sub = sites[sites.accession.isin(need)]
    G["site_of"] = {a: [np.unique(np.asarray(r, np.int64)) for r in g.residues] for a, g in sub.groupby("accession")}
    G["seq"] = read_fasta_dir(FASTA_DIR, need)
    log("catalogue sites", len(rows), "proteins", len(accs), "with deep orthologs", len(partners))
    tasks = [(int(r), sites.accession.iat[r], np.unique(np.asarray(sites.residues.iat[r], np.int64)),
              partners.get(sites.accession.iat[r], [])) for r in rows]
    with Pool(N_PROC) as pool:
        out = pd.DataFrame(pool.map(work, tasks, chunksize=8))
    out.to_csv(f"{RES}/independent_origin_sites.tsv", sep="\t", index=False)
    log("sites equivalent in a deep ortholog", int(out.equivalent_deep.sum()), "/", len(out),
        "no deep ortholog", int((out.n_deep_orthologs == 0).sum()))
    eq = out.set_index("row").equivalent_deep
    has = out.set_index("row").n_tried > 0
    cat["io_a"] = eq.reindex(cat.row_a).to_numpy(); cat["io_b"] = eq.reindex(cat.row_b).to_numpy()
    cat["io_both"] = cat.io_a & cat.io_b
    cat["io_testable"] = has.reindex(cat.row_a).to_numpy() & has.reindex(cat.row_b).to_numpy()
    cat.to_parquet(f"{LARGE}/catalogue_exp_io.parquet", index=False)
    ev = pd.read_csv(f"{RES}/catalogue_events.tsv", sep="\t")
    g = cat.groupby("event").agg(io_tier=("io_both", "any"), io_testable_pairs=("io_testable", "sum"),
                                 io_pairs=("io_both", "sum"))
    ev = ev.drop(columns=[c for c in ev.columns if c.startswith("io_")]).merge(g, how="left", left_on="event",
                                                                              right_index=True)
    ev.loc[ev.label_tier != "experimental", "io_tier"] = np.nan  # not run for the secondary list
    ev.to_csv(f"{RES}/catalogue_events.tsv", sep="\t", index=False)
    e = ev[ev.label_tier == "experimental"]
    log("events in IO tier", int(e.io_tier.sum()), "/", len(e), "small-molecule:",
        int(e[~e.macromolecular].io_tier.sum()), "/", int((~e.macromolecular).sum()))


if __name__ == "__main__":
    main()
