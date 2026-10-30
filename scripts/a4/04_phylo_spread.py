"""A4 (d): phylogenetic spread of each side's site.

For the representative site of each side: every Ancestra ortholog (data/derived/ortholog_pairs.parquet, all split
ranks, no MAX_ORTH cap unlike A3 step 5) is tested with the A1 site-equivalence rule (scripts/a1/a1_core: global
BLOSUM62 alignment, mapped lining residues, best Jaccard with any partner site >= SITE_EQUIV_JACCARD). Reported: number
of the atlas species with >= 1 ortholog, with >= 1 site-equivalent ortholog, and the deepest split rank with an
equivalent site. A3 independent-origin result (results/a3/independent_origin_sites.tsv) is attached for reference.
Output: results/a4/<case>/phylo_spread.json, phylo_orthologs.tsv. Status: first attempt, not independently verified.
"""
import json
import os
import sys
from multiprocessing import Pool

import numpy as np
import pandas as pd

from common_a4 import CASES, N_CPU, P, case_dir, case_row, site_residues, sites

sys.path.insert(0, P("scripts", "a1"))
from a1_core import SITE_EQUIV_JACCARD, align, aln_to_map, best_match, map_site  # noqa: E402
from run_a1 import FASTA_DIR, read_fasta_dir  # noqa: E402

RANK_ORDER = ["genus", "family", "order", "class", "phylum", "kingdom", "domain"]  # split_rank values, shallow->deep
G = {}


def work(t):
    acc, res, pacc = t
    m_ab, _, nid = aln_to_map(*align(G["seq"][acc], G["seq"][pacc]))
    j, _ = best_match(map_site(res, m_ab), G["site_of"].get(pacc, []))
    return j


def main(cases):
    op = pd.read_parquet(P("data", "derived", "ortholog_pairs.parquet"),
                         columns=["acc_a", "acc_b", "species_a", "species_b", "split_rank", "orth_type", "pident"])
    nspecies = pd.read_csv(P("data", "derived", "proteomes.tsv"), sep="\t").shape[0]
    io = pd.read_csv(P("results", "a3", "independent_origin_sites.tsv"), sep="\t").set_index("accession")
    st = sites()
    for case in cases:
        r = case_row(case)
        out = dict(case=case, n_atlas_species=nspecies, event_n_site_pairs=int(r.n_site_pairs),
                   event_n_proteins=int(r.n_proteins), event_n_species=int(r.n_species))
        rows = []
        for side in "ab":
            acc, site = r[f"rep_acc_{side}"], r[f"rep_site_{side}"]
            res = site_residues(site)
            a = op[op.acc_a == acc].rename(columns={"acc_b": "partner", "species_b": "species"})
            b = op[op.acc_b == acc].rename(columns={"acc_a": "partner", "species_a": "species"})
            part = pd.concat([a[["partner", "species", "split_rank", "orth_type", "pident"]],
                              b[["partner", "species", "split_rank", "orth_type", "pident"]]]).drop_duplicates("partner")
            need = {acc} | set(part.partner)
            G["seq"] = read_fasta_dir(FASTA_DIR, need)
            sub = st[st.accession.isin(need)]
            G["site_of"] = {k: [np.unique(np.asarray(x, np.int64)) for x in g.residues] for k, g in sub.groupby("accession")}
            part = part[part.partner.isin(G["seq"])]
            with Pool(N_CPU) as pool:
                part["jaccard"] = pool.map(work, [(acc, res, p) for p in part.partner], chunksize=4)
            part["equivalent"] = part.jaccard >= SITE_EQUIV_JACCARD
            part["side"], part["query"] = side, acc
            rows.append(part)
            eq = part[part.equivalent]
            deep = [k for k in RANK_ORDER if k in set(eq.split_rank)]
            iod = io.loc[acc].to_dict() if acc in io.index else None
            if isinstance(iod, dict) is False and iod is not None:
                iod = None
            out[f"side_{side}"] = dict(
                acc=acc, site=site, n_orthologs=len(part), n_species_with_ortholog=int(part.species.nunique()),
                n_species_site_equivalent=int(eq.species.nunique()),
                frac_orthologs_equivalent=float(part.equivalent.mean()) if len(part) else None,
                deepest_equivalent_split=deep[-1] if deep else None,
                equivalent_by_split=eq.groupby("split_rank").species.nunique().to_dict(),
                orthologs_by_split=part.groupby("split_rank").species.nunique().to_dict(),
                a3_independent_origin=iod)
            print(case, side, acc, out[f"side_{side}"]["n_species_with_ortholog"],
                  out[f"side_{side}"]["n_species_site_equivalent"], out[f"side_{side}"]["deepest_equivalent_split"])
        pd.concat(rows).to_csv(os.path.join(case_dir(case), "phylo_orthologs.tsv"), sep="\t", index=False)
        json.dump(out, open(os.path.join(case_dir(case), "phylo_spread.json"), "w"), indent=1, default=str)


if __name__ == "__main__":
    main(sys.argv[1:] or list(CASES))
