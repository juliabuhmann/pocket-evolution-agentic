"""A2Y task 1, structural-alignment variant (EXPLORATORY, post hoc). PREREG A.5 names the Foldseek alignment of the
two structures as the residue map for remote-homolog site equivalence; 01_nn_site_equivalence.py used the A1
sequence NW map for every class. Here the same 50,000 sampled (query, top-1 neighbour) pairs are re-mapped through
the Foldseek 3Di+AA alignment (scripts/homology/foldseek_pairs.py, exhaustive on the given pairs, query = protein
of the query site, target = protein of the neighbour site, one direction; best E-value over AFDB fragment
combinations; fragment-local positions shifted to full-length numbering with data/derived/fragment_offsets.tsv).
Pairs without any Foldseek alignment count as not equivalent.
Outputs: results/a2y/t1_foldseek_equiv_by_class.tsv, t1_foldseek_implied_share.tsv, t1_foldseek_records.tsv.gz
Status: first attempt; not independently verified.
"""
import importlib.util
import os

import numpy as np
import pandas as pd

from common_a2y import (HOMOLOG_CLASSES, NN_COMPOSITION, P, RES, SHIFT_K, SITE_EQUIV_JACCARD, aln_to_map,
                        boot_rates, jaccard, load_sites, map_site)

THREADS = 30  # <= 32 CPU processes
FMT = "query,target,evalue,bits,qstart,tstart,qaln,taln"


def fs_module():
    spec = importlib.util.spec_from_file_location("foldseek_pairs", P("scripts", "homology", "foldseek_pairs.py"))
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


def main():
    d = pd.read_csv(os.path.join(RES, "t1_records.tsv.gz"), sep="\t")
    S = load_sites()
    acc = S.accession.to_numpy()
    d["acc_a"], d["acc_b"] = acc[d.q_site], acc[d.nn_site]
    d["cluster"] = S.cluster.to_numpy()[d.q_site]
    cache = os.path.join(P("data", "large", "a2"), "a2y_foldseek_aln.parquet")
    if os.path.exists(cache):
        h = pd.read_parquet(cache)
    else:
        fs = fs_module()
        wd = P("data", "foldseek", "a2y_pairs_tmp")
        h = fs.foldseek_pairs(d[["acc_a", "acc_b"]], threads=THREADS, both_directions=False, workdir=wd, fmt=FMT)
        h.to_parquet(cache, index=False)
    fo = pd.read_csv(P("data", "derived", "fragment_offsets.tsv"), sep="\t")
    off = {(a, int(f)): int(o) for a, f, o in zip(fo.accession, fo.fragment, fo.offset)}

    def frag_off(name, a):
        f = int(name.split("-")[2][1:])
        return off.get((a, f), 0)

    h = h.dropna(subset=["qaln"]).set_index(["acc_a", "acc_b"])
    res = [np.unique(np.asarray(r, np.int64)) for r in S.residues.iloc[np.r_[d.q_site, d.nn_site]]]
    ra, rb = res[:len(d)], res[len(d):]
    jn, jp, jm, has = [], [], [], []
    for i, (a, b) in enumerate(zip(d.acc_a, d.acc_b)):
        if (a, b) not in h.index:
            jn.append(0.0); jp.append(0.0); jm.append(0.0); has.append(False); continue
        r = h.loc[(a, b)]
        if isinstance(r, pd.DataFrame):
            r = r.iloc[0]
        qn, tn, qs, ts, qal, tal = r["query"], r["target"], r.qstart, r.tstart, r.qaln, r.taln
        if qn.split("-")[1] != a:  # hit oriented b->a by foldseek_pairs (reverse merge): swap sides
            qn, tn, qs, ts, qal, tal = tn, qn, ts, qs, tal, qal
        oa = frag_off(qn, a) + int(qs) - 1
        ob = frag_off(tn, b) + int(ts) - 1
        m_loc, _, _ = aln_to_map(qal, tal)
        la = int(d.len_a.iloc[i]); lb = int(d.len_b.iloc[i])
        m = np.zeros(max(la, oa + len(m_loc) - 1) + 1, np.int32)
        k = np.nonzero(m_loc)[0]
        m[k + oa] = m_loc[k] + ob
        mp = map_site(ra[i], m)
        f = lambda x: jaccard(x, rb[i]) if len(x) else 0.0  # noqa: E731
        jn.append(f(mp)); jp.append(f(map_site(ra[i], m, SHIFT_K, lb))); jm.append(f(map_site(ra[i], m, -SHIFT_K, lb)))
        has.append(True)
    d["fs_aligned"] = has
    d["fs_evalue"] = [h.loc[(a, b)].evalue if (a, b) in h.index else np.nan for a, b in zip(d.acc_a, d.acc_b)]
    d["jac_nn_fs"], d["jac_sp_fs"], d["jac_sm_fs"] = jn, jp, jm
    d["nn_equiv_fs"] = d.jac_nn_fs >= SITE_EQUIV_JACCARD
    d["shift_equiv_fs"] = (d.jac_sp_fs >= SITE_EQUIV_JACCARD) | (d.jac_sm_fs >= SITE_EQUIV_JACCARD)
    d["nn_equiv_nw_or_fs"] = d.nn_equiv | d.nn_equiv_fs
    d["nn_equiv_fs_or_cath"] = d.nn_equiv_fs | d.same_cath_sf
    d[["site_id", "nn_site_id", "cls", "fs_aligned", "fs_evalue", "jac_nn_fs", "jac_sp_fs", "jac_sm_fs",
       "nn_equiv_fs", "shift_equiv_fs"]].to_csv(os.path.join(RES, "t1_foldseek_records.tsv.gz"), sep="\t",
                                                index=False)
    sh = pd.read_csv(NN_COMPOSITION, sep="\t").query("view == 'top1_raw'").set_index("cls").share
    tabs, imp = [], []
    for col in ["fs_aligned", "nn_equiv_fs", "shift_equiv_fs", "nn_equiv_nw_or_fs", "nn_equiv_fs_or_cath"]:
        t, B, gr = boot_rates(d, col, "cls")
        t.insert(0, "metric", col); tabs.append(t)
        w = np.array([sh[c] for c in gr]); bb = B @ w
        imp.append(dict(metric=col, implied_share_all_sites=float(t.rate.to_numpy() @ w),
                        lo=np.percentile(bb, 2.5), hi=np.percentile(bb, 97.5)))
    tab = pd.concat(tabs)
    tab["cls"] = pd.Categorical(tab.cls, HOMOLOG_CLASSES)
    tab = tab.sort_values(["metric", "cls"], kind="stable")
    tab.to_csv(os.path.join(RES, "t1_foldseek_equiv_by_class.tsv"), sep="\t", index=False, float_format="%.5g")
    pd.DataFrame(imp).to_csv(os.path.join(RES, "t1_foldseek_implied_share.tsv"), sep="\t", index=False,
                             float_format="%.5g")
    print(tab.to_string()); print(pd.DataFrame(imp).to_string())


if __name__ == "__main__":
    main()
