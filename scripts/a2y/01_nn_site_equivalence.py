"""A2Y task 1 (EXPLORATORY, post hoc, reviewer-requested E6): is a site's homologous top-1 neighbour the SAME site?

Sample: seed-0 sample of N_TOTAL sites whose top-1 cross-protein neighbour (A2 NN view, nn_pairs.npz) is homologous
(ortholog / paralog_same_species / paralog_between_species / remote_homolog), stratified with equal allocation
N_TOTAL // 4 per class (each class has > that many sites available, so every class gets >= 10,000).
Per sampled (query site a in protein A, neighbour site b in protein B):
  align A, B with the A1 method (a1_core.align: parasail NW, BLOSUM62, 10/1), map a's residues A->B (gaps dropped),
  jac_nn   = Jaccard(mapped a, residues of b);  nn_equiv = jac_nn >= SITE_EQUIV_JACCARD (0.3)
  jac_any  = best Jaccard vs any site of B (A1 definition of "a has an equivalent site in B")
  shift control: mapped positions shifted by +-SHIFT_K (20) before the Jaccard with b; hit if either offset >= 0.3
Per-class fractions with 95 % cluster-bootstrap CIs (cluster = Ancestra root family of the query protein, 1,000
resamples, seed 0). Implied site-equivalent-descent share of ALL sites = sum_c share_c(top1_raw, A2) * frac_c
(A2 NN shares held fixed in the bootstrap).
NOTE: remote homologs are aligned by sequence NW here (task instruction: A1 method), not by the Foldseek structural
alignment named in PREREG A.5, so their fraction is a lower bound under that rule. The PREREG A.5 alternative
criterion "same pocket-domain CATH superfamily" is reported alongside for remote homologs.
Outputs: results/a2y/t1_records.tsv.gz, t1_equiv_by_class.tsv, t1_implied_share.tsv
Status: first attempt; not independently verified.
"""
import os
import time
from multiprocessing import Pool

import numpy as np
import pandas as pd

from common_a2y import (CLASS_NAMES, FASTA_DIR, HOMOLOG_CLASSES, NN_COMPOSITION, NN_PAIRS, N_PROC, RES, SEED,
                        SHIFT_K, SITE_EQUIV_JACCARD, P, align, aln_to_map, best_match, boot_rates, identity,
                        jaccard, load_sites, map_site, read_fasta_dir)

N_TOTAL = 50_000  # task: 50,000 sampled sites
PER_CLASS = N_TOTAL // len(HOMOLOG_CLASSES)  # equal allocation, 12,500 (>= 10,000 required per class)
G = {}


def work(chunk):
    out = []
    for a, b in chunk:
        acc_a, acc_b = G["acc"][a], G["acc"][b]
        sa, sb = G["seq"][acc_a], G["seq"][acc_b]
        m_ab, _, nid = aln_to_map(*align(sa, sb))
        res_a = G["res"][a]; res_b = G["res"][b]
        mp = map_site(res_a, m_ab)
        j_nn = jaccard(mp, res_b) if len(mp) else 0.0
        tb = G["prot_sites"][acc_b]
        j_any, bi = best_match(mp, [G["res"][t] for t in tb])
        jp = jaccard(x, res_b) if len(x := map_site(res_a, m_ab, SHIFT_K, len(sb))) else 0.0
        jm = jaccard(x, res_b) if len(x := map_site(res_a, m_ab, -SHIFT_K, len(sb))) else 0.0
        out.append((a, b, len(res_a), len(mp), j_nn, j_any, int(tb[bi]) if bi >= 0 else -1, jp, jm,
                    identity(nid, len(sa), len(sb)), len(sa), len(sb)))
    return out


def main():
    t0 = time.time()
    z = np.load(NN_PAIRS)
    q1, b1, c1, cos1 = z["q1"], z["b1"], z["c1"], z["cos1"]
    rng = np.random.default_rng(SEED)
    pick = []
    for c in HOMOLOG_CLASSES:
        idx = np.nonzero(c1 == CLASS_NAMES.index(c))[0]
        pick.append(np.sort(rng.choice(idx, min(PER_CLASS, len(idx)), replace=False)))
        print(f"[t1] {c}: available {len(idx):,}, sampled {len(pick[-1]):,}", flush=True)
    pick = np.concatenate(pick)
    S = load_sites()
    a, b = q1[pick], b1[pick]
    acc = S.accession.to_numpy()
    assert (acc[a] != acc[b]).all()
    need = set(acc[a]) | set(acc[b])
    G["acc"] = acc
    G["res"] = [np.unique(np.asarray(r, np.int64)) for r in S.residues]
    sub = S[S.accession.isin(need)]
    G["prot_sites"] = {k: v.to_numpy() for k, v in sub.groupby("accession").groups.items()}
    G["prot_sites"] = {k: np.sort(np.asarray(v)) for k, v in G["prot_sites"].items()}
    G["seq"] = read_fasta_dir(FASTA_DIR, need)
    assert not (need - set(G["seq"])), "missing sequences"
    tasks = list(zip(a.tolist(), b.tolist()))
    chunks = [tasks[i:i + 250] for i in range(0, len(tasks), 250)]
    rows = []
    with Pool(N_PROC) as pool:
        for n, r in enumerate(pool.imap(work, chunks)):
            rows.extend(r)
            if n % 40 == 0:
                print(f"[t1] {n}/{len(chunks)} chunks {time.time() - t0:.0f}s", flush=True)
    d = pd.DataFrame(rows, columns=["q_site", "nn_site", "n_res", "n_mapped", "jac_nn", "jac_any", "best_site",
                                    "jac_sp", "jac_sm", "ident", "len_a", "len_b"])
    d["cls"] = np.array(CLASS_NAMES)[c1[pick]]
    d["cos_nn"] = cos1[pick]
    d["site_id"] = S.site_id.to_numpy()[d.q_site]; d["nn_site_id"] = S.site_id.to_numpy()[d.nn_site]
    d["cluster"] = S.cluster.to_numpy()[d.q_site]
    d["nn_equiv"] = d.jac_nn >= SITE_EQUIV_JACCARD
    d["any_equiv"] = d.jac_any >= SITE_EQUIV_JACCARD
    d["nn_is_best"] = d.any_equiv & (d.best_site == d.nn_site)
    d["shift_equiv"] = (d.jac_sp >= SITE_EQUIV_JACCARD) | (d.jac_sm >= SITE_EQUIV_JACCARD)
    # PREREG A.5 alternative criterion for remote homologs: same pocket-domain CATH superfamily
    sd = pd.read_parquet(P("data", "derived", "site_domains.parquet"), columns=["site_id", "pocket_cath"])
    cath = sd.pocket_cath.astype(str).to_numpy()
    is_sf = pd.Series(cath).str.match(r"^\d+\.\d+\.\d+\.\d+$").to_numpy()
    d["same_cath_sf"] = is_sf[d.q_site] & is_sf[d.nn_site] & (cath[d.q_site] == cath[d.nn_site])
    d["equiv_or_cath"] = d.nn_equiv | d.same_cath_sf
    d.drop(columns=["cluster"]).to_csv(os.path.join(RES, "t1_records.tsv.gz"), sep="\t", index=False)

    comp = pd.read_csv(NN_COMPOSITION, sep="\t")
    sh = comp[comp.view == "top1_raw"].set_index("cls").share
    tabs, boots = [], {}
    for col in ["nn_equiv", "shift_equiv", "any_equiv", "nn_is_best", "equiv_or_cath"]:
        t, B, gr = boot_rates(d, col, "cls")
        t.insert(0, "metric", col); tabs.append(t)
        boots[col] = (B, gr)
    tab = pd.concat(tabs)
    tab["nn_share_top1_raw"] = tab.cls.map(sh)
    tab = tab.set_index(["metric", "cls"]).loc[[(m, c) for m in [t.metric.iloc[0] for t in tabs]
                                                for c in HOMOLOG_CLASSES]].reset_index()
    tab.to_csv(os.path.join(RES, "t1_equiv_by_class.tsv"), sep="\t", index=False, float_format="%.5g")
    imp = []
    hom_share = float(sum(sh[c] for c in HOMOLOG_CLASSES))
    for col, (B, gr) in boots.items():
        w = np.array([sh[c] for c in gr])
        pt = float(sum(sh[c] * tab[(tab.metric == col) & (tab.cls == c)].rate.iloc[0] for c in gr))
        bb = B @ w
        imp.append(dict(metric=col, implied_share_all_sites=pt, lo=np.percentile(bb, 2.5),
                        hi=np.percentile(bb, 97.5), homologous_nn_share=hom_share,
                        frac_of_homologous_nn=pt / hom_share))
    pd.DataFrame(imp).to_csv(os.path.join(RES, "t1_implied_share.tsv"), sep="\t", index=False, float_format="%.5g")
    # identity-binned rates (descriptive)
    d["id_bin"] = pd.cut(d.ident, [0, .2, .3, .4, .6, .8, 1.0001], right=False).astype(str)
    ib = d.groupby(["cls", "id_bin"]).agg(n=("nn_equiv", "size"), nn_equiv=("nn_equiv", "mean"),
                                           any_equiv=("any_equiv", "mean"), shift=("shift_equiv", "mean"),
                                           median_cos=("cos_nn", "median")).reset_index()
    ib.to_csv(os.path.join(RES, "t1_equiv_by_class_identity.tsv"), sep="\t", index=False, float_format="%.4g")
    print(tab.to_string()); print(pd.DataFrame(imp).to_string())
    print(f"[t1] done {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
