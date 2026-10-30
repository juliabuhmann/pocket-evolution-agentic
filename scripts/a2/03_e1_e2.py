"""A2 step 3: E1 (class-stratified rates, rate ratios) and E2 (pair-universe decomposition) with cluster bootstrap.

Inputs: data/large/a2/<mode>/null_seed{0,1}.npz (01), strat_*.npz (02), <RES>/tau.json, class_sizes_exact.json.
Estimation sources (PREREG E1/E2, A.2, A.9):
  ortholog, paralog_same_species, paralog_between_species : stratified family samples (IPW weights), N_c exact
  oma_ortholog (A.10 branch; E1 only, not part of the E2 partition): all OMA-group cross-species pairs
  remote_homolog : stratified estimator = f_pf * p(key sample) + (1 - f_pf) * p(seed-1 random remote pairs without a
                   shared Pfam clan/family key); f_pf = share of Pfam-key-sharing pairs among seed-1 random remote pairs
  same_fold_unclear, undetermined, unrelated (p_u) : seed-1 random sample
  N_c for non-Ancestra classes: (N_total - exact Ancestra N) x class share among non-Ancestra pairs of the pooled
  seed-0 + seed-1 random samples.
CIs: two-way cluster bootstrap (pair weight = m[cluster_a] * m[cluster_b]), clusters = pocket-domain CATH superfamily
else Ancestra root family; 1,000 resamples, seed 0 (PREREG BOOTSTRAP); N_c held at point values.
Size-only baseline: same tables with size similarity -|delta log volume| and its own percentile thresholds.
Descent split by site equivalence: if data/derived/a1_site_records.parquet (scripts/a1/run_a1.py) exists, every
site x site pair of the A1 protein pairs (pair_set orth_all -> ortholog, para with different species ->
paralog_between_species) is flagged site-equivalent when A1 maps one site onto the other with Jaccard >=
SITE_EQUIV_JACCARD (either direction); phi_c = share of class-c excess above p_u carried by equivalent pairs (A1 pair
sets, unweighted), and term_c is split as phi_c * term_c / (1 - phi_c) * term_c. paralog_same_species: not covered by
A1 -> not split. Remote homologs split by same pocket-domain CATH superfamily (PREREG A.5 first criterion; proxy).

Status: first attempt.
"""
import json
import os

import numpy as np
import pandas as pd

from common_a2 import (BANNER, CLASS_NAMES, LARGE, MODE, N_BOOT, P, PREREG, RES, SEED_TAU, TAU_GRID,
                       VOLUME_QUANTILES, GPUFingerprints, Sites, load_classifier, log, write_json)
from a2lib import (DESCENT, UNCLEAR, PairAggregate, e2_decompose, multiplicities, percentile_ci, rate,
                   size_adjusted_pu)

CI = {n: i for i, n in enumerate(CLASS_NAMES)}
G_REMOTE_PF = len(CLASS_NAMES)  # extra group in the seed-1 aggregate: remote pairs sharing a Pfam key
N_CELLS = VOLUME_QUANTILES * (VOLUME_QUANTILES + 1) // 2
E2_CLASSES = ["ortholog", "paralog_same_species", "paralog_between_species", "remote_homolog", "same_fold_unclear",
              "undetermined", "unrelated"]


def load(name):
    return dict(np.load(os.path.join(LARGE, name)))


A1_RECORDS = P("data", "derived", "a1_site_records.parquet")
A1_PAIRS = P("data", "derived", "a1_pairs.parquet")
A1_SETS = {"ortholog": "orth_all", "paralog_between_species": "para"}


def a1_split(S, tc, p_u):
    """phi_c (share of excess carried by site-equivalent pairs) per class and tau from the A1 pair sets."""
    if not (os.path.exists(A1_RECORDS) and os.path.exists(A1_PAIRS)):
        return None
    G = GPUFingerprints(S)
    thr = float(PREREG["SITE_EQUIV_JACCARD"])
    pairs = pd.read_parquet(A1_PAIRS, columns=["pair_id", "acc_a", "acc_b", "species_a", "species_b", "pair_set"])
    rec = pd.read_parquet(A1_RECORDS, columns=["pair_id", "q_site", "t_site", "jac", "cos_best"])
    eq = rec[(rec.jac >= thr) & (rec.t_site >= 0)]
    n = S.n
    eq_keys = np.unique(np.r_[np.minimum(eq.q_site, eq.t_site) * n + np.maximum(eq.q_site, eq.t_site)])
    # sanity: A1 cos_best equals our site cosine for (q_site, t_site)
    chk = rec[rec.t_site >= 0].head(2000)
    dev = float(np.nanmax(np.abs(G.cos(chk.q_site.to_numpy(), chk.t_site.to_numpy()) - chk.cos_best.to_numpy())))
    out = {"max_abs_cos_diff_vs_a1": dev}
    pidx = pd.Index(S.prot_names)
    for c, ps in A1_SETS.items():
        d = pairs[(pairs.pair_set == ps) & (pairs.species_a != pairs.species_b)]
        pa, pb = pidx.get_indexer(d.acc_a), pidx.get_indexer(d.acc_b)
        ok = (pa >= 0) & (pb >= 0)
        sa, sb, _ = S.site_pairs_of_protein_pairs(pa[ok], pb[ok])
        k = np.minimum(sa, sb) * n + np.maximum(sa, sb)
        is_eq = np.isin(k, eq_keys)
        cs = G.cos(sa, sb)
        h = cs[:, None] >= tc[None, :]
        s_eq = float(is_eq.mean())
        p_eq = h[is_eq].mean(0); p_ne = h[~is_eq].mean(0)
        ex_eq = s_eq * (p_eq - p_u); ex_ne = (1 - s_eq) * (p_ne - p_u)
        out[c] = dict(pair_set=ps, protein_pairs=int(ok.sum()), site_pairs=int(len(sa)), share_equivalent=s_eq,
                      p_equivalent=p_eq.tolist(), p_nonequivalent=p_ne.tolist(),
                      phi=(ex_eq / (ex_eq + ex_ne)).tolist())
    del G
    return out


def main():
    log(BANNER)
    tau = json.load(open(os.path.join(RES, "tau.json")))
    tnames = list(tau["tau_cosine"])
    tc = np.array([tau["tau_cosine"][k] for k in tnames])
    ts = np.array([tau["tau_size_similarity_neg_abs_dlogvol"][k] for k in tnames])
    nt = len(tnames)
    exact = json.load(open(os.path.join(RES, "class_sizes_exact.json")))
    clf = load_classifier()
    S = Sites(clf)

    def hits(d):  # [n, 2*nt]: cosine hits at tc, size hits at ts
        return np.concatenate([d["cos"][:, None] >= tc[None, :], (-d["dlogv"])[:, None] >= ts[None, :]], 1)

    n0, n1 = load("null_seed0.npz"), load(f"null_seed1.npz")
    # Pfam-key sharing among seed-1 remote pairs
    r1 = np.nonzero(n1["cls"] == CI["remote_homolog"])[0]
    pa, pb = clf.sites["prot"][n1["a"][r1]], clf.sites["prot"][n1["b"][r1]]
    pf = clf.hx.pair_flags(clf.o2h[pa], clf.o2h[pb])["shared_pfam_clan"]
    g1 = n1["cls"].astype(np.int64)
    g1[r1[pf]] = G_REMOTE_PF
    same_sf = np.zeros(len(g1), bool)
    sfa, sfb = S.cath_sf[n1["a"]], S.cath_sf[n1["b"]]
    same_sf = pd.notna(pd.Series(sfa, dtype=object)).to_numpy() & (sfa == sfb)

    # ---- N_c
    N = {k: exact[k] for k in ("ortholog", "paralog_same_species", "paralog_between_species")}
    N_total = exact["N_total"]
    pooled = np.concatenate([n0["cls"], n1["cls"]])
    nonanc = np.isin(pooled, [CI[c] for c in ("remote_homolog", "same_fold_unclear", "unrelated", "undetermined")])
    N_rest = N_total - sum(N.values())
    for c in ("remote_homolog", "same_fold_unclear", "unrelated", "undetermined"):
        N[c] = N_rest * float((pooled == CI[c]).sum()) / float(nonanc.sum())
    anc_in_random = {c: float((pooled == CI[c]).mean()) * N_total for c in ("ortholog", "paralog_same_species",
                                                                             "paralog_between_species")}

    # ---- aggregates for bootstrap (3 PREREG taus, cosine + size)
    log("aggregating")
    A1 = PairAggregate(S.cluster[n1["a"]], S.cluster[n1["b"]], g1, None, hits(n1), len(CLASS_NAMES) + 1)
    strat = {}
    for c in ("ortholog", "paralog_same_species", "paralog_between_species", "oma_ortholog", "remote_key"):
        d = load(f"strat_{c}.npz")
        strat[c] = d
        strat[c + "_agg"] = PairAggregate(S.cluster[d["a"]], S.cluster[d["b"]], np.zeros(len(d["a"]), np.int64),
                                          d["w"], hits(d), 1)

    def estimates(sw1, sh1, sws):
        """p_c [nt*2] per class from group sums (point or one bootstrap replicate)."""
        p = {}
        for c in ("same_fold_unclear", "undetermined", "unrelated"):
            p[c] = sh1[CI[c]] / max(sw1[CI[c]], 1e-300)
        f_pf = sw1[G_REMOTE_PF] / max(sw1[G_REMOTE_PF] + sw1[CI["remote_homolog"]], 1e-300)
        p_nonpf = sh1[CI["remote_homolog"]] / max(sw1[CI["remote_homolog"]], 1e-300)
        p_pf_key = sws["remote_key"][1][0] / max(sws["remote_key"][0][0], 1e-300)
        p["remote_homolog"] = f_pf * p_pf_key + (1 - f_pf) * p_nonpf
        p["remote_homolog_random_only"] = (sh1[CI["remote_homolog"]] + sh1[G_REMOTE_PF]) / max(
            sw1[CI["remote_homolog"]] + sw1[G_REMOTE_PF], 1e-300)
        for c in ("ortholog", "paralog_same_species", "paralog_between_species", "oma_ortholog"):
            p[c] = sws[c][1][0] / max(sws[c][0][0], 1e-300)
        p["paralog"] = (N["paralog_same_species"] * p["paralog_same_species"] + N["paralog_between_species"]
                        * p["paralog_between_species"]) / (N["paralog_same_species"] + N["paralog_between_species"])
        return p

    def e2_all(p):
        out = {}
        for j, kind in ((0, "cosine"), (1, "size")):
            sl = slice(j * nt, (j + 1) * nt)
            pp = {c: p[c][sl] for c in E2_CLASSES}
            out[kind] = e2_decompose({c: N[c] for c in E2_CLASSES}, pp, pp["unrelated"])
        return out

    sw1, sh1 = A1.point()
    sws = {c: strat[c + "_agg"].point() for c in ("ortholog", "paralog_same_species", "paralog_between_species",
                                                  "oma_ortholog", "remote_key")}
    P0 = estimates(sw1, sh1, sws)
    E0 = e2_all(P0)

    # size-adjusted E2 (cosine only): p_u per volume-quintile-pair cell applied to each class's cell composition
    u1 = n1["cls"] == CI["unrelated"]
    hu = (n1["cos"][u1][:, None] >= tc[None, :]).astype(np.float64)
    padj = {}
    for c in E2_CLASSES:
        if c == "unrelated":
            continue
        if c in strat:
            d = strat[c]; cells, w = d["cell"].astype(np.int64), d["w"]
        else:
            m = np.isin(n1["cls"], [CI[c]]); cells, w = n1["cell"][m].astype(np.int64), None
        padj[c] = size_adjusted_pu(n1["cell"][u1].astype(np.int64), hu, cells, w, N_CELLS)
    E0_adj = e2_decompose({c: N[c] for c in E2_CLASSES}, {c: P0[c][:nt] for c in E2_CLASSES},
                          P0["unrelated"][:nt], padj)

    # remote split by same pocket CATH sf (proxy for site equivalence, PREREG A.5)
    rem = np.isin(g1, [CI["remote_homolog"], G_REMOTE_PF])
    h1 = n1["cos"][:, None] >= tc[None, :]
    remote_split = {}
    for lab, m in (("same_pocket_cath_sf", rem & same_sf), ("other", rem & ~same_sf)):
        frac = m.sum() / rem.sum()
        pr = h1[m].mean(0) if m.any() else np.full(nt, np.nan)
        remote_split[lab] = dict(share_of_remote=float(frac), p=pr.tolist(),
                                 term=(N["remote_homolog"] * frac * (pr - P0["unrelated"][:nt]) / E0["cosine"]["N_high"]).tolist())

    a1 = a1_split(S, tc, P0["unrelated"][:nt])
    log("a1 split", a1)

    # ---- bootstrap
    import torch
    dev = torch.device("cuda:0")
    log("bootstrap", N_BOOT, "clusters", S.K)
    B = {"p": [], "e2": [], "e2_size": []}
    for M in multiplicities(S.K, N_BOOT, SEED_TAU, device=dev, batch=8):
        bw1, bh1 = A1.boot(M)
        bs = {c: strat[c + "_agg"].boot(M) for c in sws}
        for r in range(M.shape[0]):
            p = estimates(bw1[r], bh1[r], {c: (bs[c][0][r], bs[c][1][r]) for c in bs})
            e = e2_all(p)
            B["p"].append({k: v for k, v in p.items()})
            B["e2"].append(e["cosine"]); B["e2_size"].append(e["size"])
    log("bootstrap done")

    # ---- tables
    rows = []
    e1_classes = ["ortholog", "oma_ortholog", "paralog", "paralog_same_species", "paralog_between_species",
                  "remote_homolog", "remote_homolog_random_only", "same_fold_unclear", "undetermined", "unrelated"]
    for kind, off, thr in (("cosine", 0, tc), ("size_only", nt, ts)):
        for c in e1_classes:
            pb = np.array([b[c][off:off + nt] for b in B["p"]])
            ub = np.array([b["unrelated"][off:off + nt] for b in B["p"]])
            with np.errstate(divide="ignore", invalid="ignore"):
                rrb = pb / ub
            lo, hi = percentile_ci(pb); rlo, rhi = percentile_ci(rrb)
            for k in range(nt):
                p0, u0 = P0[c][off + k], P0["unrelated"][off + k]
                rows.append(dict(similarity=kind, tau_name=tnames[k], tau=thr[k], cls=c,
                                 N_c=N.get(c, np.nan), p_c=p0, p_lo=lo[k], p_hi=hi[k],
                                 RR=p0 / u0 if u0 > 0 else np.nan, RR_lo=rlo[k], RR_hi=rhi[k]))
    e1 = pd.DataFrame(rows)
    e1.to_csv(os.path.join(RES, "e1_rates.tsv"), sep="\t", index=False)

    rows = []
    for kind, key, E in (("cosine", "e2", E0["cosine"]), ("size_only", "e2_size", E0["size"])):
        for q in ("A_desc", "A_unclear", "B"):
            bb = np.array([b[q] for b in B[key]])
            lo, hi = percentile_ci(bb)
            for k in range(nt):
                rows.append(dict(similarity=kind, variant="primary", tau_name=tnames[k], quantity=q,
                                 value=E[q][k], lo=lo[k], hi=hi[k]))
        for c, v in E["terms"].items():
            bb = np.array([b["terms"][c] for b in B[key]]); lo, hi = percentile_ci(bb)
            for k in range(nt):
                rows.append(dict(similarity=kind, variant="primary", tau_name=tnames[k], quantity=f"term_{c}",
                                 value=v[k], lo=lo[k], hi=hi[k]))
        for k in range(nt):
            rows.append(dict(similarity=kind, variant="primary", tau_name=tnames[k], quantity="N_high",
                             value=E["N_high"][k], lo=np.nan, hi=np.nan))
    for q in ("A_desc", "A_unclear", "B"):
        for k in range(nt):
            rows.append(dict(similarity="cosine", variant="size_adjusted_pu", tau_name=tnames[k], quantity=q,
                             value=E0_adj[q][k], lo=np.nan, hi=np.nan))
    for lab, d in remote_split.items():
        for k in range(nt):
            rows.append(dict(similarity="cosine", variant="remote_split", tau_name=tnames[k],
                             quantity=f"term_remote_{lab}", value=d["term"][k], lo=np.nan, hi=np.nan))
    if a1 is not None:
        for c in A1_SETS:
            for k in range(nt):
                t = E0["cosine"]["terms"][c][k]; phi = a1[c]["phi"][k]
                rows.append(dict(similarity="cosine", variant="a1_site_equivalence_split", tau_name=tnames[k],
                                 quantity=f"term_{c}_site_equivalent", value=phi * t, lo=np.nan, hi=np.nan))
                rows.append(dict(similarity="cosine", variant="a1_site_equivalence_split", tau_name=tnames[k],
                                 quantity=f"term_{c}_non_equivalent", value=(1 - phi) * t, lo=np.nan, hi=np.nan))
    e2 = pd.DataFrame(rows)
    e2.to_csv(os.path.join(RES, "e2_decomposition.tsv"), sep="\t", index=False)

    # ---- curves over tau grid (point estimates)
    cur = []
    srcs = {c: (strat[c]["cos"], strat[c]["w"]) for c in ("ortholog", "paralog_same_species",
                                                         "paralog_between_species", "oma_ortholog")}
    for c in ("same_fold_unclear", "undetermined", "unrelated"):
        srcs[c] = (n1["cos"][n1["cls"] == CI[c]], None)
    srcs["remote_homolog_random_only"] = (n1["cos"][rem], None)
    pu = rate(*srcs["unrelated"], TAU_GRID)
    for c, (cs, w) in srcs.items():
        pc = rate(cs, w, TAU_GRID)
        for t, a, u in zip(TAU_GRID, pc, pu):
            cur.append(dict(cls=c, tau=t, p_c=a, RR=a / u if u > 0 else np.nan))
    cur = pd.DataFrame(cur)
    cur.to_csv(os.path.join(RES, "e1_curves.tsv"), sep="\t", index=False)

    write_json({"mode": MODE, "banner": BANNER, "N_c": N, "N_total": N_total,
                "ancestra_classes_N_implied_by_random_sample": anc_in_random,
                "f_remote_pfam_key_sharing_seed1": float(sw1[G_REMOTE_PF] / (sw1[G_REMOTE_PF] + sw1[CI["remote_homolog"]])),
                "n_bootstrap_clusters": S.K, "remote_split": remote_split, "a1_split": a1,
                "size_adjusted_pu": {c: v.tolist() for c, v in padj.items()}, "tau_names": tnames},
               os.path.join(RES, "e1_e2_meta.json"))
    plots(e1, e2, cur, tau, tnames)
    log("done")


def plots(e1, e2, cur, tau, tnames):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    tag = {"fallback": "", "allvsall": "Robustness check (all-vs-all hits)\n", "provisional": "PROVISIONAL - not for reporting\n"}[MODE]
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    order = ["ortholog", "oma_ortholog", "paralog_same_species", "paralog_between_species",
             "remote_homolog_random_only", "same_fold_unclear", "undetermined", "unrelated"]
    for c in order:
        d = cur[cur.cls == c]
        ax[0].plot(d.tau, d.p_c, label=c); ax[1].plot(d.tau, d.RR, label=c)
    for a in ax:
        a.set_yscale("log"); a.set_xlabel("cosine threshold τ")
        for k in tnames:
            a.axvline(tau["tau_cosine"][k], color="grey", lw=0.8, ls="--" if k != "primary" else "-")
    ax[0].set_ylabel("p_c(τ) = P(cos ≥ τ | class)"); ax[1].set_ylabel("RR_c = p_c / p_unrelated (seed 1)")
    ax[1].legend(fontsize=7)
    fig.suptitle(tag + "E1: class-stratified exceedance rates over τ (grey: τ at 99/99.9/99.99 pct of unrelated null)",
                 fontsize=9)
    fig.tight_layout(); fig.savefig(os.path.join(RES, "e1_curves.png"), dpi=150); plt.close(fig)

    d = e2[(e2.variant == "primary") & e2.quantity.isin(["A_desc", "A_unclear", "B"])]
    fig, ax = plt.subplots(figsize=(7, 4))
    x = np.arange(len(tnames)); wd = 0.38
    for j, kind in enumerate(["cosine", "size_only"]):
        bottom = np.zeros(len(tnames))
        for q, col in (("A_desc", "#2a6f97"), ("A_unclear", "#a9c5d9"), ("B", "#d9a441")):
            v = d[(d.similarity == kind) & (d.quantity == q)].set_index("tau_name").loc[tnames, "value"].to_numpy()
            ax.bar(x + (j - 0.5) * wd, v, wd, bottom=bottom, color=col, label=q if j == 0 else None,
                   hatch="//" if kind == "size_only" else None, edgecolor="white")
            bottom += v
    ax.set_xticks(x); ax.set_xticklabels([f"{k}\n(left cosine, right size-only)" for k in tnames], fontsize=7)
    ax.set_ylabel("share of pairs above τ"); ax.legend(fontsize=8)
    ax.set_title(tag + "E2: ancestry-attributable (A_desc, A_unclear) vs background (B)", fontsize=9)
    fig.tight_layout(); fig.savefig(os.path.join(RES, "e2_decomposition.png"), dpi=150); plt.close(fig)


if __name__ == "__main__":
    main()
