"""A3Y (EXPLORATORY, not pre-registered): NN-view split of labelled query sites into descent / ligand-supported
analogy (above chance) / unexplained / undetermined.

Inputs (read-only): data/large/a2/fallback/nn_pairs.npz (A2 top-1 cross-protein NN over ALL sites, classes c1, cos1),
data/large/fp16.npy (site fingerprints, rep_row), scripts/a3/common_a3.Labels (experimental non-generic ligand
classes), scripts/a2 classifier (PREREG A.6 fallback), A1 site-equivalence records (data/derived/a1_*.parquet),
results/a2/tau.json (tau primary).

Queries: sites with >= 1 experimental non-generic ligand class (A3 Labels.exp != 0).
NN views: (a) top-1 cross-protein NN among ALL sites (from nn_pairs.npz);
          (b) top-1 cross-protein NN among LABELLED sites only (fp32 cosine of rep-row fingerprints, CPU).
Categories per query:
  descent       = ortholog / paralog_same_species / paralog_between_species / remote_homolog; ortholog and
                  paralog_between_species pairs covered by an A1 protein pair are split into site_equivalent
                  (A1 Jaccard >= SITE_EQUIV_JACCARD either direction) vs non_equivalent; others "homologous_unmapped"
  undetermined  = undetermined + same_fold_unclear
  unrelated     = split into ligand-supported (above chance) and unexplained:
                  ligand_supported = sum_i [unrel & partner labelled] * (same_i - exp_i) / N
                  unexplained      = unrelated share - ligand_supported   (includes chance-level sharing and pairs
                                     whose partner has no experimental label)
  exp_i = share of same ligand class over >= N_PARTNERS_MIN random unrelated, cross-protein, experimentally labelled
          partners in the query's site-volume quintile (seed 0).
Variants: ligand outcome = any non-generic class / small-molecule classes (A3 definition: excl. nucleic_acid, peptide,
'other'; queries restricted to sites with a small-molecule label); with / without ribosomal proteins (pair dropped if
either protein is ribosomal; random partners drawn excluding ribosomal sites); all NN pairs / NN cos >= tau.
CI: 1,000 cluster-bootstrap resamples of query sites (cluster = Ancestra root family), seed 0; exp_i held fixed.

Status: first attempt, not verified.
"""
import json
import os
import re
import sys

os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ.setdefault("OMP_NUM_THREADS", "8")
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "scripts", "a3"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from common_a3 import A2, CLASS_NAMES, Labels, load_tau, log  # noqa: E402

P = A2.P
RES = P("results", "a3y")
os.makedirs(RES, exist_ok=True)
SEED = 0
N_BOOT = 1000
N_PARTNERS_MIN = 100          # task spec: >= 100 random partners per query
N_PARTNERS_KEEP = 300         # kept per query so that >= 100 remain after excluding ribosomal partners
DRAW_PER_ROUND = 600
MACROMOLECULE_CLASSES = ("nucleic_acid", "peptide")  # as scripts/a3/03_e3.py
NONSPECIFIC = ("other",)                              # as scripts/a3/03_e3.py
SITE_EQUIV_JACCARD = float(A2.PREREG["SITE_EQUIV_JACCARD"])
C = {c: i for i, c in enumerate(CLASS_NAMES)}
DESCENT = [C["ortholog"], C["paralog_same_species"], C["paralog_between_species"], C["remote_homolog"]]
A1_MAPPABLE = [C["ortholog"], C["paralog_between_species"]]
UNDET = [C["undetermined"], C["same_fold_unclear"]]

# Ribosomal-protein rule (stated here): a protein is ribosomal if
#  (1) its UniProt recommended name (text before the first " (") matches RIBO_NAME and not RIBO_NAME_EXCLUDE, or
#  (2) it carries a Pfam family whose Pfam ID starts with "Ribosom" (Pfam-A.clans.tsv, e.g. Ribosomal_L2,
#      Ribosom_S12_S23) AND its name is uninformative (missing / "Uncharacterized protein" / matches RIBO_NAME).
RIBO_NAME = re.compile(r"\bribosomal (?:sub)?unit protein\b|\bribosomal protein\b", re.I)
RIBO_NAME_EXCLUDE = re.compile(r"kinase|transferase|ase\b|ase[ ,/-]|domain-containing|factor|export|processing|"
                               r"biogenesis|assembly|modification|binding protein|maturation|chaperone|EC \d", re.I)
UNINFORMATIVE = re.compile(r"^\s*$|^uncharacterized protein", re.I)


def ribosomal_proteins(acc):
    ua = pd.read_parquet(P("data", "derived", "uniprot_annot_atlas.parquet"), columns=["Entry", "Protein names"])
    nm = ua.set_index("Entry")["Protein names"].reindex(acc).fillna("").astype(str).str.split(" \\(").str[0]
    by_name = nm.str.contains(RIBO_NAME) & ~nm.str.contains(RIBO_NAME_EXCLUDE)
    pf = pd.read_csv(P("data", "raw", "pfam", "Pfam-A.clans.tsv.gz"), sep="\t", header=None,
                     names=["pfam", "clan", "clan_id", "pfam_id", "desc"])
    ribo_pf = set(pf.loc[pf.pfam_id.str.startswith("Ribosom"), "pfam"])
    hl = pd.read_parquet(P("data", "derived", "homology_labels.parquet"), columns=["accession", "pfam"])
    hl = hl.set_index("accession")["pfam"].reindex(acc)
    has_pf = np.array([x is not None and not (isinstance(x, float)) and any(p in ribo_pf for p in x)
                       for x in hl.to_numpy()])
    by_pf = has_pf & (nm.str.contains(UNINFORMATIVE) | nm.str.contains(RIBO_NAME)).to_numpy()
    out = by_name.to_numpy() | by_pf
    return out, dict(n_by_name=int(by_name.sum()), n_by_pfam_only=int((by_pf & ~by_name.to_numpy()).sum()),
                     n_ribosomal_proteins=int(out.sum()), n_ribo_pfam_families=len(ribo_pf))


def a1_equivalence(S):
    pairs = pd.read_parquet(P("data", "derived", "a1_pairs.parquet"), columns=["pair_id", "acc_a", "acc_b"])
    rec = pd.read_parquet(P("data", "derived", "a1_site_records.parquet"), columns=["q_site", "t_site", "jac"])
    eq = rec[(rec.jac >= SITE_EQUIV_JACCARD) & (rec.t_site >= 0)]
    n = S.n
    eq_keys = np.unique(np.minimum(eq.q_site, eq.t_site).to_numpy(np.int64) * n
                        + np.maximum(eq.q_site, eq.t_site).to_numpy(np.int64))
    pidx = pd.Index(S.prot_names)
    pa, pb = pidx.get_indexer(pairs.acc_a), pidx.get_indexer(pairs.acc_b)
    ok = (pa >= 0) & (pb >= 0)
    npr = len(S.prot_names)
    pkeys = np.unique(np.minimum(pa[ok], pb[ok]).astype(np.int64) * npr + np.maximum(pa[ok], pb[ok]))
    return eq_keys, pkeys


def labelled_nn(S, lab_sites):
    fp = np.load(P("data", "large", "fp16.npy"), mmap_mode="r")
    rows = S.rep_row[lab_sites]
    o = np.argsort(rows)
    X = np.empty((len(rows), fp.shape[1]), np.float32)
    X[o] = np.asarray(fp[rows[o]], np.float32)
    X /= np.linalg.norm(X, axis=1, keepdims=True)
    G = X @ X.T
    pr = S.prot[lab_sites]
    G[pr[:, None] == pr[None, :]] = -np.inf
    j = np.argmax(G, axis=1)
    return lab_sites[j], G[np.arange(len(j)), j].astype(np.float32)


def random_partners(S, clf, q, pool, ribo_site):
    """Per query: up to N_PARTNERS_KEEP random unrelated cross-protein labelled partners in the query's volume
    quintile (draw order, seed 0). Returns int64 [len(q), N_PARTNERS_KEEP] (-1 = none)."""
    rng = np.random.default_rng(SEED)
    pools = {v: pool[S.vq[pool] == v] for v in range(5)}
    out = np.full((len(q), N_PARTNERS_KEEP), -1, np.int64)
    filled = np.zeros(len(q), np.int64)
    filled_nr = np.zeros(len(q), np.int64)
    for rnd in range(20):
        need = np.nonzero((filled < N_PARTNERS_KEEP) & (filled_nr < N_PARTNERS_MIN) | (filled < N_PARTNERS_MIN))[0]
        if len(need) == 0:
            break
        qa = np.repeat(q[need], DRAW_PER_ROUND)
        cand = np.empty(len(qa), np.int64)
        vq = S.vq[qa]
        for v, pv in pools.items():
            m = vq == v
            cand[m] = pv[rng.integers(0, len(pv), int(m.sum()))]
        okp = S.prot[cand] != S.prot[qa]
        cls = np.full(len(qa), -1, np.int8)
        cls[okp] = A2.classify(clf, qa[okp], cand[okp])
        good = (cls == C["unrelated"]).reshape(len(need), DRAW_PER_ROUND)
        cand = cand.reshape(len(need), DRAW_PER_ROUND)
        for k, i in enumerate(need):
            c = cand[k][good[k]]
            take = c[:N_PARTNERS_KEEP - filled[i]]
            out[i, filled[i]:filled[i] + len(take)] = take
            filled[i] += len(take)
            filled_nr[i] = int((~ribo_site[out[i, :filled[i]]]).sum())
        log(f"partner round {rnd}: queries needing more {len(need)}; min filled {filled.min()}, "
            f"min non-ribosomal {filled_nr.min()}")
    return out


def boot_shares(cat_w, cl, seed=SEED, R=N_BOOT):
    """cat_w: [n, K] per-query contributions (rows sum to 1 for share categories). Cluster bootstrap over cl."""
    cid, inv = np.unique(cl, return_inverse=True)
    rng = np.random.default_rng(seed)
    per_c = np.zeros((len(cid), cat_w.shape[1])); np.add.at(per_c, inv, cat_w)
    n_c = np.bincount(inv, minlength=len(cid)).astype(float)
    M = rng.multinomial(len(cid), np.full(len(cid), 1 / len(cid)), size=R).astype(float)
    bs = (M @ per_c) / (M @ n_c)[:, None]
    return np.percentile(bs, [2.5, 97.5], axis=0)


def main():
    log("A3Y: EXPLORATORY (not pre-registered)")
    tau = load_tau()["tau_cosine"]["primary"]
    clf = A2.load_classifier()
    S = A2.Sites(clf)
    Lb = Labels()
    s_ids = pd.read_parquet(P("data", "derived", "sites.parquet"), columns=["site_id"]).site_id.to_numpy()
    assert (Lb.site_id == s_ids).all(), "site_labels order differs from sites.parquet"
    sm_bits = np.int64(0)
    for c in Lb.classes:
        if c not in MACROMOLECULE_CLASSES + NONSPECIFIC:
            sm_bits |= np.int64(1) << Lb.bit[c]
    lab = np.nonzero(Lb.exp != 0)[0]
    log("labelled query sites", len(lab))
    ribo_prot, ribo_info = ribosomal_proteins(S.prot_names)
    ribo_site = ribo_prot[S.prot]
    ribo_info["labelled_sites_ribosomal"] = int(ribo_site[lab].sum())
    log(ribo_info)
    eq_keys, pkeys = a1_equivalence(S)

    # NN views
    z = np.load(P("data", "large", "a2", "fallback", "nn_pairs.npz"))
    pos = np.full(S.n, -1, np.int64); pos[z["q1"]] = np.arange(len(z["q1"]))
    assert (pos[lab] >= 0).all()
    views = {"all_sites": (z["b1"][pos[lab]], z["c1"][pos[lab]].astype(np.int64), z["cos1"][pos[lab]])}
    bL, cosL = labelled_nn(S, lab)
    views["labelled_only"] = (bL, A2.classify(clf, lab, bL).astype(np.int64), cosL)

    # random-partner expectation (pool = all labelled sites; ribosomal excluded later via mask)
    partners = random_partners(S, clf, lab, lab, ribo_site)
    pv = partners >= 0
    pp = np.where(pv, partners, 0)

    def expected(bits, exclude_ribo):
        m = pv & (~ribo_site[pp] if exclude_ribo else True)
        same = ((Lb.exp[lab][:, None] & Lb.exp[pp] & bits) != 0) & m
        n = m.sum(1)
        return same.sum(1) / np.maximum(n, 1), n

    n_pp = pv.sum(1)
    rows, info = [], dict(tau=tau, ribosomal_rule=ribo_info, n_queries=int(len(lab)),
                          partners_per_query_min=int(n_pp.min()), partners_per_query_median=float(np.median(n_pp)))
    cl = S.root_family[lab]
    for vname, (b, c, cs) in views.items():
        few = n_pp < N_PARTNERS_MIN
        info[f"{vname}_queries_lt_min_partners"] = int(few.sum())
        info[f"{vname}_queries_lt_min_partners_with_unrelated_labelled_nn"] = int(
            (few & (c == C["unrelated"]) & (Lb.exp[b] != 0)).sum())
        assert info[f"{vname}_queries_lt_min_partners_with_unrelated_labelled_nn"] == 0, "expected undefined"
        is_eq_cand = np.isin(c, A1_MAPPABLE)
        pk = np.minimum(S.prot[lab], S.prot[b]) * len(S.prot_names) + np.maximum(S.prot[lab], S.prot[b])
        mapped = is_eq_cand & np.isin(pk, pkeys)
        sk = np.minimum(lab, b) * S.n + np.maximum(lab, b)
        equiv = mapped & np.isin(sk, eq_keys)
        unrel = c == C["unrelated"]
        p_lab = Lb.exp[b] != 0
        for outcome, bits in (("any_nongeneric", ~np.int64(0)), ("small_molecule", sm_bits)):
            q_ok = (Lb.exp[lab] & bits) != 0
            for ribo in ("with_ribosomal", "without_ribosomal"):
                excl = ribo == "without_ribosomal"
                ex_i, n_i = expected(bits, excl)
                need = q_ok & unrel & p_lab
                info[f"{vname}_min_partners_where_used_{outcome}_{ribo}"] = int(n_i[need].min())
                r_ok = ~(ribo_site[lab] | ribo_site[b]) if excl else np.ones(len(lab), bool)
                for cosname, c_ok in (("all", np.ones(len(lab), bool)), ("cos_ge_tau", cs >= tau)):
                    sel = q_ok & r_ok & c_ok
                    same = ((Lb.exp[lab] & Lb.exp[b] & bits) != 0)
                    ul = unrel & p_lab
                    W = np.stack([
                        mapped & equiv, mapped & ~equiv, np.isin(c, DESCENT) & ~mapped,
                        np.where(ul, same - ex_i, 0.0),
                        unrel - np.where(ul, same - ex_i, 0.0),
                        np.isin(c, UNDET),
                        ul * same, ul * ex_i, ul, unrel & ~p_lab,
                    ], 1).astype(float)[sel]
                    names = ["descent_site_equivalent", "descent_non_equivalent", "descent_homologous_unmapped",
                             "ligand_supported_excess", "unexplained", "undetermined",
                             "unrel_lab_observed_same", "unrel_lab_expected_same", "unrel_partner_labelled",
                             "unrel_partner_unlabelled"]
                    W = np.column_stack([W[:, :3].sum(1), W])
                    names = ["descent_total"] + names
                    point = W.mean(0)
                    lo, hi = boot_shares(W, cl[sel])
                    for k, nm in enumerate(names):
                        rows.append(dict(nn_view=vname, outcome=outcome, ribosomal=ribo, cos_filter=cosname,
                                         n_queries=int(sel.sum()), quantity=nm, share=point[k], lo=lo[k], hi=hi[k]))
                    log(vname, outcome, ribo, cosname, int(sel.sum()),
                        {nm: round(float(point[k]), 4) for k, nm in enumerate(names)})
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(RES, "a3y_split.tsv"), sep="\t", index=False, float_format="%.5g")
    # conditional observed/expected among unrelated labelled-partner pairs
    piv = df.pivot_table(index=["nn_view", "outcome", "ribosomal", "cos_filter"], columns="quantity",
                         values="share").reset_index()
    piv["obs_rate"] = piv.unrel_lab_observed_same / piv.unrel_partner_labelled
    piv["exp_rate"] = piv.unrel_lab_expected_same / piv.unrel_partner_labelled
    piv.to_csv(os.path.join(RES, "a3y_wide.tsv"), sep="\t", index=False, float_format="%.5g")
    # per-class composition of shared classes among ligand-supported pairs (all-sites view, any class)
    with open(os.path.join(RES, "a3y_info.json"), "w") as fo:
        json.dump(info, fo, indent=2, default=str)
    np.savez(os.path.join(RES, "a3y_queries.npz"), lab=lab, b_all=views["all_sites"][0],
             b_lab=views["labelled_only"][0], c_lab=views["labelled_only"][1], cos_lab=views["labelled_only"][2])
    log("done")


if __name__ == "__main__":
    main()
