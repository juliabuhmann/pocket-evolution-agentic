"""Build the A1 protein-pair sets (DESIGN v2 §4 A1; PREREG H1, Addendum A items 4 and 10).

Pair sets (both proteins must carry >= 1 site in data/derived/sites.parquet):
  orth11      Ancestra one-to-one orthologs (H1 primary). Unit (PREREG A.4): <= 1 protein pair per (HOG, species
              pair): highest Ancestra `bits`, ties by accession order.
  orth_all    Ancestra orthologs of any type (1:1, 1:m, m:m), same unit rule (secondary, descriptive).
  para        Between-species paralogs (same Ancestra root family, not ortholog), drawn by the PREREG item-9 sampler
              (scripts/orthology/orthology.py, <= 2,000 pairs per family, seed 0), restricted to species pairs present
              in orth11; unit <= 1 pair per (root family, species pair), seed-0 random pick (no score available).
  oma_orth    OMA-group orthologs (PREREG A.10, gate failed): two proteins of different species in the same OMA group
              (membership parsed by scripts/orthology/oma_gate.py -> data/derived/oma_group_membership.parquet);
              OMA groups hold <= 1 protein per species, so the unit rule holds by construction.
  unrel       Negative-control floor: for a seed-0 subsample of orth11 pairs, B is replaced by a random protein of the
              same species as B, length within +-UNREL_LEN_TOL of B, from a different Ancestra root family than A.
Each set is subsampled uniformly (seed 0) to its cap if larger; sizes before/after are written to
results/a1/pair_set_sizes.tsv.

Output: data/derived/a1_pairs.parquet
Status: first attempt; not independently verified.
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "scripts", "orthology"))
from orthology import SEED_PRIMARY, OrthologyIndex, sample_family_pairs  # noqa: E402

DERIVED = os.path.join(ROOT, "data", "derived")
OUT = os.path.join(DERIVED, "a1_pairs.parquet")
SIZES_OUT = os.path.join(ROOT, "results", "a1", "pair_set_sizes.tsv")
FASTA_GLOB = os.path.join(ROOT, "data", "ancestra", "inputs", "proteomes", "*.fa")  # AFDB v6 sequences
SEED = SEED_PRIMARY  # PREREG seed 0 for every primary sample
# Caps (compute budget only; ~2 h task budget, <= 32 CPUs). Uniform seed-0 subsample when exceeded.
CAP = {"orth11": 250_000, "orth_all": 120_000, "para": 250_000, "oma_orth": 150_000}
N_UNREL = 50_000          # orth11 pairs re-paired with a random unrelated protein (floor control)
UNREL_LEN_TOL = 0.05      # "same lengths": relative length tolerance for the unrelated partner
UNREL_MAX_TRIES = 50


def read_lengths():
    lens = {}
    for f in sorted(glob.glob(FASTA_GLOB)):
        acc, n = None, 0
        for line in open(f):
            if line.startswith(">"):
                if acc:
                    lens[acc] = n
                acc, n = line[1:].split()[0], 0
            else:
                n += len(line.strip())
        if acc:
            lens[acc] = n
    return pd.Series(lens)


def unit_best(df, key_cols):
    """<= 1 pair per key: highest bits, ties by (acc_a, acc_b) order (PREREG A.4)."""
    df = df.sort_values(key_cols + ["bits", "acc_a", "acc_b"], ascending=[True] * len(key_cols) + [False, True, True])
    return df.drop_duplicates(key_cols, keep="first")


def cap(df, n, seed=SEED):
    if len(df) <= n:
        return df
    return df.sample(n=n, random_state=seed).sort_index()


def species_pair_key(sa, sb):
    sa, sb = np.asarray(sa, str), np.asarray(sb, str)
    return np.where(sa < sb, np.char.add(np.char.add(sa, "|"), sb), np.char.add(np.char.add(sb, "|"), sa))


def main():
    sites = pd.read_parquet(os.path.join(DERIVED, "sites.parquet"), columns=["accession"])
    has_site = set(sites.accession.astype(str).unique())
    O = OrthologyIndex.load()
    ht = pd.read_parquet(os.path.join(DERIVED, "hog_table.parquet"), columns=["accession", "species", "root_family"])
    ht["accession"] = ht.accession.astype(str)
    fam = dict(zip(ht.accession, ht.root_family))
    spl = pd.read_csv(os.path.join(DERIVED, "species_pair_lca.tsv"), sep="\t")
    spl_key = species_pair_key(spl.species_a, spl.species_b)
    split_of = dict(zip(spl_key, spl.split_rank))
    lca_of = dict(zip(spl_key, spl.lca_name))
    sizes = []

    # --- Ancestra orthologs ---
    op = pd.read_parquet(os.path.join(DERIVED, "ortholog_pairs.parquet"),
                         columns=["acc_a", "acc_b", "species_a", "species_b", "hog_id", "orth_type", "bits"])
    for c in ["acc_a", "acc_b", "species_a", "species_b", "hog_id", "orth_type"]:
        op[c] = op[c].astype(str)
    op = op[op.acc_a.isin(has_site) & op.acc_b.isin(has_site)].copy()
    op["sp_pair"] = species_pair_key(op.species_a, op.species_b)
    sets = {}
    o11 = unit_best(op[op.orth_type == "1:1"], ["hog_id", "sp_pair"])
    sizes.append(("orth11", len(o11)))
    sets["orth11"] = cap(o11, CAP["orth11"])
    oall = unit_best(op, ["hog_id", "sp_pair"])
    sizes.append(("orth_all", len(oall)))
    sets["orth_all"] = cap(oall, CAP["orth_all"])
    del op

    # --- between-species paralogs (PREREG item-9 sampler) ---
    pb = sample_family_pairs(O, "paralog_between_species", seed=SEED)
    pb = pd.DataFrame({"acc_a": pb.acc_a.astype(str), "acc_b": pb.acc_b.astype(str), "family": pb.family})
    pb = pb[pb.acc_a.isin(has_site) & pb.acc_b.isin(has_site)].copy()
    sp = dict(zip(ht.accession, ht.species.astype(str)))
    pb["species_a"] = pb.acc_a.map(sp)
    pb["species_b"] = pb.acc_b.map(sp)
    pb["sp_pair"] = species_pair_key(pb.species_a, pb.species_b)
    pb = pb[pb.sp_pair.isin(set(o11.sp_pair))]
    pb = pb.sample(frac=1.0, random_state=SEED).drop_duplicates(["family", "sp_pair"]).sort_index()
    sizes.append(("para", len(pb)))
    sets["para"] = cap(pb, CAP["para"])

    # --- OMA-group orthologs ---
    om = pd.read_parquet(os.path.join(DERIVED, "oma_group_membership.parquet"))
    om["accession"] = om.accession.astype(str)
    om = om[om.accession.isin(has_site)]
    om["species"] = om.accession.map(sp)
    om = om.dropna(subset=["species"]).sort_values(["oma_group", "accession"])
    rows = []
    for g, grp in om.groupby("oma_group", sort=False):
        if len(grp) < 2:
            continue
        a = grp.accession.to_numpy(); s = grp.species.to_numpy()
        i, j = np.triu_indices(len(a), 1)
        ok = s[i] != s[j]
        rows.append(pd.DataFrame({"acc_a": a[i][ok], "acc_b": a[j][ok], "species_a": s[i][ok], "species_b": s[j][ok],
                                  "hog_id": "OMA" + str(g)}))
    oo = pd.concat(rows, ignore_index=True)
    oo["sp_pair"] = species_pair_key(oo.species_a, oo.species_b)
    sizes.append(("oma_orth", len(oo)))
    sets["oma_orth"] = cap(oo, CAP["oma_orth"])

    # --- unrelated, length-matched partners (floor) ---
    lens = read_lengths()
    prot = pd.DataFrame({"accession": sorted(has_site & set(ht.accession))})
    prot["species"] = prot.accession.map(sp)
    prot["len"] = prot.accession.map(lens)
    prot["family"] = prot.accession.map(fam)
    prot = prot.dropna().sort_values(["species", "len"])
    by_sp = {s: (g.accession.to_numpy(), g.len.to_numpy(), g.family.to_numpy()) for s, g in prot.groupby("species")}
    rng = np.random.default_rng(SEED)
    base = sets["orth11"].sample(n=min(N_UNREL, len(sets["orth11"])), random_state=SEED).sort_index()
    out_b = []
    for acc_a, acc_b, sb in zip(base.acc_a, base.acc_b, base.species_b):
        accs, ln, fm = by_sp[sb]
        L = lens[acc_b]
        lo, hi = np.searchsorted(ln, L * (1 - UNREL_LEN_TOL)), np.searchsorted(ln, L * (1 + UNREL_LEN_TOL), "right")
        pick = None
        for _ in range(UNREL_MAX_TRIES):
            if hi <= lo:
                break
            k = rng.integers(lo, hi)
            if fm[k] != fam[acc_a] and accs[k] != acc_b:
                pick = accs[k]
                break
        out_b.append(pick)
    un = base[["acc_a", "species_a", "species_b", "sp_pair"]].copy()
    un["acc_b"] = out_b
    un["hog_id"] = "unrelated"
    un = un.dropna(subset=["acc_b"])
    sizes.append(("unrel", len(un)))
    sets["unrel"] = un

    frames = []
    for name, df in sets.items():
        d = df[["acc_a", "acc_b", "species_a", "species_b", "sp_pair"]].copy()
        d["hog_id"] = df["hog_id"].astype(str) if "hog_id" in df else ""
        d["orth_type"] = df["orth_type"].astype(str) if "orth_type" in df else ""
        d["bits"] = df["bits"].astype(float) if "bits" in df else np.nan
        d["pair_set"] = name
        frames.append(d)
    pairs = pd.concat(frames, ignore_index=True)
    pairs["family_a"] = pairs.acc_a.map(fam).astype("int64")
    pairs["family_b"] = pairs.acc_b.map(fam).astype("int64")
    pairs["split_rank"] = pairs.sp_pair.map(split_of)
    pairs["lca_name"] = pairs.sp_pair.map(lca_of)
    pairs["len_a"] = pairs.acc_a.map(lens).astype("int64")
    pairs["len_b"] = pairs.acc_b.map(lens).astype("int64")
    pairs["pair_id"] = np.arange(len(pairs), dtype=np.int64)
    pairs.to_parquet(OUT, index=False)
    sz = pd.DataFrame(sizes, columns=["pair_set", "n_units_available"])
    sz["n_used"] = sz.pair_set.map(pairs.pair_set.value_counts())
    os.makedirs(os.path.dirname(SIZES_OUT), exist_ok=True)
    sz.to_csv(SIZES_OUT, sep="\t", index=False)
    print(sz.to_string(index=False))
    print(pairs.groupby("pair_set").split_rank.value_counts().unstack(fill_value=0).to_string())


if __name__ == "__main__":
    main()
