#!/usr/bin/env python
"""Protein-level homology annotation table for atlas accessions.

Output: data/derived/homology_labels.parquet (one row per accession in data/derived/atlas_acc.list)
        data/derived/ecod_domains_atlas.parquet (per-domain ECOD rows for atlas accessions, with ranges,
        so pocket-domain ECOD X/H-groups can be assigned per site)

Columns of homology_labels (list columns are sorted, de-duplicated; empty list = no annotation):
  panther        PANTHER families (PTHRxxxxx, ':SF' subfamilies stripped)       <- UniProt 'PANTHER'
  eggnog_cog     eggNOG COG/KOG ids                                              <- UniProt 'eggNOG'
  eggnog_enog    other eggNOG OG ids (ENOG50...; level-specific)                  <- UniProt 'eggNOG'
  pfam           Pfam families                                                   <- UniProt 'Pfam'
  pfam_clan      Pfam clans (CLxxxx) of those families                           <- Pfam-A.clans.tsv
  pfam_clan_or_fam  clan, or the family id itself when the family has no clan
  supfam         SUPERFAMILY (SSFxxxxx)                                          <- UniProt 'SUPFAM'
  gene3d         Gene3D / CATH superfamily ids                                   <- UniProt 'Gene3D'
  afdb_cluster   AFDB/Foldseek cluster representative(s) (v6); a list because some accessions occur under several
                 repIds in the v6 file                                            <- afdb_clusters_v6_atlas.tsv
  afdb_cluster_flag  minimum cluFlag over that accession's rows
  ecod_x_good, ecod_h_good, ecod_t_good   ECOD X/H/T groups of good_domain rows  <- ECOD AF2 48 proteomes (DPAM2)
  ecod_h_any     ECOD H-groups over all domain types (incl. simple_topology/low_confidence/partial)
  has_uniprot_annot, has_ecod_entry  coverage flags (False = source has no row for this accession)
"""
import gzip
import os

import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
P = lambda *a: os.path.join(ROOT, *a)

ACC_LIST = P("data/derived/atlas_acc.list")
UNIPROT = P("data/derived/uniprot_annot_atlas.parquet")
PFAM_CLANS = P("data/raw/pfam/Pfam-A.clans.tsv.gz")
AFDB_CLU = P("data/derived/afdb_clusters_v6_atlas.tsv")
ECOD = P("data/raw/ecod_af2/ecod_af2.domains.tsv")
OUT = P("data/derived/homology_labels.parquet")
OUT_ECOD = P("data/derived/ecod_domains_atlas.parquet")


def split_ids(s, transform=None, keep=None):
    if not isinstance(s, str) or not s:
        return []
    out = set()
    for t in s.split(";"):
        t = t.strip()
        if not t:
            continue
        if transform:
            t = transform(t)
        if keep is None or keep(t):
            out.add(t)
    return sorted(out)


def main():
    accs = pd.Series([l.strip() for l in open(ACC_LIST) if l.strip()], name="accession")
    assert accs.is_unique
    df = pd.DataFrame({"accession": accs})

    u = pd.read_parquet(UNIPROT, columns=["Entry", "Pfam", "SUPFAM", "Gene3D", "PANTHER", "eggNOG"])
    u = u.rename(columns={"Entry": "accession"})
    u["panther"] = u["PANTHER"].map(lambda s: split_ids(s, transform=lambda t: t.split(":")[0]))
    is_cog = lambda t: t.startswith("COG") or t.startswith("KOG")
    u["eggnog_cog"] = u["eggNOG"].map(lambda s: split_ids(s, keep=is_cog))
    u["eggnog_enog"] = u["eggNOG"].map(lambda s: split_ids(s, keep=lambda t: not is_cog(t)))
    u["pfam"] = u["Pfam"].map(split_ids)
    u["supfam"] = u["SUPFAM"].map(split_ids)
    u["gene3d"] = u["Gene3D"].map(split_ids)

    clans = pd.read_csv(PFAM_CLANS, sep="\t", header=None, usecols=[0, 1], names=["fam", "clan"])
    fam2clan = dict(zip(clans.fam, clans.clan.fillna("")))
    u["pfam_clan"] = u["pfam"].map(lambda fs: sorted({fam2clan[f] for f in fs if fam2clan.get(f)}))
    u["pfam_clan_or_fam"] = u["pfam"].map(lambda fs: sorted({fam2clan.get(f) or f for f in fs}))
    n_unknown = len({f for fs in u["pfam"] for f in fs} - set(fam2clan))
    print(f"Pfam ids in UniProt not in Pfam-A.clans.tsv: {n_unknown}")
    cols = ["panther", "eggnog_cog", "eggnog_enog", "pfam", "pfam_clan", "pfam_clan_or_fam", "supfam", "gene3d"]
    u = u[["accession"] + cols]
    u["has_uniprot_annot"] = True
    df = df.merge(u, on="accession", how="left")

    clu = pd.read_csv(AFDB_CLU, sep="\t", header=None, names=["afdb_cluster", "accession", "afdb_cluster_flag", "taxid"])
    # 9,053 atlas accessions appear under >1 repId (and as repeated rows) in the v6 cluster file -> keep the set
    g = clu.groupby("accession")
    clu = pd.DataFrame({"afdb_cluster": g["afdb_cluster"].agg(lambda x: sorted(set(x))),
                        "afdb_cluster_flag": g["afdb_cluster_flag"].min()}).reset_index()
    print(f"accessions with >1 AFDB cluster rep: {int((clu.afdb_cluster.map(len) > 1).sum())}")
    df = df.merge(clu, on="accession", how="left")

    e = pd.read_csv(ECOD, sep="\t", dtype=str, keep_default_na=False)
    e = e[e.unp_acc.isin(set(accs))]
    e[["uid", "domain_id", "proteome", "unp_acc", "range", "domain_type", "a_id", "x_id", "h_id", "t_id",
       "a_name", "x_name", "h_name", "t_name"]].rename(columns={"unp_acc": "accession"}).to_parquet(OUT_ECOD, index=False)
    good = e[e.domain_type == "good_domain"]
    agg = lambda d, c: d[d[c] != ""].groupby("unp_acc")[c].agg(lambda x: sorted(set(x)))
    ecod = pd.DataFrame({
        "ecod_x_good": agg(good, "x_id"), "ecod_h_good": agg(good, "h_id"),
        "ecod_t_good": agg(good, "t_id"), "ecod_h_any": agg(e, "h_id"),
    })
    ecod.index.name = "accession"
    ecod = ecod.reset_index()
    ecod["has_ecod_entry"] = True
    df = df.merge(ecod, on="accession", how="left")

    list_cols = cols + ["afdb_cluster", "ecod_x_good", "ecod_h_good", "ecod_t_good", "ecod_h_any"]
    for c in list_cols:
        df[c] = df[c].map(lambda v: list(v) if isinstance(v, (list, tuple)) or hasattr(v, "__len__") and not isinstance(v, str) else [])
    for c in ["has_uniprot_annot", "has_ecod_entry"]:
        df[c] = df[c].fillna(False).astype(bool)
    df["afdb_cluster_flag"] = df["afdb_cluster_flag"].astype("Int8")
    df.to_parquet(OUT, index=False)

    n = len(df)
    print(f"rows {n}")
    for c in list_cols:
        k = int((df[c].map(len) > 0).sum())
        print(f"  {c:18s} {k:7d} {100 * k / n:5.1f}%")
    for c in ["has_uniprot_annot", "has_ecod_entry"]:
        k = int(df[c].sum())
        print(f"  {c:18s} {k:7d} {100 * k / n:5.1f}%")


if __name__ == "__main__":
    main()
