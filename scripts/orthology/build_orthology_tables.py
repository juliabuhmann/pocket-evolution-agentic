#!/usr/bin/env python
"""Build the protein-level orthology tables from an Ancestra run (OrthoXML + stage files).

Inputs (all inside --run, an `ancestra run --out` directory):
  hogs.orthoxml                    nested HOGs (ortholog/paralog groups, TaxRange = guide-tree node name)
  pairs.tsv                        Ancestra's own flattened ortholog pairs (used only as a consistency check)
  stages/input/genes.tsv           gid -> protein (accession) -> species (guide leaf name)
  stages/input/guide_tree.nwk      guide tree (NCBI-induced subtree, internal nodes named by NCBI sci. name)
  stages/scores/families_final.npy root family per gid (S0 families after rescue) = "Ancestra root family"
  stages/scores/scores.npz         within-family pairwise alignment scores (bits, pident, self_bits)
NCBI taxonomy: --taxdump (pinned dump, data/raw/ncbi_taxdump/SOURCE.tsv); skipped when leaves carry no taxid
(e.g. the Ancestra toy example).

Outputs (--out, default data/derived):
  hog_table.parquet        one row per Ancestra input protein: accession, gid, species, taxid, root_family,
                           root_family_size, root_hog, and hog__<level> = HOG id containing the protein at each
                           internal guide-tree level (null = singleton at that level). HOG-at-level rule follows
                           ancestra.orthoxml.hogs_at_level: outermost orthologGroup with level at/below X, or
                           paralogGroup whose species MRCA is strictly below X.
  ortholog_pairs.parquet   every ortholog pair (QfO flattening: pair induced at its deepest common
                           orthologGroup, different species), with species pair, LCA level (guide node + NCBI
                           taxid/rank), inducing HOG, n_a/n_b (# genes of each species in that HOG), orth_type
                           (1:1 / 1:m / m:m), split_rank (most general NCBI standard rank at
                           which the two species differ; PREREG item 8 uses phylum or deeper) and Ancestra alignment score (bits, bits / min self-bits, pident;
                           NaN when the pair was not aligned).
  orthology_levels.tsv     guide-tree nodes with NCBI annotation and their hog__ column name.
  species_pair_lca.tsv     LCA node / NCBI taxid / rank / split_rank for every species pair.

Status: first attempt; verified only on the Ancestra toy example (see tests/test_tables.py) until the real
run finishes. The pair-set equality check against pairs.tsv is printed at the end of every run.
"""
import argparse
import json
import os
import time

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

from common import (ANCESTRA_RUN, DERIVED, QFO_LEAF_RE, TAXDUMP, Grp, annotate_guide_nodes, iter_orthoxml,
                    load_ncbi_lineages, read_guide_tree, split_rank)

PAIR_FLUSH = 5_000_000  # rows buffered before writing a parquet row group


def dstr(x):
    """Dictionary-encoded string column (explicit string type so all-null columns still encode)."""
    return pa.array(x, type=pa.string()).dictionary_encode()


def hog_col(name: str) -> str:
    return "hog__" + name.replace(" ", "_")


def load_scores(run: str, n_genes: int):
    """Return (sorted pair keys, bits, bits_norm, pident) for the scored within-family pairs."""
    z = np.load(os.path.join(run, "stages", "scores", "scores.npz"))
    q, t = z["q"].astype(np.int64), z["t"].astype(np.int64)
    lo, hi = np.minimum(q, t), np.maximum(q, t)
    key = lo * n_genes + hi
    bits = z["bits"].astype(np.float32)
    selfb = z["self_bits"].astype(np.float32)
    norm = bits / np.maximum(np.minimum(selfb[lo], selfb[hi]), 1e-6)
    order = np.lexsort((-bits, key))  # per key keep the best-scoring direction
    key, bits, norm, pid = key[order], bits[order], norm[order], z["pident"].astype(np.float32)[order]
    first = np.r_[True, key[1:] != key[:-1]]
    return key[first], bits[first], norm[first], pid[first]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", default=ANCESTRA_RUN)
    ap.add_argument("--out", default=DERIVED)
    ap.add_argument("--taxdump", default=TAXDUMP)
    ap.add_argument("--orthoxml", default=None, help="default <run>/hogs.orthoxml")
    a = ap.parse_args()
    t0 = time.time()
    os.makedirs(a.out, exist_ok=True)

    genes = pd.read_csv(os.path.join(a.run, "stages", "input", "genes.tsv"), sep="\t")
    genes = genes.rename(columns={"#gid": "gid"})
    assert (genes.gid.to_numpy() == np.arange(len(genes))).all()
    N = len(genes)
    tree = read_guide_tree(os.path.join(a.run, "stages", "input", "guide_tree.nwk"))
    leaf_node = {tree.names[i]: i for i in tree.leaves}
    sp_names = sorted(genes.species.unique())
    assert set(sp_names) <= set(leaf_node), "genes.tsv species missing from guide tree"
    sp_node = genes.species.map(leaf_node).to_numpy()  # guide node of each gene's species
    internal = [i for i in range(len(tree.names)) if not tree.is_leaf[i]]

    # NCBI annotation of guide nodes (only when leaves are UPxxxx_<taxid>)
    leaf_taxid = {tree.names[i]: int(m.group(1)) for i in tree.leaves if (m := QFO_LEAF_RE.match(tree.names[i]))}
    if len(leaf_taxid) == len(tree.leaves):
        levels = annotate_guide_nodes(tree, leaf_taxid, a.taxdump)
    else:
        levels = pd.DataFrame(dict(node=range(len(tree.names)), name=tree.names, depth=tree.depth,
                                   n_leaves=[len(tree.leaf_set(i)) for i in range(len(tree.names))]))
        for c in ("ncbi_taxid", "ncbi_name", "ncbi_rank", "ncbi_major_rank"):
            levels[c] = None
        levels["name_matches"] = None
    levels["is_leaf"] = tree.is_leaf
    levels["hog_column"] = [None if tree.is_leaf[i] else hog_col(tree.names[i] or f"node{i}")
                            for i in range(len(tree.names))]
    levels.to_csv(os.path.join(a.out, "orthology_levels.tsv"), sep="\t", index=False)
    if levels.name_matches.notna().any():
        bad = levels[(~levels.is_leaf) & (levels.name_matches == False)]  # noqa: E712
        print(f"[levels] {len(internal)} internal nodes; name != NCBI LCA name for {len(bad)}: "
              f"{bad[['name', 'ncbi_name']].values.tolist()[:10]}")

    # species pair LCA table
    rows = []
    for i, s in enumerate(sp_names):
        for t in sp_names[i + 1:]:
            l = tree.lca(leaf_node[s], leaf_node[t])
            rows.append(dict(species_a=s, species_b=t, lca_node=l, lca_name=tree.names[l]))
    if len(leaf_taxid) == len(tree.leaves):
        lineage, rank, _, merged = load_ncbi_lineages(leaf_taxid.values(), a.taxdump)
        lin = lambda s: lineage[merged.get(leaf_taxid[s], leaf_taxid[s])]  # noqa: E731
        for r in rows:
            r["split_rank"] = split_rank(lin(r["species_a"]), lin(r["species_b"]), rank)
    else:
        for r in rows:
            r["split_rank"] = None
    spl = pd.DataFrame(rows).merge(levels[["node", "ncbi_taxid", "ncbi_rank", "ncbi_major_rank"]],
                                   left_on="lca_node", right_on="node", how="left").drop(columns="node")
    spl.to_csv(os.path.join(a.out, "species_pair_lca.tsv"), sep="\t", index=False)

    # per-node lookups for pair annotation
    node_name = np.array(tree.names, dtype=object)
    node_taxid = levels.ncbi_taxid.to_numpy()
    node_rank = levels.ncbi_rank.to_numpy()
    sp_taxid = np.array([leaf_taxid.get(s, -1) for s in sp_names], dtype=np.int64)
    sp_index = {s: i for i, s in enumerate(sp_names)}
    gene_sp = genes.species.map(sp_index).to_numpy().astype(np.int16)
    split_mat = np.full((len(sp_names), len(sp_names)), None, dtype=object)
    for r in spl.itertuples():
        i, j = sp_index[r.species_a], sp_index[r.species_b]
        split_mat[i, j] = split_mat[j, i] = r.split_rank

    fam = np.load(os.path.join(a.run, "stages", "scores", "families_final.npy")).astype(np.int64)
    assert len(fam) == N
    skey, sbits, snorm, spid = load_scores(a.run, N)

    # HOG matrix: H[gid, internal node] = group code; -1 = none
    col_of_node = {n: k for k, n in enumerate(internal)}
    H = np.full((N, len(internal)), -1, dtype=np.int32)
    group_ids: list[str] = []
    root_hog = np.full(N, -1, dtype=np.int32)

    writer = None
    out_pairs = os.path.join(a.out, "ortholog_pairs.parquet")
    buf = {k: [] for k in ("a", "b", "lvl", "hog", "na", "nb")}
    n_pairs = 0
    n_buf = [0]  # rows currently buffered
    level_unknown = 0

    def flush(final=False):
        nonlocal writer, n_pairs
        if not buf["a"] or (not final and n_buf[0] < PAIR_FLUSH):
            return
        n_buf[0] = 0
        ga = np.concatenate(buf["a"]); gb = np.concatenate(buf["b"])
        lv = np.concatenate(buf["lvl"]); hg = np.concatenate(buf["hog"])
        na = np.concatenate(buf["na"]); nb = np.concatenate(buf["nb"])
        for k in buf:
            buf[k].clear()
        key = ga.astype(np.int64) * N + gb
        pos = np.searchsorted(skey, key)
        pos = np.clip(pos, 0, max(len(skey) - 1, 0))
        hit = (skey[pos] == key) if len(skey) else np.zeros(len(key), bool)
        bits = np.where(hit, sbits[pos], np.nan).astype(np.float32)
        norm = np.where(hit, snorm[pos], np.nan).astype(np.float32)
        pid = np.where(hit, spid[pos], np.nan).astype(np.float32)
        otype = np.where((na == 1) & (nb == 1), "1:1", np.where((na == 1) | (nb == 1), "1:m", "m:m"))
        spa, spb = gene_sp[ga], gene_sp[gb]
        tbl = pa.table({
            "gid_a": pa.array(ga, pa.int32()), "gid_b": pa.array(gb, pa.int32()),
            "acc_a": dstr(genes.protein.to_numpy()[ga]),
            "acc_b": dstr(genes.protein.to_numpy()[gb]),
            "taxid_a": pa.array(sp_taxid[spa]), "taxid_b": pa.array(sp_taxid[spb]),
            "species_a": dstr(np.array(sp_names, dtype=object)[spa]),
            "species_b": dstr(np.array(sp_names, dtype=object)[spb]),
            "lca_node": pa.array(lv, pa.int16()),
            "lca_level": dstr(node_name[lv]),
            "lca_taxid": pa.array(pd.array(node_taxid[lv], dtype="Int64")),
            "lca_rank": dstr(node_rank[lv].astype(object)),
            "split_rank": dstr(split_mat[spa, spb]),
            "hog_id": dstr(np.array(group_ids, dtype=object)[hg]),
            "n_a": pa.array(na, pa.int32()), "n_b": pa.array(nb, pa.int32()),
            "orth_type": dstr(otype.astype(object)),
            "bits": bits, "bits_norm": norm, "pident": pid,
        })
        if writer is None:
            writer = pq.ParquetWriter(out_pairs, tbl.schema, compression="zstd")
        writer.write_table(tbl.cast(writer.schema) if tbl.schema != writer.schema else tbl)
        n_pairs += len(ga)

    xml_gid: dict[int, int] = {}
    prot2gid = dict(zip(genes.protein, genes.gid))
    ox = a.orthoxml or os.path.join(a.run, "hogs.orthoxml")
    n_top = 0
    for item in iter_orthoxml(ox):
        if item[0] == "species":
            for xid, prot in item[2]:
                xml_gid[xid] = prot2gid[prot]
            continue
        top: Grp = item[1]
        n_top += 1
        top_code = len(group_ids)
        # post-order: gene arrays per group
        order, stack = [], [top]
        while stack:
            g = stack.pop()
            order.append(g)
            stack.extend(c for c in g.children if isinstance(c, Grp))
        gene_arr = {}
        for g in reversed(order):
            parts = [gene_arr[id(c)] if isinstance(c, Grp) else np.array([xml_gid[c]], np.int64)
                     for c in g.children]
            gene_arr[id(g)] = np.concatenate(parts) if parts else np.zeros(0, np.int64)
        root_hog[gene_arr[id(top)]] = top_code
        # pre-order: claims + pairs
        stack = [(top, frozenset())]
        while stack:
            g, claimed = stack.pop()
            code = len(group_ids)
            group_ids.append(g.id)
            ga_all = gene_arr[id(g)]
            mrca = tree.lca_many(set(sp_node[ga_all].tolist()))
            if g.kind == "ortholog":
                lvl = tree.index.get(g.level) if g.level else None
                if lvl is None:
                    level_unknown += 1
                    lvl = mrca
                chain = tree.anc[lvl]
            else:
                lvl = mrca
                chain = tree.anc[lvl][1:]
            new = [n for n in chain if n not in claimed and n in col_of_node]
            if new:
                H[np.ix_(ga_all, [col_of_node[n] for n in new])] = code
            claimed = claimed | frozenset(new)
            if g.kind == "ortholog":
                kids = [gene_arr[id(c)] if isinstance(c, Grp) else np.array([xml_gid[c]], np.int64)
                        for c in g.children]
                cnt = np.bincount(gene_sp[ga_all], minlength=len(sp_names))
                for i in range(len(kids)):
                    for j in range(i + 1, len(kids)):
                        x = np.repeat(kids[i], len(kids[j]))
                        y = np.tile(kids[j], len(kids[i]))
                        m = gene_sp[x] != gene_sp[y]
                        if not m.any():
                            continue
                        x, y = x[m], y[m]
                        lo, hi = np.minimum(x, y), np.maximum(x, y)
                        buf["a"].append(lo); buf["b"].append(hi)
                        n_buf[0] += len(lo)
                        buf["lvl"].append(np.full(len(lo), lvl, np.int16))
                        buf["hog"].append(np.full(len(lo), code, np.int64))
                        buf["na"].append(cnt[gene_sp[lo]]); buf["nb"].append(cnt[gene_sp[hi]])
                flush()
            for c in g.children:
                if isinstance(c, Grp):
                    stack.append((c, claimed))
    flush(final=True)
    if writer is not None:
        writer.close()
    print(f"[orthoxml] {n_top} top-level groups, {len(group_ids)} groups, {n_pairs} ortholog pairs, "
          f"{level_unknown} ortholog groups with missing/unknown TaxRange (used species MRCA)")

    # hog table
    gid_arr = np.array(group_ids, dtype=object)
    fam_size = np.bincount(fam)[fam]
    ht = pd.DataFrame({"accession": genes.protein.astype(str), "gid": genes.gid.astype(np.int32),
                       "species": genes.species.astype(str), "taxid": sp_taxid[gene_sp],
                       "root_family": fam, "root_family_size": fam_size,
                       "root_hog": pd.array(np.where(root_hog >= 0, gid_arr[np.maximum(root_hog, 0)], None),
                                            dtype="string")})
    for n, k in col_of_node.items():
        col = H[:, k]
        ht[levels.hog_column[n]] = pd.array(np.where(col >= 0, gid_arr[np.maximum(col, 0)], None), dtype="string")
    ht.to_parquet(os.path.join(a.out, "hog_table.parquet"), index=False)

    # consistency checks
    checks = {"n_proteins": N, "n_ortholog_pairs": int(n_pairs), "n_top_groups": n_top}
    in_hog = root_hog >= 0
    rf = pd.DataFrame({"hog": root_hog[in_hog], "fam": fam[in_hog]}).groupby("hog").fam.nunique()
    checks["top_groups_spanning_>1_family"] = int((rf > 1).sum())
    checks["proteins_in_any_hog"] = int(in_hog.sum())
    pt = os.path.join(a.run, "pairs.tsv")
    if os.path.exists(pt):
        mine = pq.read_table(out_pairs, columns=["gid_a", "gid_b", "lca_level"]).to_pandas() if n_pairs else None
        ref = pd.read_csv(pt, sep="\t", names=["a", "b", "level"], comment="#", dtype=str)
        checks["ancestra_pairs_tsv"] = len(ref)
        if mine is not None and len(ref) <= 50_000_000:
            ra = ref.a.map(prot2gid).to_numpy(np.int64); rb = ref.b.map(prot2gid).to_numpy(np.int64)
            rk = np.sort(np.minimum(ra, rb) * N + np.maximum(ra, rb))
            mk = np.sort(mine.gid_a.to_numpy(np.int64) * N + mine.gid_b.to_numpy(np.int64))
            checks["pair_set_equal_to_pairs_tsv"] = bool(len(rk) == len(mk) and (rk == mk).all())
    json.dump(checks, open(os.path.join(a.out, "orthology_tables_checks.json"), "w"), indent=1)
    print(json.dumps(checks, indent=1))
    print(f"[done] {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
