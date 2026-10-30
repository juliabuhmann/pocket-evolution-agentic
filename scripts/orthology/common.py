"""Shared helpers for scripts/orthology/: paths, guide-tree parsing, NCBI taxonomy, OrthoXML streaming.

Status: first attempt; behaviour covered only by the toy tests in scripts/orthology/tests/ and by the
consistency checks printed by build_orthology_tables.py (pair set == Ancestra pairs.tsv).

Parameters come from the frozen PREREG.md table (via scripts/sites/common.prereg_params), not re-typed here.
"""
import os
import re
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
P = lambda *a: os.path.join(ROOT, *a)  # noqa: E731


def _load_sites_common():
    """scripts/sites/common.py holds prereg_params (single source of truth for PREREG numbers); loaded under a
    distinct module name because this file is also called common.py."""
    import importlib.util
    spec = importlib.util.spec_from_file_location("sites_common", P("scripts", "sites", "common.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


prereg_params = _load_sites_common().prereg_params

ANCESTRA_RUN = P("data", "ancestra", "run_accurate")
ANCESTRA_EXAMPLE = P("repos", "ancestra-mvp-ai", "example", "out", "accurate")
TAXDUMP = P("data", "raw", "ncbi_taxdump")
DERIVED = P("data", "derived")
PROTEINS_TSV = P("data", "ancestra", "inputs", "proteins.tsv")

OX_NS = "{http://orthoXML.org/2011/}"
# Leaf names of the guide tree follow Ancestra's 'qfo' naming: UPxxxxxxxxx_<taxid>
QFO_LEAF_RE = re.compile(r"^UP\d+_(\d+)$")

# Standard NCBI ranks, most specific first; used to name a "major" rank for an LCA node that has rank
# 'clade' / 'no rank' (first ancestor-or-self with one of these ranks).
MAJOR_RANKS = ["species", "genus", "family", "order", "class", "phylum", "kingdom", "superkingdom", "domain"]


# ----------------------------------------------------------------------------------------------------
# Guide tree
# ----------------------------------------------------------------------------------------------------
class GuideTree:
    """Rooted guide tree with integer node ids, parent array, depth, leaf sets.

    Node labels are stripped of quotes. LCA via parent pointers (the tree has ~100 nodes)."""

    def __init__(self, newick: str):
        self.names, self.parent = [], []
        self._parse(newick.strip().rstrip(";"))
        n = len(self.names)
        self.parent = np.asarray(self.parent, dtype=np.int64)
        self.children = [[] for _ in range(n)]
        for i, p in enumerate(self.parent):
            if p >= 0:
                self.children[p].append(i)
        self.is_leaf = np.array([not c for c in self.children])
        self.depth = np.zeros(n, dtype=np.int64)
        for i in range(n):  # parents are created before children in _parse
            if self.parent[i] >= 0:
                self.depth[i] = self.depth[self.parent[i]] + 1
        self.index = {nm: i for i, nm in enumerate(self.names) if nm}
        self.root = int(np.where(self.parent < 0)[0][0])
        self.leaves = [i for i in range(n) if self.is_leaf[i]]
        self.anc = [self._ancestors(i) for i in range(n)]  # ancestor-or-self chain, leaf -> root

    def _parse(self, s: str):
        # iterative newick parser; labels after ')' or as leaf tokens; branch lengths ignored
        stack, cur, i = [], None, 0
        tok = re.compile(r"\s*('(?:[^']|'')*'|[^,():;]+)?(?::[^,();]*)?")
        def new(parent):
            self.names.append("")
            self.parent.append(parent)
            return len(self.names) - 1
        cur = new(-1)
        while i < len(s):
            c = s[i]
            if c == "(":
                stack.append(cur)
                cur = new(cur)
                i += 1
            elif c == ",":
                cur = new(stack[-1])
                i += 1
            elif c == ")":
                cur = stack.pop()
                i += 1
                m = tok.match(s, i)
                if m.group(1):
                    self.names[cur] = m.group(1).strip().strip("'")
                i = m.end()
            else:
                m = tok.match(s, i)
                if m.group(1):
                    self.names[cur] = m.group(1).strip().strip("'")
                i = max(m.end(), i + 1)

    def _ancestors(self, i):
        out = []
        while i >= 0:
            out.append(i)
            i = int(self.parent[i])
        return out

    def lca(self, a: int, b: int) -> int:
        sa = set(self.anc[a])
        for x in self.anc[b]:
            if x in sa:
                return x
        raise ValueError("no common ancestor")

    def lca_many(self, nodes) -> int:
        nodes = list(nodes)
        x = nodes[0]
        for y in nodes[1:]:
            x = self.lca(x, y)
        return x

    def leaf_set(self, i):
        return [x for x in self.leaves if i in self.anc[x]]


def read_guide_tree(path: str) -> GuideTree:
    return GuideTree(open(path).read())


# ----------------------------------------------------------------------------------------------------
# NCBI taxonomy (only parent + rank + scientific name of the lineages needed)
# ----------------------------------------------------------------------------------------------------
def load_ncbi_lineages(taxids, taxdump: str = TAXDUMP):
    """Return (parent: dict, rank: dict, name: dict) restricted to the lineages of `taxids`.

    Reads nodes.dmp / names.dmp / merged.dmp from the pinned taxdump (data/raw/ncbi_taxdump/SOURCE.tsv)."""
    nodes = pd.read_csv(os.path.join(taxdump, "nodes.dmp"), sep="|", header=None, usecols=[0, 1, 2],
                        names=["tax", "parent", "rank"], dtype={"tax": np.int64, "parent": np.int64, "rank": str},
                        engine="c")
    nodes["rank"] = nodes["rank"].str.strip()
    parent = dict(zip(nodes.tax.to_numpy(), nodes.parent.to_numpy()))
    rank_all = dict(zip(nodes.tax.to_numpy(), nodes["rank"].to_numpy()))
    merged = {}
    mp = os.path.join(taxdump, "merged.dmp")
    if os.path.exists(mp):
        m = pd.read_csv(mp, sep="|", header=None, usecols=[0, 1], names=["old", "new"])
        merged = dict(zip(m.old, m.new))
    need, lineage = set(), {}
    for t in taxids:
        t = merged.get(int(t), int(t))
        lin = [t]
        while parent[lin[-1]] != lin[-1]:
            lin.append(int(parent[lin[-1]]))
        lineage[int(t)] = lin
        need.update(lin)
    names = {}
    for chunk in pd.read_csv(os.path.join(taxdump, "names.dmp"), sep="|", header=None, usecols=[0, 1, 3],
                             names=["tax", "name", "cls"], chunksize=2_000_000, quoting=3):
        chunk = chunk[chunk.tax.isin(need)]
        chunk = chunk[chunk.cls.str.strip() == "scientific name"]
        names.update(zip(chunk.tax, chunk.name.str.strip()))
    rank = {t: rank_all[t] for t in need}
    return lineage, rank, names, merged


def annotate_guide_nodes(tree: GuideTree, leaf_taxid: dict, taxdump: str = TAXDUMP) -> pd.DataFrame:
    """One row per guide-tree node: NCBI LCA taxid of its leaves, rank, major rank, name.

    leaf_taxid: guide leaf name -> NCBI taxid. Returns columns
    node, name, depth, n_leaves, ncbi_taxid, ncbi_name, ncbi_rank, ncbi_major_rank, name_matches."""
    lineage, rank, names, merged = load_ncbi_lineages(leaf_taxid.values(), taxdump)
    rows = []
    for i, nm in enumerate(tree.names):
        leaves = tree.leaf_set(i)
        lins = [lineage[merged.get(int(leaf_taxid[tree.names[x]]), int(leaf_taxid[tree.names[x]]))]
                for x in leaves]
        common = set(lins[0]).intersection(*map(set, lins[1:])) if len(lins) > 1 else set(lins[0])
        lca = next(t for t in lins[0] if t in common)
        major = next((rank[t] for t in lineage_from(lins[0], lca) if rank[t] in MAJOR_RANKS), "root")
        rows.append(dict(node=i, name=nm, depth=int(tree.depth[i]), n_leaves=len(leaves), ncbi_taxid=int(lca),
                         ncbi_name=names.get(lca, ""), ncbi_rank=rank[lca], ncbi_major_rank=major,
                         name_matches=(nm == names.get(lca, "")) or bool(tree.is_leaf[i])))
    return pd.DataFrame(rows)


# Ranks from general to specific for the "split rank" of a species pair (item 8: phylum-level split or deeper).
SPLIT_RANKS = [("domain", "superkingdom"), ("kingdom",), ("phylum",), ("class",), ("order",), ("family",),
               ("genus",), ("species",)]


def split_rank(lin_a, lin_b, rank: dict) -> str:
    """Most general standard rank at which the two lineages (leaf -> root taxid lists) have different taxa,
    e.g. human/fly -> 'phylum', yeast/Arabidopsis -> 'kingdom', human/mouse -> 'order'. Ranks missing on either
    side are skipped. Returns 'none' if no standard rank differs."""
    for rs in SPLIT_RANKS:
        ta = next((t for t in lin_a if rank.get(t) in rs), None)
        tb = next((t for t in lin_b if rank.get(t) in rs), None)
        if ta is not None and tb is not None and ta != tb:
            return rs[0]
    return "none"


def lineage_from(lin, start):
    """Sub-lineage of `lin` (leaf -> root list) from `start` upwards."""
    return lin[lin.index(start):]


# ----------------------------------------------------------------------------------------------------
# OrthoXML streaming
# ----------------------------------------------------------------------------------------------------
class Grp:
    __slots__ = ("id", "kind", "level", "children", "genes")

    def __init__(self, gid, kind, level):
        self.id, self.kind, self.level, self.children, self.genes = gid, kind, level, [], []


def iter_orthoxml(path: str):
    """Stream an OrthoXML file. Yields ('species', name, [(xml_gene_id, protId), ...]) for each species,
    then ('group', Grp) for each top-level group (ortholog or paralog), children as nested Grp / int gene ids.
    Elements are cleared after use, so memory stays proportional to one top-level group."""
    ctx = ET.iterparse(path, events=("start", "end"))
    depth_in_groups = 0
    stack = []
    in_groups = False
    sp_name = None
    sp_genes = []
    for ev, el in ctx:
        tag = el.tag.replace(OX_NS, "")
        if ev == "start":
            if tag == "species":
                sp_name, sp_genes = el.get("name"), []
            elif tag == "groups":
                in_groups = True
            elif in_groups and tag in ("orthologGroup", "paralogGroup"):
                g = Grp(el.get("id"), "ortholog" if tag == "orthologGroup" else "paralog", None)
                if stack:
                    stack[-1].children.append(g)
                stack.append(g)
            continue
        # end events
        if tag == "gene" and not in_groups:
            sp_genes.append((int(el.get("id")), el.get("protId")))
        elif tag == "species":
            yield ("species", sp_name, sp_genes)
            el.clear()
        elif in_groups and tag == "property" and stack and el.get("name") == "TaxRange":
            stack[-1].level = el.get("value").strip("'")
        elif in_groups and tag == "geneRef" and stack:
            stack[-1].children.append(int(el.get("id")))
        elif in_groups and tag in ("orthologGroup", "paralogGroup"):
            g = stack.pop()
            if not stack:
                yield ("group", g)
                el.clear()
