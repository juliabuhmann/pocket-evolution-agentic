#!/usr/bin/env python
"""Join / key audit of the site tables (DESIGN §5). Exits non-zero on any failure; writes
results/sites/audit_joins.tsv (check, ok, detail)."""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from common import DERIVED, P, POCKET_META  # noqa: E402

OUT = P("results", "sites", "audit_joins.tsv")


def main():
    res = []
    chk = lambda name, ok, detail="": res.append((name, bool(ok), detail))  # noqa: E731
    s = pd.read_parquet(f"{DERIVED}/sites.parquet")
    n_pockets = pd.read_parquet(POCKET_META, columns=["accession"]).shape[0]
    acc = pd.read_parquet(POCKET_META, columns=["accession"]).accession.to_numpy()
    chk("sites.site_id unique", s.site_id.is_unique)
    rows = np.concatenate(s.member_rows.map(np.asarray).to_numpy())
    chk("every pocket row in exactly one site", len(rows) == n_pockets and len(np.unique(rows)) == n_pockets,
        f"{len(rows)} member rows, {len(np.unique(rows))} unique, {n_pockets} pockets")
    chk("rep_row is a member", all(r in m for r, m in zip(s.rep_row, s.member_rows)))
    chk("member accession == site accession", all((acc[np.asarray(m)] == a).all()
                                                  for a, m in zip(s.accession, s.member_rows)))
    chk("n_res == len(residues)", (s.n_res == s.residues.map(len)).all())
    for f, key in [("site_domains.parquet", "site_id"), ("site_labels.parquet", "site_id")]:
        t = pd.read_parquet(f"{DERIVED}/{f}")
        chk(f"{f} key unique", t[key].is_unique)
        chk(f"{f} 1:1 with sites", len(t) == len(s) and set(t[key]) == set(s.site_id))
        m = s[["site_id", "accession"]].merge(t[["site_id", "accession"]], on="site_id", suffixes=("", "_t"))
        chk(f"{f} accession agrees", (m.accession == m.accession_t).all())
    sl = pd.read_parquet(f"{DERIVED}/site_ligands.parquet")
    chk("site_ligands (site_id, source, ligand_key) unique", not sl.duplicated(["site_id", "source", "ligand_key"]).any())
    chk("site_ligands site_id subset of sites", set(sl.site_id) <= set(s.site_id))
    lc = pd.read_csv(P("data", "ligand_classes.tsv"), sep="\t", dtype={"key": str})
    chk("ligand_classes (key_type, key) unique", not lc.duplicated(["key_type", "key"]).any())
    fo = pd.read_csv(f"{DERIVED}/fragment_offsets.tsv", sep="\t")
    chk("fragment_offsets (accession, fragment) unique", not fo.duplicated(["accession", "fragment"]).any())
    tc = pd.read_csv(f"{DERIVED}/ted_consistency.tsv", sep="\t")
    chk("ted_consistency accession unique", tc.accession.is_unique)
    d = pd.DataFrame(res, columns=["check", "ok", "detail"])
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    d.to_csv(OUT, sep="\t", index=False)
    print(d.to_string(index=False))
    sys.exit(0 if d.ok.all() else 1)


if __name__ == "__main__":
    main()
