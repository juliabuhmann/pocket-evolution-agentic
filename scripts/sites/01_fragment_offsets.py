#!/usr/bin/env python
"""Per-fragment numbering offsets (model auth_seq_id -> UniProt position) for multi-fragment AFDB v6 proteins.

Status: first attempt. Source: `_struct_ref_seq` of each model file (POCKETOME.md §3: fragment > 1 numbering is
model-local). Every fragment of every accession with > 1 fragment (data/ancestra/inputs/proteins.tsv) is read.
Check per fragment: the model sequence equals the AFDB v6 full sequence (Ancestra FASTA, CRC64-verified against
UniProt) at the mapped window.

Output: data/derived/fragment_offsets.tsv (accession, fragment, offset, db_align_beg, db_align_end, model_len,
window_seq_ok).
  python scripts/sites/01_fragment_offsets.py
"""
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
from common import (DERIVED, MAX_WORKERS, PROTEINS_TSV, V6_FASTA_GLOB, model_name, model_ref,  # noqa: E402
                    offset_of, read_fasta_glob, read_model, tar_for_proteome)


def one(args):
    acc, proteome, nfrag = args
    tar = tar_for_proteome(proteome)
    out = []
    for f in range(1, nfrag + 1):
        r = model_ref(read_model(tar, model_name(acc, f)))
        assert r["accession"] == acc, (acc, f, r["accession"])
        out.append({"accession": acc, "fragment": f, "offset": offset_of(r), "db_align_beg": r["db_align_beg"],
                    "db_align_end": r["db_align_end"], "model_len": len(r["model_seq"]), "model_seq": r["model_seq"]})
    return out


def main():
    prot = pd.read_csv(PROTEINS_TSV, sep="\t")
    multi = prot[prot.n_fragments > 1]
    jobs = list(zip(multi.accession, multi.proteome, multi.n_fragments))
    rows = []
    with ProcessPoolExecutor(min(MAX_WORKERS, 8)) as ex:
        for r in ex.map(one, jobs, chunksize=4):
            rows += r
    df = pd.DataFrame(rows)
    v6 = read_fasta_glob(V6_FASTA_GLOB)
    df["window_seq_ok"] = [v6[a][o:o + len(s)] == s for a, o, s in zip(df.accession, df.offset, df.model_seq)]
    df = df.drop(columns="model_seq")
    os.makedirs(DERIVED, exist_ok=True)
    df.to_csv(f"{DERIVED}/fragment_offsets.tsv", sep="\t", index=False)
    print(f"{len(multi)} multi-fragment proteins, {len(df)} fragments; window_seq_ok "
          f"{df.window_seq_ok.sum()}/{len(df)}; offsets range {df.offset.min()}..{df.offset.max()}")


if __name__ == "__main__":
    main()
