"""Fetch UniProt reference-proteome FASTAs and annotation TSVs (gzip) for the 46 tier-1 proteomes.
Source: UniProt REST /uniprotkb/stream (query proteome:<UP id>), current release at fetch time.
Proteome IDs come from data/derived/proteomes.tsv (made by 00_atlas_accessions.py).
Outputs: data/raw/uniprot/fasta/<UP>.fasta.gz, data/raw/uniprot/annot/<UP>.tsv.gz, data/raw/uniprot/RELEASE.txt, sha256 manifest.
"""
import gzip, hashlib, os, sys, time
import pandas as pd, requests
from concurrent.futures import ThreadPoolExecutor
BASE = "https://rest.uniprot.org/uniprotkb/stream"
FIELDS = ["accession", "id", "reviewed", "gene_primary", "protein_name", "organism_id", "length",
          "ec", "xref_pfam", "xref_interpro", "xref_gene3d", "xref_supfam", "xref_panther", "xref_funfam",
          "xref_pdb", "ft_binding", "ft_act_site", "cc_cofactor", "go_id",
          "xref_oma", "xref_orthodb", "xref_eggnog", "xref_hogenom"]
OUT = "data/raw/uniprot"
def fetch(up, kind):
    path = f"{OUT}/{kind}/{up}.{'fasta' if kind=='fasta' else 'tsv'}.gz"
    if os.path.exists(path): return path
    params = {"query": f"proteome:{up}", "format": "fasta" if kind == "fasta" else "tsv", "compressed": "false"}
    if kind == "annot": params["fields"] = ",".join(FIELDS)
    for attempt in range(5):
        try:
            r = requests.get(BASE, params=params, stream=True, timeout=600)
            r.raise_for_status()
            rel = r.headers.get("X-UniProt-Release", "?")
            tmp = path + ".part"
            with gzip.open(tmp, "wb") as f:
                for chunk in r.iter_content(1 << 20): f.write(chunk)
            os.rename(tmp, path)
            with open(f"{OUT}/RELEASE.txt", "a") as f: f.write(f"{up}\t{kind}\t{rel}\n")
            return path
        except Exception as e:
            print(up, kind, "retry", attempt, e, file=sys.stderr); time.sleep(10 * (attempt + 1))
    raise RuntimeError(f"failed {up} {kind}")
if __name__ == "__main__":
    for k in ("fasta", "annot"): os.makedirs(f"{OUT}/{k}", exist_ok=True)
    ups = pd.read_csv("data/derived/proteomes.tsv", sep="\t").proteome.tolist()
    jobs = [(u, k) for u in ups for k in ("fasta", "annot")]
    with ThreadPoolExecutor(3) as ex: list(ex.map(lambda a: fetch(*a), jobs))
    with open(f"{OUT}/sha256.txt", "w") as f:
        for k in ("fasta", "annot"):
            for u in ups:
                p = f"{OUT}/{k}/{u}.{'fasta' if k=='fasta' else 'tsv'}.gz"
                f.write(f"{hashlib.sha256(open(p,'rb').read()).hexdigest()}  {p}\n")
    print("done")
