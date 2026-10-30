"""Write the atlas accession list (tier 1) and proteome table (from AFDB tar names).
Outputs: data/derived/atlas_accessions.tsv (accession, n_pockets, taxid, organism), data/derived/proteomes.tsv
"""
import glob, os, re, sys
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # scripts/
from project_paths import env_path  # noqa: E402  (external data locations; see config/paths.example.env)
ATLAS = env_path("ATLAS_DIR")
TARS = env_path("AFDB_V6_DIR")
OUT = "data/derived"
os.makedirs(OUT, exist_ok=True)
rows = []
for p in sorted(glob.glob(f"{TARS}/UP*_v6.tar")):
    m = re.match(r"(UP\d+)_(\d+)_(\w+)_v6\.tar", os.path.basename(p))
    rows.append(m.groups())
pd.DataFrame(rows, columns=["proteome", "taxid", "mnemonic"]).to_csv(f"{OUT}/proteomes.tsv", sep="\t", index=False)
df = pd.concat((pd.read_parquet(f, columns=["accession", "taxid", "organism"])
                for f in sorted(glob.glob(f"{ATLAS}/pockets/tier1/*.parquet"))))
g = df.groupby("accession").agg(n_pockets=("taxid", "size"), taxid=("taxid", "first"), organism=("organism", "first")).reset_index()
g.to_csv(f"{OUT}/atlas_accessions.tsv", sep="\t", index=False)
print(len(rows), "proteomes;", len(df), "pockets;", len(g), "accessions")
