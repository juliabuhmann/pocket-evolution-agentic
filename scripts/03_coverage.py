"""Coverage of the 453k atlas accessions by each annotation layer. Writes data/derived/coverage.tsv and prints it.
Run after 00, 01, 02. First attempt, not yet manually verified."""
import glob, gzip, os, re, subprocess
import pandas as pd
R = "data/raw"; D = "data/derived"
atlas = pd.read_csv(f"{D}/atlas_accessions.tsv", sep="\t")
A = set(atlas.accession); N = len(A)
rows = []
def add(layer, n, note=""): rows.append((layer, n, round(100 * n / N, 2), note)); print(rows[-1], flush=True)

# 1. FASTA
seq = set()
for f in glob.glob(f"{R}/uniprot/fasta/*.fasta.gz"):
    with gzip.open(f, "rt") as h:
        for l in h:
            if l[0] == ">": seq.add(l.split("|")[1])
add("UniProt ref-proteome FASTA", len(A & seq), f"fasta entries total {len(seq)}")
# 2. annotation table
ann = pd.concat((pd.read_csv(f, sep="\t", dtype=str) for f in sorted(glob.glob(f"{R}/uniprot/annot/*.tsv.gz"))))
ann = ann[ann.Entry.isin(A)]
add("UniProt annot table rows", len(ann), f"reviewed={int((ann.Reviewed=='reviewed').sum())}")
for col in ann.columns:
    if col in ("Entry", "Entry Name", "Reviewed", "Protein names", "Length", "Organism (ID)", "Gene Names (primary)"): continue
    add(f"UniProt: {col}", int(ann[col].notna().sum()))
chebi = ann["Binding site"].fillna("").str.contains("ChEBI:CHEBI")
add("UniProt: binding site with ChEBI ligand", int(chebi.sum()))
ann.to_parquet(f"{D}/uniprot_annot_atlas.parquet")
# 3. SIFTS / BioLiP
sf = pd.read_csv(f"{R}/sifts/uniprot_pdb.tsv.gz", sep="\t", skiprows=1)
add("SIFTS: has PDB entry", len(A & set(sf.SP_PRIMARY)))
bl = pd.read_csv(f"{R}/biolip/BioLiP.txt.gz", sep="\t", header=None, usecols=[0, 4, 17], dtype=str)
bl.columns = ["pdb", "lig", "uniprot"]
add("BioLiP2: has ligand site (any ligand type)", len(A & set(bl.uniprot.dropna())), f"BioLiP rows {len(bl)}")
# 4. OMA: mapping OMA entry -> UniProt AC; groups
om = pd.read_csv(f"{R}/oma/oma-uniprot.txt.gz", sep="\t", header=None, names=["oma", "up"], comment="#", dtype=str)
om = om[om.up.isin(A)]
add("OMA: accession has OMA entry", om.up.nunique())
omaset = set(om.oma)
n_grp = 0; in_grp = set()
with gzip.open(f"{R}/oma/oma-groups.txt.gz", "rt") as h:
    for l in h:
        if l[0] == "#": continue
        m = set(l.rstrip("\n").split("\t")[2:]) & omaset
        if m: in_grp |= m
omg = set(om[om.oma.isin(in_grp)].up)
add("OMA: in an OMA group (strict orthologous group)", len(omg))
sp = pd.read_csv(f"{R}/oma/oma-species.txt", sep="\t", comment="#", dtype=str)
tax = set(atlas.taxid.astype(str))
add("OMA species matching atlas taxids (of 46)", sp.NCBI_Taxon_ID.isin(tax).sum() and len(set(sp.NCBI_Taxon_ID) & tax), "")
# 5. AFDB clusters v6 (subset made by awk: scripts/05_subset_clusters.sh)
cl = pd.read_csv(f"{D}/afdb_clusters_v6_atlas.tsv", sep="\t", header=None, names=["rep", "entry", "flag", "tax"], dtype=str)
add("AFDB clusters v6: accession assigned", cl.entry.nunique(), f"distinct clusters {cl.rep.nunique()}")
# 6. TED
tp = f"{R}/ted/ted_atlas_subset.tsv.gz"
if os.path.exists(tp) and os.path.getsize(tp) > 0:
    cols = ["ted_id","md5","cons","chopping","nres","nseg","plddt","n_hst","n_h","n_s","n_hs","n_t","proteome","cath","cath_level","cath_method","pack","normrg","common","sci","lineage"]
    ted = pd.read_csv(tp, sep="\t", header=None, names=cols, dtype=str)
    ted["acc"] = ted.ted_id.str.split("-").str[1]
    add("TED: >=1 domain", ted.acc.nunique(), f"domains {len(ted)}")
    add("TED: >=1 domain with CATH label", ted[ted.cath != "-"].acc.nunique())
# 7. M-CSA
import json
ms = json.load(open(f"{R}/mcsa/entries.json"))
ids = set()
for e in ms:
    for r in e.get("residues", []):
        for s in r.get("residue_sequences", []): ids.add(s.get("uniprot_id"))
    ids.add(e["reference_uniprot_id"])
add("M-CSA: accession in an M-CSA entry", len(A & ids), f"M-CSA entries {len(ms)}")
pd.DataFrame(rows, columns=["layer", "n_accessions", "pct_of_atlas", "note"]).to_csv(f"{D}/coverage.tsv", sep="\t", index=False)
