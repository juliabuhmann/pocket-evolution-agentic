"""Independent re-implementation of A1 headline numbers (verifier; not derived from scripts/a1)."""
import glob, os, sys, random
import numpy as np, pandas as pd, parasail
from multiprocessing import Pool

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))  # project root
OUT = os.path.dirname(os.path.abspath(__file__))
SEED = 0
N_ORTH = 25000          # >= 20,000 requested
N_PARA = 12000          # >= 10,000 requested
JACC = 0.3              # SITE_EQUIV_JACCARD (PREREG)
SHIFT = 20              # shift-by-k control
CEIL_ID = 0.95          # ceiling identity
LENRATIO = 0.8          # post-hoc length-ratio filter
GAP_OPEN, GAP_EXT = 10, 1
NPROC = 8

def read_fasta():
    seqs = {}
    for f in glob.glob(f"{ROOT}/data/ancestra/inputs/proteomes/*.fa"):
        acc = None; buf = []
        for line in open(f):
            if line.startswith(">"):
                if acc: seqs[acc] = "".join(buf)
                acc = line[1:].split()[0]; buf = []
            else: buf.append(line.strip())
        if acc: seqs[acc] = "".join(buf)
    return seqs

S = pd.read_parquet(f"{ROOT}/data/derived/sites.parquet", columns=["site_id", "accession", "residues", "rep_row"])
SITES = {}
for sid, acc, res, rr in zip(S.site_id, S.accession, S.residues, S.rep_row):
    SITES.setdefault(acc, []).append((sid, frozenset(int(x) for x in res), int(rr)))
SEQS = read_fasta()
FP = np.load(f"{ROOT}/data/large/fp16.npy", mmap_mode="r")

def cos(r1, r2):
    a = FP[r1].astype(np.float32); b = FP[r2].astype(np.float32)
    return float(a @ b / (np.linalg.norm(a) * np.linalg.norm(b) + 1e-12))

def align(sa, sb):
    r = parasail.nw_trace_striped_32(sa, sb, GAP_OPEN, GAP_EXT, parasail.blosum62)
    qa, rb = r.traceback.query, r.traceback.ref
    i = j = 0; m = {}; ident = 0
    for x, y in zip(qa, rb):
        if x != "-": i += 1
        if y != "-": j += 1
        if x != "-" and y != "-":
            m[i] = j
            if x == y: ident += 1
    return m, ident / min(len(sa), len(sb))

def query(acc_a, acc_b, m, shift=0):
    out = []
    bsites = SITES[acc_b]
    for sid, res, rr in SITES[acc_a]:
        mapped = {m[r] + shift for r in res if r in m}
        best, bj, bstrict = None, 0.0, 0.0
        for sidb, resb, rrb in bsites:
            inter = len(mapped & resb)
            if not inter: continue
            j = inter / len(mapped | resb)
            js = inter / (len(res) + len(resb) - inter)  # strict: unmapped A residues kept in union
            if j > bj: bj, best = j, (sidb, rrb)
            bstrict = max(bstrict, js)
        out.append((sid, rr, bj, bstrict, best, len(mapped)))
    return out

def work(args):
    kind, a, b, split_rank = args
    sa, sb = SEQS[a], SEQS[b]
    m, ident = align(sa, sb)
    minv = {v: k for k, v in m.items()}
    lr = min(len(sa), len(sb)) / max(len(sa), len(sb))
    rows = []
    for (qa, qb, mm) in ((a, b, m), (b, a, minv)):
        base = query(qa, qb, mm)
        sp = query(qa, qb, mm, +SHIFT); sm = query(qa, qb, mm, -SHIFT)
        for x, p, n in zip(base, sp, sm):
            sid, rr, bj, bs, best, nm = x
            c = cos(rr, best[1]) if (best and bj >= JACC) else np.nan
            rows.append((kind, qa, qb, split_rank, ident, lr, sid, bj, bs, p[2], n[2], c, nm))
    return rows

def main():
    rng = np.random.default_rng(SEED)
    O = pd.read_parquet(f"{ROOT}/data/derived/ortholog_pairs.parquet",
                        columns=["acc_a", "acc_b", "species_a", "species_b", "orth_type", "split_rank", "hog_id"])
    for c in ["acc_a", "acc_b", "species_a", "species_b", "orth_type", "split_rank"]: O[c] = O[c].astype(str)
    has = O.acc_a.isin(SITES.keys()) & O.acc_b.isin(SITES.keys())
    o1 = O[(O.orth_type == "1:1") & has].reset_index(drop=True)
    print("1:1 pairs with sites both sides:", len(o1), flush=True)
    orth = o1.iloc[rng.choice(len(o1), N_ORTH, replace=False)]
    allorth = set(zip(O.acc_a, O.acc_b)) | set(zip(O.acc_b, O.acc_a))
    sp_pairs = set(map(frozenset, zip(O.species_a[O.orth_type == "1:1"], O.species_b[O.orth_type == "1:1"])))
    split_of = {frozenset(k): v for k, v in zip(zip(O.species_a, O.species_b), O.split_rank)}
    H = pd.read_parquet(f"{ROOT}/data/derived/hog_table.parquet", columns=["accession", "species", "root_family"])
    H = H[H.accession.isin(SITES.keys())]
    fam_members = H.groupby("root_family")[["accession", "species"]].apply(lambda d: list(zip(d.accession, d.species))).to_dict()
    fam_members = {f: v for f, v in fam_members.items() if len({s for _, s in v}) > 1}
    prot = [(a, s, f) for f, v in fam_members.items() for a, s in v]
    order = rng.permutation(len(prot))
    seen = set(); para = []
    for idx in order:
        a, sa, f = prot[idx]
        cands = [(b, s) for b, s in fam_members[f] if s != sa]
        b, sb = cands[rng.integers(len(cands))]
        key = (f, frozenset((sa, sb)))
        if key in seen or (a, b) in allorth or frozenset((sa, sb)) not in sp_pairs: continue
        seen.add(key); para.append(("para", a, b, split_of.get(frozenset((sa, sb)), "NA")))
        if len(para) >= N_PARA: break
    tasks = [("orth", a, b, r) for a, b, r in zip(orth.acc_a, orth.acc_b, orth.split_rank)] + para
    print("tasks", len(tasks), flush=True)
    with Pool(NPROC) as p:
        res = [r for chunk in p.imap_unordered(work, tasks, chunksize=50) for r in chunk]
    df = pd.DataFrame(res, columns=["kind", "qacc", "pacc", "split_rank", "ident", "lenratio", "site_id", "bestJ",
                                    "bestJ_strict", "J_plus", "J_minus", "match_cos", "n_mapped"])
    fam = dict(zip(H.accession, H.root_family)); df["fam"] = df.qacc.map(fam)
    df.to_parquet(f"{OUT}/verify_sites.parquet")
    print("done", len(df))

if __name__ == "__main__":
    main()
