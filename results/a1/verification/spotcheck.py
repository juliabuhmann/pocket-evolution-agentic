"""Print 10 random (seed 0) equivalent-site mappings with residue letters for hand inspection."""
import numpy as np, pandas as pd, sys
sys.argv = ["x"]
import verify_a1 as V
df = pd.read_parquet(f"{V.OUT}/verify_sites.parquet")
eq = df[(df.kind == "orth") & (df.bestJ >= V.JACC)].sample(10, random_state=V.SEED)
sid2res = {sid: res for acc, L in V.SITES.items() for sid, res, _ in L}
for _, r in eq.iterrows():
    sa, sb = V.SEQS[r.qacc], V.SEQS[r.pacc]
    m, ident = V.align(sa, sb)
    res = sorted(sid2res[r.site_id])
    # best partner
    best = max(V.SITES[r.pacc], key=lambda t: len({m[x] for x in res if x in m} & t[1]) / max(1, len({m[x] for x in res if x in m} | t[1])))
    print(f"{r.site_id} -> {best[0]} id={ident:.2f} J={r.bestJ:.2f}")
    print("  A :", " ".join(f"{sa[x-1]}{x}" for x in res))
    print("  mA:", " ".join(f"{sb[m[x]-1]}{m[x]}" if x in m else "-" for x in res))
    print("  B :", " ".join(f"{sb[x-1]}{x}" for x in sorted(best[1])))
