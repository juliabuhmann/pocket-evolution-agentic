"""Summarise verifier site table: rates with family-cluster bootstrap CIs, controls, ceiling, cosine, H1 bins."""
import numpy as np, pandas as pd, os
OUT = os.path.dirname(os.path.abspath(__file__))
JACC, CEIL_ID, LENRATIO, NBOOT, SEED = 0.3, 0.95, 0.8, 300, 0
df = pd.read_parquet(f"{OUT}/verify_sites.parquet")
df["eq"] = df.bestJ >= JACC
df["eq_strict"] = df.bestJ_strict >= JACC
df["shift_either"] = (df.J_plus >= JACC) | (df.J_minus >= JACC)
df["bin"] = np.minimum((df.ident * 10).astype(int), 9)
rng = np.random.default_rng(SEED)

def boot(d, col):
    g = d.groupby("fam")[col].agg(["sum", "count"])
    s, c = g["sum"].values, g["count"].values
    reps = []
    for _ in range(NBOOT):
        i = rng.integers(len(g), size=len(g)); reps.append(s[i].sum() / c[i].sum())
    return f"{s.sum()/c.sum():.4f} [{np.quantile(reps,.025):.4f}, {np.quantile(reps,.975):.4f}] n={c.sum()}"

def mh_or(d):
    num = den = 0
    for b, g in d.groupby("bin"):
        o, p = g[g.kind == "orth"], g[g.kind == "para"]
        if len(o) == 0 or len(p) == 0: continue
        n = len(g); a = o["eq"].sum(); bb = len(o) - a; c = p["eq"].sum(); dd = len(p) - c
        num += a * dd / n; den += bb * c / n
    return num / den

o, p = df[df.kind == "orth"], df[df.kind == "para"]
print("pairs orth/para:", o.groupby(["qacc", "pacc"]).ngroups // 2, p.groupby(["qacc", "pacc"]).ngroups // 2)
print("orth rate:", boot(o, "eq")); print("para rate:", boot(p, "eq"))
print("orth rate strict-Jaccard (unmapped kept):", boot(o, "eq_strict")); print("para strict:", boot(p, "eq_strict"))
print("shift either:", boot(o, "shift_either"), " +20:", round((o.J_plus >= JACC).mean(), 4), " -20:", round((o.J_minus >= JACC).mean(), 4))
print("ceiling id>=0.95:", boot(o[o.ident >= CEIL_ID], "eq"))
print("no mapped residue orth/para:", round((o.n_mapped == 0).mean(), 4), round((p.n_mapped == 0).mean(), 4))
print("median matched cos orth:", round(o.match_cos.median(), 3), "IQR", o.match_cos.quantile([.25, .75]).round(3).tolist(),
      " para:", round(p.match_cos.median(), 3))
# bootstrap MH OR over families (both kinds)
fams = df.fam.unique(); grp = {f: g for f, g in df.groupby("fam")}
def boot_or(d):
    fams = d.fam.unique(); grp = {f: g for f, g in d.groupby("fam")}
    reps = [mh_or(pd.concat([grp[f] for f in rng.choice(fams, len(fams))])) for _ in range(100)]
    return f"{mh_or(d):.3f} [{np.quantile(reps,.025):.3f}, {np.quantile(reps,.975):.3f}]"
print("MH OR all:", boot_or(df))
L = df[df.lenratio >= LENRATIO]
print("MH OR lenratio>=0.8:", boot_or(L))
tab = df.groupby(["bin", "kind"])["eq"].agg(["mean", "size"]).unstack().round(3)
print("by identity bin (all):\n", tab)
print("by identity bin (lenratio>=0.8):\n", L.groupby(["bin", "kind"])["eq"].agg(["mean", "size"]).unstack().round(3))
print("median lenratio para by bin:\n", p.groupby("bin").lenratio.median().round(2).to_dict())
print("orth rate by split_rank:\n", o.groupby("split_rank")["eq"].mean().round(3).to_dict())
