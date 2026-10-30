import pandas as pd, numpy as np
exec(open("verify_a.py").read().split("fp=np.load")[0])
aa=S.loc[C.site_a,"accession"].to_numpy(); ab=S.loc[C.site_b,"accession"].to_numpy()
C["fa"]=["F"+str(RF.get(x,x)) for x in aa]; C["fb"]=["F"+str(RF.get(x,x)) for x in ab]
IO=pd.read_parquet(f"{ROOT}/data/large/a3/catalogue_exp_io.parquet",columns=["site_a","site_b","ligand_class","io_both"])
C=C.merge(IO,on=["site_a","site_b","ligand_class"])
def UF():
    p={}
    def f(x):
        p.setdefault(x,x)
        while p[x]!=x: p[x]=p[p[x]]; x=p[x]
        return x
    return p,f
def count(df,scope):
    out={}
    for mac,g in df.groupby("macromolecular"):
        p,f=UF()
        groups=[g] if scope=="global" else [h for _,h in g.groupby("ligand_class")]
        n=0
        for h in groups:
            p,f=UF()
            for u,r in zip(h.ua,h.fa): p[f(u)]=f(r)
            for u,r in zip(h.ub,h.fb): p[f(u)]=f(r)
            n+=len({"|".join(sorted([f(x),f(y)]))+"|"+c for x,y,c in zip(h.ua,h.ub,h.ligand_class)})
        out[mac]=n
    return out
for scope in ["global","per_class"]:
    print(scope,"all",count(C,scope),"io",count(C[C.io_both==True],scope))
# also: merge using unit graph built over all catalogue (both mac) 
