# Coordinator-stated rule: union-find each catalogue site's 'C'+CATH-sf label with its 'F'+root-family label;
# event = unordered (find(cluster_a), find(cluster_b)) | ligand_class. Variants on which sites enter the union.
import pandas as pd, numpy as np
exec(open("lineage.py").read().split("for scope in")[0])
CI=pd.read_csv(f"{ROOT}/results/a3/catalogue_pairs_inferred.tsv",sep="\t",usecols=["site_a","site_b","cluster_a","cluster_b","ligand_class","macromolecular"])
def sides(df):
    s=pd.concat([df.site_a,df.site_b]).unique(); return s
def build(site_list):
    p,f=UF()
    for s in site_list:
        a=S.at[s,"accession"]; fl="F"+str(RF.get(a,a)); f(fl)
        d=D.loc[s]
        if d.pocket_cath_level=="H": p[f("C"+d.pocket_cath)]=f(fl)
    return f
def count(f,df):
    out={}
    for mac,g in df.groupby("macromolecular"):
        ev={"|".join(sorted([f(x),f(y)]))+"|"+c for x,y,c in zip(g.cluster_a,g.cluster_b,g.ligand_class)}
        gi=g[g.io_both==True]
        evi={"|".join(sorted([f(x),f(y)]))+"|"+c for x,y,c in zip(gi.cluster_a,gi.cluster_b,gi.ligand_class)}
        out[mac]=(len(ev),len(evi))
    return out
variants={"exp_all_sites":sides(C),"exp_smallmol_sites_only":sides(C[~C.macromolecular]),"exp+inferred_sites":np.union1d(sides(C),sides(CI))}
for k,v in variants.items():
    f=build(v); print(k,count(f,C))
for mac in [False,True]:   # union restricted per macromolecular group
    f=build(sides(C[C.macromolecular==mac])); print("per_mac",mac,count(f,C[C.macromolecular==mac]))
