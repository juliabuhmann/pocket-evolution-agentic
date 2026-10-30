import pandas as pd, numpy as np, itertools
exec(open("lineage.py").read().split("for scope in")[0])
LAYX=LAY+["ecod_x_good","ecod_h_good"]
hdx={l:H[l].to_dict() for l in LAYX}
def run(df,layers,per_class,prot_link=False):
    res={}
    for mac,g in df.groupby("macromolecular"):
        groups=[h for _,h in g.groupby("ligand_class")] if per_class else [g]
        n=0
        for h in groups:
            p,f=UF()
            side=list(zip(h.ua,aa_s(h)))+list(zip(h.ub,ab_s(h)))
            for u,_ in side: f(u)
            # link units via label tokens of their proteins
            for u,acc in side:
                for l in layers:
                    v=hdx[l].get(acc)
                    if v is not None:
                        for t in v: p[f(u)]=f(l+":"+str(t))
                p[f(u)]=f("RF"+str(RF.get(acc,acc)))
            n+=len({"|".join(sorted([f(x),f(y)]))+"|"+c for x,y,c in zip(h.ua,h.ub,h.ligand_class)})
        res[mac]=n
    return res
acc_of=S.accession.to_dict()
aa_s=lambda h:[acc_of[s] for s in h.site_a]; ab_s=lambda h:[acc_of[s] for s in h.site_b]
for layers in [[],LAY,["pfam_clan_or_fam","ecod_h_good"],["ecod_x_good"],["ecod_h_any"],["panther","pfam_clan_or_fam","ecod_h_good","gene3d","supfam"]]:
    for pc in [True,False]:
        print(layers,pc,run(C,layers,pc),run(C[C.io_both==True],layers,pc))
