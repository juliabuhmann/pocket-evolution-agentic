# Independent verifier for A3 catalogue counts (producer code not read).
import numpy as np, pandas as pd, json
import os
ROOT=os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))  # project root
tau=json.load(open(f"{ROOT}/results/a2/tau.json"))["tau_cosine"]["primary"]
FS_E=1e-3; TM=0.5; EXCL={"other"}; MACRO={"nucleic_acid","peptide"}; DEEP={"phylum","kingdom","domain"}
C=pd.read_csv(f"{ROOT}/results/a3/catalogue_pairs_experimental.tsv",sep="\t")
S=pd.read_parquet(f"{ROOT}/data/derived/sites.parquet",columns=["site_id","accession","rep_row"]).set_index("site_id")
D=pd.read_parquet(f"{ROOT}/data/derived/site_domains.parquet",columns=["site_id","pocket_cath","pocket_cath_level"]).set_index("site_id")
L=pd.read_parquet(f"{ROOT}/data/derived/site_labels.parquet",columns=["site_id","lig_classes_exp"]).set_index("site_id")
RF=pd.read_parquet(f"{ROOT}/data/derived/hog_table.parquet",columns=["accession","root_family"]).set_index("accession").root_family.to_dict()
H=pd.read_parquet(f"{ROOT}/data/derived/homology_labels.parquet").set_index("accession")
LAY=["panther","eggnog_cog","eggnog_enog","pfam_clan_or_fam","supfam","gene3d","afdb_cluster","ecod_h_any"]
hd={l:H[l].to_dict() for l in LAY}
def unit(site):
    d=D.loc[site]; a=S.at[site,"accession"]
    if d.pocket_cath_level=="H": return "C"+d.pocket_cath
    return f"F{RF[a]}" if a in RF else "NA:"+a
def shared_layers(x,y):
    return [l for l in LAY if hd[l].get(x) is not None and hd[l].get(y) is not None and set(hd[l][x])&set(hd[l][y])]
r={}
C["ua"]=C.site_a.map(unit); C["ub"]=C.site_b.map(unit)
r["unit_matches_file"]=float(((C.ua==C.cluster_a)&(C.ub==C.cluster_b)).mean())
C["ev"]=[ "|".join(sorted([x,y]))+"|"+c for x,y,c in zip(C.ua,C.ub,C.ligand_class)]
r["event_key_matches_file"]=float((C.ev==C.event).mean())
fp=np.load(f"{ROOT}/data/large/fp16.npy")
A=fp[S.loc[C.site_a,"rep_row"].to_numpy()].astype(np.float32); B=fp[S.loc[C.site_b,"rep_row"].to_numpy()].astype(np.float32)
cos=(A*B).sum(1)/np.linalg.norm(A,axis=1)/np.linalg.norm(B,axis=1)
r["max_abs_cos_diff"]=float(np.abs(cos-C.cos).max()); r["n_cos_below_tau"]=int((cos<tau).sum()); r["min_cos"]=float(cos.min())
la=L.loc[C.site_a,"lig_classes_exp"].to_numpy(); lb=L.loc[C.site_b,"lig_classes_exp"].to_numpy()
r["n_class_not_shared_exp"]=int(sum(c not in set(x) or c not in set(y) for c,x,y in zip(C.ligand_class,la,lb)))
r["n_class_other_or_generic"]=int(C.ligand_class.isin(EXCL).sum())
r["macro_flag_consistent"]=bool((C.ligand_class.isin(MACRO)==C.macromolecular).all())
aa=S.loc[C.site_a,"accession"].to_numpy(); ab=S.loc[C.site_b,"accession"].to_numpy()
r["n_same_protein"]=int((aa==ab).sum())
r["n_same_root_family"]=int(sum(RF.get(x,-1)==RF.get(y,-2) for x,y in zip(aa,ab)))
sl=[shared_layers(x,y) for x,y in zip(aa,ab)]
r["n_sharing_any_homology_layer"]=int(sum(bool(s) for s in sl))
from collections import Counter; r["shared_layer_counts"]=dict(Counter(l for s in sl for l in s))
r["n_same_cath_superfamily_units"]=int((C.ua==C.ub).sum())
r["n_foldseek_hit_or_tm"]=int(((C.foldseek_evalue<FS_E)|(C.tm_max>=TM)).sum()); r["n_not_foldseek_checked"]=int((~C.foldseek_checked.astype(bool)).sum())
# event counts (PREREG unit)
r["events"]=C.groupby("macromolecular").ev.nunique().to_dict(); r["site_pairs"]=C.groupby("macromolecular").size().to_dict()
r["protein_pairs"]={k:int(len(set(zip(np.minimum(aa[m],ab[m]),np.maximum(aa[m],ab[m]))))) for k,m in [(False,~C.macromolecular.to_numpy()),(True,C.macromolecular.to_numpy())]}
# lineage merge hypotheses (rule not documented): connected components of unit graph per ligand class
def ncc(edges):
    p={}
    def f(x):
        p.setdefault(x,x)
        while p[x]!=x: p[x]=p[p[x]]; x=p[x]
        return x
    for a,b in edges: p[f(a)]=f(b)
    return len({f(x) for x in list(p)})
def cc(df):
    n=0
    for c,g in df.groupby("ligand_class"):
        n+=ncc(zip(g.ua,g.ub))
    return n
def cc_rf(df):  # units replaced by Ancestra root family of the protein
    n=0
    for c,g in df.groupby("ligand_class"):
        n+=ncc(zip(g.fa,g.fb))
    return n
C["fa"]=["F"+str(RF.get(x,x)) for x in aa]; C["fb"]=["F"+str(RF.get(x,x)) for x in ab]
C["rfev"]=[ "|".join(sorted([x,y]))+"|"+c for x,y,c in zip(C.fa,C.fb,C.ligand_class)]
# IO tier: from file's io_a/io_b; necessary-condition check: each io side protein has >=1 ortholog with deep split
IO=pd.read_parquet(f"{ROOT}/data/large/a3/catalogue_exp_io.parquet",columns=["site_a","site_b","ligand_class","io_a","io_b","io_both"])
C=C.merge(IO,on=["site_a","site_b","ligand_class"],how="left")
O=pd.read_parquet(f"{ROOT}/data/derived/ortholog_pairs.parquet",columns=["acc_a","acc_b","split_rank"])
O=O[O.split_rank.isin(DEEP)]; deep=set(O.acc_a)|set(O.acc_b)
r["io_side_without_deep_ortholog"]=int(sum((C.io_a & ~pd.Series(aa).isin(deep).to_numpy())) + sum((C.io_b & ~pd.Series(ab).isin(deep).to_numpy())))
r["io_both_equals_a_and_b"]=bool((C.io_both==(C.io_a&C.io_b)).all())
for mac in [False,True]:
    g=C[C.macromolecular==mac]; gi=g[g.io_both==True]
    r[f"mac{mac}"]={"events":g.ev.nunique(),"io_events_any_pair_io_both":gi.ev.nunique(),
        "cc_units":cc(g),"cc_units_io":cc(gi),"rootfam_events":g.rfev.nunique(),"rootfam_events_io":gi.rfev.nunique(),"cc_rootfam":cc_rf(g),"cc_rootfam_io":cc_rf(gi)}
# per class small-molecule
r["per_class"]=C.groupby("ligand_class").agg(pairs=("ev","size"),events=("ev","nunique")).to_dict("index")
print(json.dumps(r,indent=1,default=str)); json.dump(r,open(__file__.replace(".py",".json"),"w"),indent=1,default=str)
