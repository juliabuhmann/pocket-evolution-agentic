# Independent verifier for triad control (S1 vs S8 cross-fold); producer code not read.
import numpy as np, pandas as pd, json
import os
ROOT=os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))  # project root
SEED=1; N_SUB=200; N_REP=50; N_NULL_OWN=3_000_000
tau=json.load(open(f"{ROOT}/results/a2/tau.json"))["tau_cosine"]; T,T99=tau["primary"],tau["sens_99"]
S=pd.read_parquet(f"{ROOT}/data/derived/sites.parquet",columns=["site_id","accession","rep_row"])
fp=np.load(f"{ROOT}/data/large/fp16.npy")
def emb(idx):
    X=np.asarray(fp[S.rep_row.to_numpy()[idx]],dtype=np.float32); return X/np.linalg.norm(X,axis=1,keepdims=True)
def pcos(a,b,chunk=500_000):
    out=np.empty(len(a),np.float32)
    for i in range(0,len(a),chunk):
        out[i:i+chunk]=(emb(a[i:i+chunk])*emb(b[i:i+chunk])).sum(1)
    return out
# null 1: A2 seed-1 sample, class 6 (=unrelated), cosines recomputed here
z=np.load(f"{ROOT}/data/large/a2/fallback/null_seed1.npz")
u=z["cls"]==6; rng=np.random.default_rng(SEED)
iu=rng.choice(np.flatnonzero(u),3_000_000,replace=False)
nc=pcos(z["a"][iu],z["b"][iu]); stored=z["cos"][iu]
null_a2=np.sort(nc)
# null 2: own crude classifier: random cross-protein pairs sharing no homology label in any layer and different Ancestra root family
H=pd.read_parquet(f"{ROOT}/data/derived/homology_labels.parquet").set_index("accession")
LAY=["panther","eggnog_cog","eggnog_enog","pfam_clan_or_fam","supfam","gene3d","afdb_cluster","ecod_h_any"]
lab={a:set(f"{l}:{x}" for l in LAY for x in (H.at[a,l] if a in H.index else [])) for a in []}
hd={l:H[l].to_dict() for l in LAY}
rf=pd.read_parquet(f"{ROOT}/data/derived/hog_table.parquet",columns=["accession","root_family"]).set_index("accession").root_family.to_dict()
acc=S.accession.to_numpy(); n=len(S)
a=rng.integers(0,n,N_NULL_OWN); b=rng.integers(0,n,N_NULL_OWN); keep=acc[a]!=acc[b]; a,b=a[keep],b[keep]
def related(x,y):
    if x in rf and y in rf and rf[x]==rf[y]: return True
    for l in LAY:
        lx=hd[l].get(x); ly=hd[l].get(y)
        if lx is not None and ly is not None and len(set(lx)&set(ly))>0: return True
    return False
unrel=np.array([not related(x,y) for x,y in zip(acc[a],acc[b])])
null_own=np.sort(pcos(a[unrel],b[unrel]))
M=pd.read_csv(f"{ROOT}/results/controls/triad_control_members.tsv",sep="\t")
M=M[M.row>=0]
g1=M[M.group=="S1_chymotrypsin"]; g8=M[M.group=="S8_subtilisin"]
def stats(r1,r8,acc1,acc8):
    A=emb(r1); B=emb(r8); C=(A@B.T).ravel()
    pa=np.searchsorted(null_a2,C)/len(null_a2)*100; po=np.searchsorted(null_own,C)/len(null_own)*100
    ur=np.array([not related(x,y) for x in acc1 for y in acc8])
    return dict(n=C.size,med_cos=float(np.median(C)),max_cos=float(C.max()),ge_tau=float((C>=T).mean()),ge_t99=float((C>=T99).mean()),
                med_pct_a2null=float(np.median(pa)),med_pct_ownnull=float(np.median(po)),frac_unrel_own=float(ur.mean()))
res={"null_a2_seed1_unrelated_n":int(u.sum()),"null_a2_used":len(null_a2),"max_abs_diff_recomputed_vs_stored_cos":float(np.abs(nc-stored).max()),
     "null_own_n":len(null_own),"null_own_unrel_frac":float(unrel.mean()),
     "tau_own_null_99.9":float(np.quantile(null_own,0.999)),"tau_a2seed1_99.9":float(np.quantile(null_a2,0.999)),
     "all_covered":stats(g1.row.to_numpy(),g8.row.to_numpy(),g1.accession.to_numpy(),g8.accession.to_numpy())}
subs=[]
for i in range(N_REP):
    s1=g1.sample(N_SUB,random_state=SEED+i); s8=g8.sample(N_SUB,random_state=SEED+i)
    A=emb(s1.row.to_numpy()); B=emb(s8.row.to_numpy()); C=(A@B.T).ravel()
    subs.append(((C>=T).mean(),np.median(np.searchsorted(null_a2,C)/len(null_a2)*100)))
subs=np.array(subs)
res["sub200x200_reps"]=N_REP; res["sub_ge_tau_mean_min_max"]=[float(subs[:,0].mean()),float(subs[:,0].min()),float(subs[:,0].max())]
res["sub_medpct_mean_min_max"]=[float(subs[:,1].mean()),float(subs[:,1].min()),float(subs[:,1].max())]
# within-fold S1 reference (cross-species pairs) for context
print(json.dumps(res,indent=1)); json.dump(res,open(__file__.replace(".py",".json"),"w"),indent=1)
