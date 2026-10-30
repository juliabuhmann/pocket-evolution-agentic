# Independent verifier for NN Foldseek hit rates (written without reading producer code).
import numpy as np, pandas as pd, subprocess, os, sys, collections, json
import os
ROOT=os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))  # project root
W=os.path.dirname(os.path.abspath(__file__))
FS=f"{ROOT}/conda_envs/ancestra/bin/foldseek"; DB=f"{ROOT}/data/foldseek/db/atlas"
SEED=1; N={"unrelated":5000,"ortholog":1000}; CODE={"ortholog":1,"unrelated":6}; EVAL=1e-3; THREADS=16
z=np.load(f"{ROOT}/data/large/a2/fallback/nn_pairs.npz")
acc=pd.read_parquet(f"{ROOT}/data/derived/sites.parquet",columns=["accession"]).accession.to_numpy()
rng=np.random.default_rng(SEED); samples={}; info={}
for c,code in CODE.items():
    m=z["c1"]==code
    a=acc[z["q1"][m]]; b=acc[z["b1"][m]]
    pp=pd.DataFrame({"x":np.minimum(a,b),"y":np.maximum(a,b)}).drop_duplicates().sort_values(["x","y"]).reset_index(drop=True)
    info[c]={"top1_sites":int(m.sum()),"unique_protein_pairs":len(pp)}
    samples[c]=pp.iloc[rng.choice(len(pp),N[c],replace=False)].assign(cls=c)
S=pd.concat(samples.values(),ignore_index=True)
lk=pd.read_csv(DB+".lookup",sep="\t",header=None,names=["key","name","f"])
lk["acc"]=lk.name.str.split("-").str[1]
keys=lk.groupby("acc").key.apply(list).to_dict(); name=dict(zip(lk.key,lk.name)); a2=dict(zip(lk.name,lk.acc))
miss=[(x,y) for x,y in zip(S.x,S.y) if x not in keys or y not in keys]
rows=set()
for x,y in zip(S.x,S.y):
    for kx in keys.get(x,[]):
        for ky in keys.get(y,[]):
            rows.add((kx,ky)); rows.add((ky,kx))
rows=sorted(rows)
with open(f"{W}/pairs_in.tsv","w") as f:
    for q,t in rows: f.write(f"{q}\t{t}\t0\t0\n")
def run(cmd): subprocess.run(cmd,check=True,stdout=open(f"{W}/fs.log","a"),stderr=subprocess.STDOUT)
for p in ["pref","aln"]:
    subprocess.run(f"rm -rf {W}/{p} {W}/{p}.*",shell=True)
run([FS,"tsv2db",f"{W}/pairs_in.tsv",f"{W}/pref","--output-dbtype","7"])
run([FS,"structurealign",DB,DB,f"{W}/pref",f"{W}/aln","-e","inf","--threads",str(THREADS)])
run([FS,"convertalis",DB,DB,f"{W}/aln",f"{W}/aln.tsv","--format-output","query,target,evalue","--threads",str(THREADS)])
al=pd.read_csv(f"{W}/aln.tsv",sep="\t",header=None,names=["q","t","e"])
al["qa"]=al.q.map(lambda s:s.split("-")[1]); al["ta"]=al.t.map(lambda s:s.split("-")[1])
al["x"]=np.minimum(al.qa,al.ta); al["y"]=np.maximum(al.qa,al.ta)
best=al.groupby(["x","y"]).e.min()
S["best_e"]=[best.get((x,y),np.nan) for x,y in zip(S.x,S.y)]
S["hit"]=S.best_e<EVAL
S.to_csv(f"{W}/sample_results.tsv",sep="\t",index=False)
out={"info":info,"n_missing_in_db":len(miss),"n_alignment_jobs":len(rows),"n_aln_rows":len(al)}
for c in CODE:
    s=S[S.cls==c]; out[c]={"n":len(s),"hits":int(s.hit.sum()),"rate":float(s.hit.mean()),"n_no_aln":int(s.best_e.isna().sum())}
json.dump(out,open(f"{W}/result.json","w"),indent=1); print(json.dumps(out,indent=1))
