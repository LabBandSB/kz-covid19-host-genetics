import os, glob
W=os.environ.get("WORK", "."); S=W+"/sensitivity"

tpos=[]
for line in open(S+"/target_pos.tsv"):
    f=line.rstrip("\n").split("\t"); tpos.append((f[0],int(f[1]),f[2]))
bins_of={i:[f"{c}:{p//10000+d}" for d in (-1,0,1)] for c,p,i in tpos}

hdr=None
with open(S+"/geno.raw") as fh:
    hdr=[h.lstrip("#") for h in fh.readline().rstrip("\n").split("\t")]
    skip={"FID","IID","PAT","MAT","SEX","PHENOTYPE"}
    gidx=[k for k,h in enumerate(hdr) if h not in skip]
    varids=[hdr[k].rsplit("_",1)[0] for k in gidx]
    counted={hdr[k].rsplit("_",1)[0]:hdr[k].rsplit("_",1)[1] for k in gidx}
    iid=hdr.index("IID"); G={}
    for line in fh:
        f=line.rstrip("\n").split("\t")
        G[f[iid]]=[None if f[k] in ("NA","") else float(f[k]) for k in gidx]
samples=sorted(G); vindex={v:j for j,v in enumerate(varids)}
print(f"genotypes: {len(samples)} samples x {len(varids)} variants")

binc={}; dpst={}
for f in glob.glob(S+"/scan/*.tsv"):
    s=os.path.basename(f)[:-4]; d={}; dps=[]
    for line in open(f):
        p=line.rstrip("\n").split("\t")
        if p[0]=="B": d[p[1]]=int(p[2])
        elif p[0]=="E" and len(p)>=6:
            fm=p[4].split(":"); vv=p[5].split(":")
            if "DP" in fm:
                k=fm.index("DP")
                if k<len(vv) and vv[k].isdigit(): dps.append(int(vv[k]))
    binc[s]=d; dps.sort()
    dpst[s]=(len(dps), dps[len(dps)//2] if dps else "", round(sum(dps)/len(dps),1) if dps else "")
print(f"scan loaded: {len(binc)} samples")

local={s:[sum(binc.get(s,{}).get(b,0) for b in bins_of[v]) for v in varids] for s in samples}
med=[]
for j in range(len(varids)):
    col=sorted(local[s][j] for s in samples); med.append(col[len(col)//2])
def ok_strict(s,j): return local[s][j]>0
def ok_graded(s,j): return local[s][j]>0 and (med[j]==0 or local[s][j]>=0.2*med[j])

def score(tag,okfn):
    ids=[];a1=[];bt=[]
    for n,line in enumerate(open(W+f"/scores/score_{tag}.tsv")):
        f=line.rstrip("\n").split("\t")
        if n==0: continue
        if f[0] in vindex: ids.append(f[0]); a1.append(f[1]); bt.append(float(f[2]))
    js=[vindex[i] for i in ids]; fl=[counted[i]!=a for i,a in zip(ids,a1)]
    tot={s:0.0 for s in samples}; used={s:0 for s in samples}
    for k,j in enumerate(js):
        vals=[]
        for s in samples:
            g=G[s][j]
            if g is not None and fl[k]: g=2-g
            if g is not None and okfn is not None and not okfn(s,j): g=None
            vals.append(g)
        obs=[x for x in vals if x is not None]
        af=(sum(obs)/len(obs)/2.0) if obs else 0.0
        for s,x in zip(samples,vals):
            tot[s]+=bt[k]*((2*af) if x is None else x)
            if x is not None: used[s]+=1
    return tot,used,len(ids)

tags=[t for t in ("A2_1e-3","A2_5e-8","A2_1e-5","B2_1e-3") if os.path.exists(W+f"/scores/score_{t}.tsv")]
res={}
for t in tags:
    res[t]=(score(t,None), score(t,ok_strict), score(t,ok_graded))
    print(f"{t}: matched {res[t][0][2]} variants")

def load(p):
    rows={}; 
    with open(p) as fh:
        h=[c.lstrip("#") for c in fh.readline().rstrip("\n").split("\t")]
        for line in fh:
            f=line.rstrip("\n").split("\t"); rows[f[0]]=dict(zip(h,f))
    return h,rows
ph_h,ph=load(W+"/analysis/pheno.tsv"); cv_h,cv=load(W+"/analysis/covar.tsv")

cols=["IID","n_target_called","dp_median","dp_mean","loss_strict","loss_graded"]
for t in tags: cols += [f"{t}_orig",f"{t}_strict",f"{t}_graded",f"{t}_nused"]
cols += [c for c in ph_h if c!="IID"] + [c for c in cv_h if c!="IID"]
with open(S+"/sens_table.tsv","w") as out:
    out.write("\t".join(cols)+"\n")
    n=len(varids)
    for s in samples:
        ls=sum(1 for j in range(n) if not ok_strict(s,j))/n
        lg=sum(1 for j in range(n) if not ok_graded(s,j))/n
        r=[s,str(dpst.get(s,("","",""))[0]),str(dpst.get(s,("","",""))[1]),str(dpst.get(s,("","",""))[2]),
           f"{ls:.6f}",f"{lg:.6f}"]
        for t in tags:
            (o,_,_),(st,us,_),(gr,_,_)=res[t]
            r += [f"{o[s]:.6f}",f"{st[s]:.6f}",f"{gr[s]:.6f}",str(us[s])]
        r += [ph.get(s,{}).get(c,"") for c in ph_h if c!="IID"]
        r += [cv.get(s,{}).get(c,"") for c in cv_h if c!="IID"]
        out.write("\t".join(r)+"\n")
print("wrote", S+"/sens_table.tsv")
mx=max(sum(1 for j in range(len(varids)) if not ok_strict(s,j))/len(varids) for s in samples)
av=sum(sum(1 for j in range(len(varids)) if not ok_strict(s,j))/len(varids) for s in samples)/len(samples)
print(f"evidence loss, strict: mean {av*100:.3f}%, worst sample {mx*100:.2f}%")
