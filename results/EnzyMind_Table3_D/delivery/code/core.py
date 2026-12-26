"""Offline Table 3, mode D, v2. Frozen candidate definitions shared with the initial development run."""
import os
for k in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[k]="1"
import argparse, csv, json, hashlib, math
from pathlib import Path
from collections import Counter
from dataclasses import dataclass
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import softmax,expit
from scipy.stats import rankdata, kendalltau
from sklearn.tree import DecisionTreeRegressor
from sklearn.linear_model import LogisticRegression, Ridge
DS=[f"A{i:02d}" for i in range(16)]+[f"B{i:02d}" for i in range(1,5)]
M="EzHit EnzymeCAGE EZSpecificity DLKcat UniKP DEKP CatPred".split()
ids=[1,2,3,5,6,7,8,9]+list(range(11,19))
names=["Random"]+[m+"-only" for m in M]+["Mean Fusion","Fixed Fusion","RRF","Logistic Stacking","LambdaMART","Mixture of Experts","Hierarchical Stacking","Reliability-aware Fusion"]
F=[f"F{i:02d}" for i in ids]
CONT={"A07","A15","B01","B03","B04"}
SKIP={"A12":"无对照","B02":"异终点"}
AUX=["A14","A15","B01","B03","B04"]
@dataclass
class Q:
    ds:str
    key:str
    seq:np.ndarray
    x:np.ndarray
    y:np.ndarray
    def subset(self,sel):
        return Q(self.ds,self.key,self.seq[sel],self.x[sel],self.y[sel])
    def valid(self):
        return len(self.y)>=(5 if self.ds=="B04" else 2) and np.ptp(self.y)>0
    def rank(self):
        return (rankdata(self.x,axis=0)-1)/(len(self.y)-1)
def eligible(base,ds,gaps,stats):
    if ds in SKIP: return []
    p=base/(ds+".csv.gz")
    f=pd.read_csv(p,dtype={"sequence_hash":str,"sample_id":str},low_memory=False)
    assert set(f.dataset_id)=={ds} and not f.duplicated(["dataset_id","subtask","sample_id"]).any()
    y="label_continuous" if ds in CONT else "label_binary"
    f=f.dropna(subset=[y]).copy()
    assert f[['sequence_hash','group']].notna().all().all()
    assert np.isfinite(f[y]).all()
    if ds not in CONT:assert set(f[y].unique())<={0.,1.}
    for m in M:
        if m+"_source" in f:
            f.loc[f[m+"_source"].eq("missing"),m]=np.nan
        assert np.isfinite(f[m].dropna()).all()
    if ds=="A13":f=f[~f.subtask.str.contains("overview")].copy()
    stats[ds]={"selected":len(f)}
    # Same-sequence duplicates with conflicting labels or scores stay out of this preview.
    k=['group','sequence_hash']
    dup=f.duplicated(k,False)
    u=f[dup].groupby(k)[[y]+M].nunique(dropna=False)
    bad=u.index[u.max(axis=1)>1]
    f=f[~pd.MultiIndex.from_frame(f[k]).isin(bad)].drop_duplicates(k)
    stats[ds].update(conflicting_keys=len(bad),clean=len(f))
    rows=[]
    for g,a in f.groupby('group'):
        q=Q(ds,str(g),a.sequence_hash.to_numpy(),a[M].to_numpy(float),a[y].to_numpy(float))
        if not q.valid():continue
        q.sample=a.sample_id.to_numpy()
        q.subtask=a.subtask.to_numpy()
        rows.append(q)
        for m in M:
            b=a.loc[a[m].isna(),['dataset_id','subtask','sample_id','sequence_hash','group']].copy()
            if len(b):
                b["model"]=m
                gaps.append(b)
    return rows
def concord(y,s):
    # Kendall numerator divided by all unequal-label pairs. Score ties contribute half a win.
    def pairs(v):
        n=len(v); a=np.unique(v,return_counts=True)[1]
        return int((n*n-a@a)//2)
    if np.ptp(s)==0:return 0.5
    if len(y)<96:
        i,j=np.triu_indices(len(y),1);a=np.sign(y[i]-y[j]);b=np.sign(s[i]-s[j])
        return float(.5+.5*(a@b)/np.count_nonzero(a))
    return float(.5+.5*kendalltau(y,s).statistic*np.sqrt(pairs(s)/pairs(y)))

# The cap only applies to training comparisons. All metric values use every unequal-label pair.

SEED=17
CAP=1024
def priority(x):
    n=len(x)
    return (rankdata(x)-1)/(n-1) if n>1 else np.array([.5])
def pair_count(y):
    t=np.unique(y,return_counts=True)[1]
    return int((len(y)**2-t@t)//2)
def prepare(q):
    # Never let a label decide whether an expert is present for a candidate.
    n=len(q.y); m=len(M)
    a=np.isfinite(q.x);assert a.any(1).all()
    p=np.full((n,m),np.nan);r=p.copy();c=np.zeros((m,4));rel=np.full(m,np.nan)
    for j in range(m):
        ok=a[:,j]
        if ok.any():
            p[ok,j]=priority(q.x[ok,j])
            r[ok,j]=rankdata(-q.x[ok,j])
    mu=np.nanmean(p,axis=1)
    for j in range(m):
        ok=a[:,j];x=p[ok,j]
        if len(x):
            gap=0. if len(x)<2 else np.diff(np.sort(x)[-2:])[0]
            c[j]=[np.mean(abs(x-mu[ok])),1-len(np.unique(x))/len(x),gap,np.log1p(len(x))/6]
            if len(x)>=(5 if q.ds=='B04' else 2) and np.ptp(q.y[ok])>0:
                rel[j]=concord(q.y[ok],x)
    def centered(sl):
        active=a[:,sl]
        # Zero is the absence of a centered contribution, never a prediction.
        return np.where(active,p[:,sl]-.5,0)*active.shape[1]/np.maximum(active.sum(1,keepdims=True),1)
    q.Z=centered(slice(None));q.p=p;q.r=r;q.mu=mu;q.a=a;q.c=c;q.rel=rel
    q.h1=centered(slice(0,3));q.h2=centered(slice(3,7))
    q.hvalid=np.column_stack([a[:,:3].any(1),a[:,3:].any(1)])
    q.ix=np.unique(a,axis=0,return_inverse=True)[1].reshape(-1)
    q.masks=np.unique(a,axis=0)
    # Create a fixed sample of ordered comparisons for the training side of a split.
    i,j=np.triu_indices(n,1)
    take=np.flatnonzero(q.y[i]!=q.y[j])
    if len(take)>CAP:
        seed=int(hashlib.sha256(f"{SEED}/{q.ds}/{q.key}".encode()).hexdigest()[:12],16)
        take=np.random.default_rng(seed).choice(take,CAP,replace=False)
    i,j=i[take],j[take]
    greater=q.y[i]>q.y[j]
    q.i=np.where(greater,i,j);q.j=np.where(greater,j,i)
    t=rankdata(q.y,method="dense")-1
    gain=2**(t/t.max())-1;disc=1/np.log2(np.arange(n)+2.);disc[5:]=0
    q.dcg=(gain[q.i]-gain[q.j])/(np.sort(gain)[::-1]@disc)
    return q
def select(q,ban):
    idx=~np.isin(q.seq,list(ban)) if ban else np.ones(len(q.seq),bool)
    if idx.all():return q
    z=q.subset(idx)
    return prepare(z) if z.valid() else None
def weight(qs):
    counts=Counter(q.ds for q in qs)
    return np.array([len(qs)/len(counts)/counts[q.ds] for q in qs])
def tensors(qs):
    offsets=np.r_[0,np.cumsum([len(q.y) for q in qs])]
    ix=np.concatenate([q.i+n for q,n in zip(qs,offsets)])
    jx=np.concatenate([q.j+n for q,n in zip(qs,offsets)])
    return offsets,ix,jx
def stack(qs,key):return np.concatenate([getattr(q,key) for q in qs],axis=0)
def logit(D,w):
    # Mirrored, intercept-free logistic stacking. Only score differences are used.
    def obj(v):
        z=D@v
        return np.logaddexp(0,-z)@w+.5*(v@v), D.T@((expit(z)-1)*w)+v
    fit=minimize(obj,np.zeros(D.shape[1]),method="L-BFGS-B",jac=True,options={"maxiter":300,"ftol":1e-11})
    assert fit.success,fit.message
    return fit.x
def first(qs):
    off,i,j=tensors(qs)
    both=stack(qs,"hvalid")[i]&stack(qs,"hvalid")[j]
    coeff=[]
    pair_weight=np.repeat(weight(qs)/np.array([len(q.i) for q in qs]),[len(q.i) for q in qs])
    for k,f in enumerate(("h1","h2")):
        ok=both[:,k]
        if not ok.any():raise RuntimeError("No usable branch in hierarchical stacking")
        z=stack(qs,f)
        coeff.append(logit(z[i[ok]]-z[j[ok]],pair_weight[ok]))
    return coeff
def layer(qs,beta):
    valid=stack(qs,"hvalid")
    return np.column_stack([stack(qs,'h1')@beta[0],stack(qs,'h2')@beta[1]])*2/valid.sum(1,keepdims=True)
def hierarchy(train,test,ii,jj,pw):
    # Assign entire datasets to 3 inner splits, with overlapping-source pairs kept together.
    blocks={'A06':'A05','A10':'A09','A15':'A14','B04':'A05'}
    labels=np.array([blocks.get(q.ds,q.ds) for q in train])
    splits=np.array_split(np.unique(labels),3)
    ret=[None]*len(train)
    for split in splits:
        hold=np.flatnonzero(np.isin(labels,split));idx=np.flatnonzero(~np.isin(labels,split))
        ts=[train[a] for a in hold];tr=[train[a] for a in idx]
        leak={s for q in ts for s in q.seq}&{s for q in tr for s in q.seq}
        if leak:tr=[v for q in tr if (v:=select(q,leak)) is not None]
        assert not ({s for q in ts for s in q.seq}&{s for q in tr for s in q.seq})
        out=layer(ts,first(tr));start=0
        for a,q in zip(hold,ts):
            ret[a]=out[start:start+len(q.y)];start+=len(q.y)
    scores=np.vstack(ret)
    return layer(test,first(train))@logit(scores[ii]-scores[jj],pw)
def lambda_fit(train,test,off,i,j,w):
    # LambdaMART with NDCG@5 gradients, native missing-value routing, and Newton leaves.
    X=stack(train,"p");tx=stack(test,"p");s=np.zeros(len(X));p=np.zeros(len(tx))
    gid=np.repeat(np.arange(len(train)),np.diff(off));pair_group=gid[i]
    gain=stack(train,"dcg")
    rng=np.random.default_rng(SEED);d=np.zeros(len(X))
    discount=1/np.log2(np.arange(5)+2.)
    pos=np.arange(len(gid))-off[gid]
    for b in range(32):
        order=np.lexsort((rng.random(len(s)),-s,gid))
        d.fill(0);top=pos<5;d[order[top]]=discount[pos[top]]
        delta=gain*abs(d[i]-d[j])
        z=np.bincount(pair_group,weights=delta,minlength=len(train))
        delta*= (w/np.maximum(z,1e-10))[pair_group]
        a=expit(s[j]-s[i]);lam=delta*a;sec=lam*(1-a)
        g=np.bincount(i,weights=lam,minlength=len(X))-np.bincount(j,weights=lam,minlength=len(X))
        h=np.bincount(i,weights=sec,minlength=len(X))+np.bincount(j,weights=sec,minlength=len(X))
        tr=DecisionTreeRegressor(max_depth=3,min_samples_leaf=5,random_state=SEED+b)
        tr.fit(X,g/(h+1e-6),sample_weight=h+1e-6)
        leaf=tr.apply(X)
        val=np.bincount(leaf,weights=g)/(np.bincount(leaf,weights=h)+1.)
        val=.06*np.clip(val,-4.,4.)
        s+=val[leaf];p+=val[tr.apply(tx)]
    return p
def mixture(train,test,i,j,pw):
    # A shared gate uses no test labels. Softmax normalization is per observed subset.
    def pack(qs):
        x=np.stack([q.c.ravel() for q in qs]);x=np.column_stack([np.ones(len(x)),x])
        idx=np.concatenate([q.ix+s for q,s in zip(qs,np.r_[0,np.cumsum([len(q.masks) for q in qs])])])
        groups=np.repeat(np.arange(len(qs)),[len(q.masks) for q in qs])
        mask=stack(qs,'masks');P=np.where(stack(qs,"a"),stack(qs,"p"),0)
        return x,idx,groups,mask,P
    A,ix,gi,mask,P=pack(train);B,jx,gj,tm,TP=pack(test)
    def obj(v):
        u=v.reshape(-1,7)
        prob=softmax(np.where(mask,(A@u)[gi],-np.inf),axis=1)
        s=np.einsum('ij,ij->i',prob[ix],P)
        z=4*(s[i]-s[j]);loss=np.logaddexp(0,-z)@pw+.5*v@v
        g=(expit(z)-1)*4*pw
        grad=np.bincount(i,weights=g,minlength=len(P))-np.bincount(j,weights=g,minlength=len(P))
        t=P*grad[:,None]
        r=np.column_stack([np.bincount(ix,weights=k,minlength=len(gi)) for k in t.T])
        h=prob*(r-(prob*r).sum(1,keepdims=True))
        return loss,((A[gi].T@h).ravel()+v)
    opt=minimize(obj,np.zeros(A.shape[1]*7),jac=True,method='L-BFGS-B',options={'maxiter':250})
    if not opt.success:raise RuntimeError(opt.message)
    w=softmax(np.where(tm,(B@opt.x.reshape(-1,7))[gj],-np.inf),axis=1)
    return np.einsum('ij,ij->i',w[jx],TP)
def learned(train,test):
    off,i,j=tensors(train)
    w=weight(train);n=np.array([len(q.i) for q in train])
    pw=np.repeat(w/n,n)
    x=stack(train,"Z");t=stack(test,"Z")
    a=t@logit(x[i]-x[j],pw)
    b=lambda_fit(train,test,off,i,j,w)
    c=mixture(train,test,i,j,pw)
    h=hierarchy(train,test,i,j,pw)
    R=np.stack([q.rel for q in train]);C=np.stack([q.c for q in train])
    rr=np.empty((len(test),len(M)))
    for k in range(len(M)):
        ok=np.isfinite(R[:,k]);assert ok.sum()>=3
        r=Ridge(alpha=5).fit(C[ok,k],R[ok,k],sample_weight=weight([q for q,u in zip(train,ok) if u]))
        rr[:,k]=np.clip(r.predict(np.stack([q.c[k] for q in test])),0,1)
    for q,rel in zip(test,rr):
        q.rw=softmax(np.where(q.a,6*(rel[None,:]-.5),-np.inf),axis=1)
        assert np.all(q.rw[~q.a]==0)
        q.s18=np.sum(q.rw*np.where(q.a,q.p,0),axis=1)
    return np.column_stack([a,b,c,h,stack(test,"s18")])

