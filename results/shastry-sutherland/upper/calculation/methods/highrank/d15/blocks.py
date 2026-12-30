"""Use equal total ket and bra weights. Keep every compatible double-index tuple."""
from binding import DIM as d,SQUARE as q,QMAX,MAG
import numpy as np
from functools import lru_cache
from itertools import product
from project import legs
from kernel import norms,project

@lru_cache(None)
def table(sign):
    n=len(sign)
    assert n in (2,3)
    factors=[d**(n-1-i) for i in range(n)]
    def grid(x,i):
        a=[1]*n
        a[i]=-1
        return x.reshape(a)
    label=sum(grid(MAG*s,i) for i,s in enumerate(sign)).ravel()
    bins=[np.flatnonzero(label==t) for t in np.unique(label)]
    width=sum(len(b)**2 for b in bins)
    pos=np.empty(d**n,np.int32)
    shift=np.empty_like(pos)
    start=0
    for b in bins:
        slot=np.arange(len(b),dtype=np.int32)
        shift[b]=start+len(b)*slot
        pos[b]=slot
        start+=len(b)**2
    take={}
    differences=np.subtract.outer(MAG,MAG).ravel()
    labels={a:np.flatnonzero(differences==a).astype(np.int32) for a in range(-QMAX,QMAX+1)}
    for k in product(labels,repeat=n):
        if sum(k):continue
        z=[grid(labels[a*s],i) for i,(a,s) in enumerate(zip(k,sign))]
        u=sum((r//d)*t for r,t in zip(z,factors))
        v=sum((r%d)*t for r,t in zip(z,factors))
        assert np.array_equal(label[u],label[v])
        take[k]=shift[u]+pos[v]
    assert sum(v.size for v in take.values())==width
    seen=np.zeros(width,bool)
    for a in take.values():seen[a]=True
    assert seen.all()
    return bins,width,take

def crossed(dev,X,Y,sign):
    assert X.shape==Y.shape and X.shape[0]==d**len(sign)
    bins,width,take=table(tuple(sign))
    buf=np.empty(width)
    start=0
    for b in bins:
        k=len(b)
        z=buf[start:start+k*k].reshape(k,k)
        np.matmul(X[b],Y[b].T,out=z)
        start+=k*k
    buf*=dev.alpha
    return {k:buf[v] for k,v in take.items()}

def raw(dev,m,O=None,site=False):
    L=legs(m)
    X=dev.openket(m)
    Y=dev.variation(m,X) if site else (O@X.reshape(16,-1)).reshape(X.shape) if O is not None else X
    def arrange(T):
        return T.transpose([j+1 for j in L]+[0]+[j+1 for j in range(4) if j not in L]).reshape(d**len(L),-1)
    return crossed(dev,arrange(X),arrange(Y),[dev.sign[j] for j in L])

def projected(dev,m,spin=None,site=False):
    X=raw(dev,m,None if spin is None else np.diag(dev.isp[spin[1]]),site)
    e=dev.e[dev.idx[0]]
    for k,V in X.items():
        for i,t in enumerate(k):
            if t==0 and (spin is None or i!=spin[0]):project(V,e,i)
    if spin is not None and len(legs(m))==3:
        j,a=spin
        p=legs(m)[j]
        v=dev.iz[p,a,dev.idx[0]]
        for k,Y in dev.T[m^(1<<p)].items():
            X[k[:j]+(0,)+k[j:]]-=np.moveaxis(Y[...,None]*v,-1,j)
    return X

def entries(dev,m,j,z):
    L=legs(m)
    p=L[j]
    if z is None:return dev.T[m],2e-10
    if z==-1:return projected(dev,m,site=True),4e-7
    if z==-3:
        Y=dev.T.get(m^(1<<p),{(0,):np.zeros(len(dev.idx[0]))})
        return {k[:j]+(0,)+k[j:]:np.expand_dims(V,j) for k,V in Y.items()},2e-10
    if z==-4:
        v=dev.iu[p^2,dev.idx[0]]
        return {k:np.expand_dims(np.einsum('i,i...->...',v,np.moveaxis(V,j,0)),j) for k,V in dev.T[m].items() if k[j]==0},6e-9
    return projected(dev,m,(j,z)),3e-9

def leaf(dev,m,j,z):
    M,r=entries(dev,m,j,z)
    return M,1.000001*norms(M),r
