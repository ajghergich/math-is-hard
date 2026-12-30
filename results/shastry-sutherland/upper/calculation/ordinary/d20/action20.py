"""Numerical spin-sector action of a projected four-leg double tensor."""
import argparse,sys
from pathlib import Path
from itertools import product
from functools import lru_cache
import numpy as np
HERE=Path(__file__).resolve().parent
R=HERE.parents[1]
sys.path.insert(0,str(HERE.parent/'d17'))
import gauge17 as g
from angles import Space,cg
import angular20 as r
import contacts17 as d
from gauge17 import note,norm,legs,ORD,MASKS
sys.path.insert(0,str(R/'lead'))
import exact_state as z
assert g.sha(Path(z.__file__))=='e3b4b0c72fbbbcd1292bce0fd2022e8dc2723289ede5255a65a4685c5559729b'

def state(js,source,wfile):
    spins=tuple(map(int,js))
    space=Space(spins)
    q=space.q
    if js=='01110210':
        assert q==400 and list(space.dims.values())==[26,49,31,9,1]
        assert np.load(source,allow_pickle=False).shape==(46679,)
    z.check_inputs()
    Z,s,ss,h0,_,sha=z.raw(source,spins)
    s=np.array(s,float)
    assert Z.shape==(16,)+(space.d,)*4 and min(s)>0 and abs(float(ss)-1)<1.e-6
    W=np.load(wfile,allow_pickle=False)
    assert W.shape==(4,q,q) and W.dtype==np.float64 and np.isfinite(W).all()
    assert norm(W[:2].swapaxes(-1,-2)@W[2:]-np.eye(q))<1.e-7
    rebuilt=np.zeros_like(W)
    for j in space.R:
        U=sum(space.C[j,m].T@W@space.C[j,m] for m in range(-j,j+1))/(2*j+1)
        for m in range(-j,j+1):rebuilt+=space.C[j,m]@U@space.C[j,m].T
    assert norm(W-rebuilt)<1.e-7,norm(W-rebuilt)
    b=r.Frame(space,s,W)
    if space.d==20:assert list(b.size.values())==[4120,9606,9614,6167,2713,818,162,19,1],b.size
    def ket(m):
        Y=Z.astype(float)*(2.**-59)
        for i in range(4):np.moveaxis(Y,i+1,-1)[:]*=np.sqrt(space.bins/s if m>>i&1 else space.bins)
        return Y
    note('diagnostic state',js,source,sha,wfile,g.sha(wfile),'pair dimensions',b.size)
    T={i:r.low(b,ket(i),legs(i),1.) for i in MASKS if i!=15}
    K=ket(15)
    note('low masks',len(T),'max mass',max(map(r.lowmass,T.values())),'K norm',norm(K))
    return b,T,K

class PairMap:
    def __init__(self,b,order):
        self.b=b
        d=b.d
        i,j=order
        charges=(r.SG[i]*b.space.mag[:,None]+r.SG[j]*b.space.mag).ravel()
        self.ix={w:np.flatnonzero(charges==w) for w in np.unique(charges)}
        off=0
        rows=np.zeros(d*d,dtype=np.int32)
        cols=rows.copy()
        self.slices={}
        for w,ids in self.ix.items():
            n=len(ids)
            rows[ids]=off+n*np.arange(n)
            cols[ids]=np.arange(n)
            self.slices[w]=slice(off,off+n*n)
            off+=n*n
        self.n=off
        assert self.n==sum(b.size.values())
        self.data={}
        for m in b.weights:
            x,y=b.raw[i,m][:,None],b.raw[j,-m][None,:]
            a=(x//d)*d+y//d
            h=(x%d)*d+y%d
            assert np.array_equal(charges[a],charges[h])
            ids=rows[a]+cols[h]
            self.data[m]=(b.U[i,m],b.U[j,-m],ids)
        assert np.array_equal(np.sort(np.concatenate([v.ravel() for _,_,v in self.data.values()])),np.arange(self.n))

    @lru_cache(None)
    def blocks(self,J):
        for_check=np.zeros(self.b.size[J])
        out=[]
        for m,(U,V,ids) in self.data.items():
            coeff=[]
            for (i,j),sl in self.b.pair[J].items():
                z=cg(i,j,J,m,-m)
                if z:
                    coeff.append((self.b.col[m][i],self.b.col[-m][j],sl,z))
                    for_check[sl]+=z*z
            if coeff:out.append((U,V,ids,coeff))
        assert np.max(abs(for_check-1))<1.e-11
        return out

    def expand(self,J,X):
        k=X.shape[1]
        assert X.shape==(self.b.size[J],k)
        Y=np.zeros((k,self.n))
        for U,V,ids,coeff in self.blocks(J):
            G=np.zeros((k,len(U),len(V)))
            for a,b,c,z in coeff:G[:,a,b]=z*X[c].T.reshape(k,a.stop-a.start,b.stop-b.start)
            Y[:,ids]=(U.T@G)@V
        return Y

    def reduce(self,J,Y):
        k=len(Y)
        assert Y.shape==(k,self.n)
        X=np.zeros((self.b.size[J],k))
        for U,V,ids,coeff in self.blocks(J):
            G=(U@Y[:,ids])@V.T
            for a,b,c,z in coeff:X[c]+=z*G[:,a,b].reshape(k,-1).T
        return X

class Transfer:
    def __init__(self,b,K,order,alpha=1.):
        self.b=b
        self.A=PairMap(b,order[:2])
        self.B=PairMap(b,order[2:])
        M=K.transpose([0]+[i+1 for i in order]).reshape(16,b.q,b.q)
        self.terms=[]
        self.alpha=alpha
        mass=0.
        for v,iv in self.A.ix.items():
            for w,iw in self.B.ix.items():
                if abs(v+w)>2:continue
                J=[i for i in range(16) if 2-bin(i).count('1')==v+w]
                F=M[np.ix_(J,iv,iw)]
                mass+=norm(F)**2
                self.terms.append((self.A.slices[v],self.B.slices[w],F))
        assert abs(mass-norm(K)**2)<1.e-10

    def apply(self,J,X,transpose=False):
        A,B=(self.B,self.A) if transpose else (self.A,self.B)
        Y=B.expand(J,X)
        k=len(Y)
        Z=np.zeros((k,A.n))
        for l,r0,F in self.terms:
            if transpose:l,r0,F=r0,l,F.transpose(0,2,1)
            _,m,n=F.shape
            G=Y[:,r0].reshape(k,n,n)
            H=Z[:,l].reshape(k,m,m)
            for T in F:H+=(T@G)@T.T
        return self.alpha*A.reduce(J,Z)

def sv(X):
    if X.shape[0]<X.shape[1]:X=X.T
    return float(np.sqrt(np.linalg.eigvalsh(X.T@X)[-1]))
def tops(F,ranks,iters):
    L,V={},{}
    rng=np.random.default_rng(510)
    for J,k in enumerate(ranks):
        if not k:continue
        k=min(k,F.b.size[J])
        Q=rng.standard_normal((F.b.size[J],k))
        for i in range(iters):
            A=F.apply(J,Q)
            U=np.linalg.qr(A,mode='reduced')[0]
            Y=F.apply(J,U,True)
            Q=np.linalg.qr(Y,mode='reduced')[0]
        L[J]=F.apply(J,Q)
        V[J]=Y
        note('spin',J,'rank',k,'Ritz norms',sv(L[J]),sv(V[J]),'masses',norm(L[J]),norm(V[J]))
    assert L.keys()==V.keys()
    return L,V
