"""Construct parity and charge sectors from bounded batches of ket entries."""
from itertools import product
from functools import lru_cache
from math import prod,sqrt
import numpy as np
import spin14 as g

CH=tuple(range(-2,3))
PAR=(1,-1)
SG=(1,1,-1,-1)
def negative(a):return -a[0],a[1]

class Layout:
    def __init__(self,js):
        self.js=tuple(js)
        d=self.d=sum(2*j+1 for j in js)
        q=self.q=d*d
        w=np.array([j-r for j in js for r in range(2*j+1)])
        self.charge=np.subtract.outer(w,w).ravel()
        self.raw={m:np.flatnonzero(self.charge==m).astype(np.int32) for m in CH}
        starts=np.cumsum([0]+[2*j+1 for j in js[:-1]])
        f=np.array([o+2*j-i for o,j in zip(starts,js) for i in range(2*j+1)])
        sign=np.array([(-1)**i for j in js for i in range(2*j+1)])
        tr=np.arange(q).reshape(d,d).T.ravel()
        C=(d*f[None,:]+f[:,None]).ravel()
        s=(sign[:,None]*sign[None,:]).ravel()
        self.flip,self.sign,self.tr=f,sign,tr
        assert np.array_equal(C[C],np.arange(q)) and np.array_equal(s[C],s)
        assert np.array_equal(self.charge[C],self.charge) and np.array_equal(C[tr],tr[C])
        self.groups=[]
        self.all={}
        self.inside={}
        self.outer={}
        self.rel={}
        self.dim={}
        self.neg={}
        vectors={}
        pos=0
        for m in CH:
            start=pos
            for t in PAR:
                a=m,t
                rows=[]
                for i in self.raw[m]:
                    j=C[i]
                    if i>j or (i==j and t!=s[i]):continue
                    e=np.zeros(q,dtype=np.int64)
                    e[i]=1
                    e[j]=t*s[i]
                    rows.append(e)
                if not rows:continue
                V=np.stack(rows)
                assert np.array_equal(V[:,C]*s,t*V)
                vectors[a]=V
                self.groups.append(a)
                n=self.dim[a]=len(rows)
                self.inside[a]=slice(pos-start,pos-start+n)
                self.outer[a]=slice(pos,pos+n)
                pos+=n
            self.all[m]=slice(start,pos)
            assert pos-start==len(self.raw[m])
        assert pos==q
        Y=np.vstack(list(vectors.values()))
        weights=(Y*Y).sum(axis=1)
        assert min(weights)>=1 and max(weights)<=2
        assert np.array_equal(Y@Y.T,np.diag(weights))
        self.U=Y/np.sqrt(weights[:,None])
        for a,V in vectors.items():
            b=negative(a)
            P=np.sign(V[:,tr]@vectors[b].T)
            assert np.array_equal(P@vectors[b],V[:,tr])
            assert np.array_equal(P@P.T,np.eye(len(P),dtype=np.int64))
            self.neg[a]=(np.argmax(abs(P),axis=1),P.sum(axis=1))
        self.groups=tuple(self.groups)
    @lru_cache(None)
    def side(self,i,j,h,t):
        n=0
        box={}
        for a in self.groups:
            b=((h-SG[i]*a[0])*SG[j],t*a[1])
            if b not in self.dim:continue
            k=self.dim[a]*self.dim[b]
            box[a,b]=slice(n,n+k)
            n+=k
        return box,n
    def mirror(self,Y,tags):
        out=Y[np.ix_(*(self.neg[a][0] for a in tags))]
        for j,a in enumerate(tags):np.moveaxis(out,j,-1)[:]*=self.neg[a][1]
        return out
    def proj(self,W,s):
        assert W.shape==(4,self.q,self.q) and len(s)==self.d
        e=np.diag(s).ravel()
        return (self.U@W)@(np.eye(self.q)-np.outer(e,e))
    def raw_block(self,K,z):
        # Each temporary pair of physical slices has at most 2*16*68**3 entries.
        d=self.d
        ix=[self.raw[m] for m in z]
        X=np.empty(tuple(map(len,ix)))
        step=max(1,240000//prod(X.shape[1:]))
        for lo in range(0,len(X),step):
            u=slice(lo,lo+step)
            idx=np.ix_(ix[0][u],*ix[1:])
            a=sum((i//d)*d**(3-j) for j,i in enumerate(idx))
            b=sum((i%d)*d**(3-j) for j,i in enumerate(idx))
            X[u]=np.einsum('...p,...p->...',K[a],K[b])
        return X
    def build(self,K,W,s,alpha):
        assert K.shape==(16,)+(self.d,)*4 and g.norm(K)<5
        A=np.ascontiguousarray(K.reshape(16,-1).T)
        P=self.proj(W,s)
        data={}
        f=count=0
        for z in product(CH,repeat=4):
            if sum(i*j for i,j in zip(z,SG)) or z<tuple(-u for u in z):continue
            X=self.raw_block(A,z)
            X*=alpha
            for i,m in enumerate(z):
                D=P[i,self.all[m]][:,self.raw[m]]
                X=g.move(X,D,i)
            for v in product(PAR,repeat=4):
                if prod(v)<0:continue
                tags=tuple(zip(z,v))
                if any(a not in self.dim for a in tags):continue
                Y=X[tuple(self.inside[a] for a in tags)].copy()
                data[tags]=Y
                count+=Y.size
                f+=g.norm(Y)**2*(1+int(any(z)))
            del X
        assert 0<f<9.,f
        g.note('parity blocks',len(data),'entries',count,'four-leg norm',sqrt(f))
        return Blocks(self,data)

class Blocks:
    def __init__(self,b,data):self.b,self.data=b,data
    def __getitem__(self,tags):
        if tags in self.data:return self.data[tags]
        return self.b.mirror(self.data[tuple(map(negative,tags))],tags)
    def items(self):
        for z,Y in self.data.items():
            yield z,Y
            if any(a[0] for a in z):
                t=tuple(map(negative,z))
                yield t,self.b.mirror(Y,t)

def maps(B,front,h,par,p=None,gate=None):
    b=B.b
    back=tuple(j for j in range(4) if j not in front)
    order=front+back
    rows,n=b.side(*front,h,par)
    cols,m=b.side(*back,-h,par)
    assert n==m and n<=4906
    X=np.empty((n,m))
    for a,r in rows.items():
        for c,y in cols.items():
            tags=tuple((a+c)[order.index(i)] for i in range(4))
            V=B[tags].transpose(order)
            if p is not None:V=g.move(V,gate[tags[p]].T,order.index(p))
            X[r,y]=V.reshape(r.stop-r.start,-1)
    return X

def small(b,Z,s,W):
    assert b.d==14
    T=g.low(Z,s,b.U@W)
    assert max(map(g.norm,T.values()))<1.2
    return T

def load14():
    b=Layout(g.JS)
    assert (b.d,b.q)==(14,196)
    assert [len(b.raw[m]) for m in CH]==[16,48,68,48,16]
    for i,j in ((0,1),(0,3),(1,2),(2,3)):
        assert [[b.side(i,j,h,t)[1] for t in PAR] for h in range(3)]==[[4906,4838],[4032,4032],[2264,2216]]
    return b
