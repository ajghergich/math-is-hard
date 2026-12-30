"""Construct integer angular columns in the binomial convention and normalize them."""
from functools import lru_cache
from math import comb,gcd,sqrt
from itertools import product
from collections import defaultdict
import numpy as np

if not __debug__:raise RuntimeError('Enable assertions')
def primitive(z):
    d=gcd(*z.values())
    assert d>0
    return {k:v//d for k,v in z.items() if v}
def normsq(z,a,b):return sum(x*x*comb(2*a,u)*comb(2*b,v) for (u,v),x in z.items())
@lru_cache(None)
def columns(a,b,j):
    assert type(a)==type(b)==type(j)==int and abs(a-b)<=j<=a+b
    k=a+b-j
    # Rescale the top vector by solving its annihilation identity exactly.
    z={(0,k):1}
    for i in range(1,k+1):
        v=-(2*b-k+i)*z[i-1,k-i+1]
        z={w:q*(2*a-i+1) for w,q in z.items()}
        z[i,k-i]=v
        z=primitive(z)
    out={}
    for m in range(j,-j-1,-1):
        assert z and all(a+b-u-v==m and 0<=u<=2*a and 0<=v<=2*b for u,v in z)
        d=normsq(z,a,b)
        assert type(d)==int and 0<d<1<<53
        raised=defaultdict(int)
        lower=defaultdict(int)
        for (u,v),c in z.items():
            if u:raised[u-1,v]+=(2*a-u+1)*c
            if v:raised[u,v-1]+=(2*b-v+1)*c
            if u<2*a:lower[u+1,v]+=(u+1)*c
            if v<2*b:lower[u,v+1]+=(v+1)*c
        A={k:v for k,v in raised.items() if v}
        if m==j:assert not A
        else:
            y,s=out[m+1]
            w=next(iter(y))
            assert A[w]*y[w]>0
            assert {k:v*y[w] for k,v in A.items()}=={k:v*A[w] for k,v in y.items()}
            assert A[w]**2*s==y[w]**2*d*(j-m)*(j+m+1)
        out[m]=(z,d)
        if m>-j:z=primitive(lower)
        else:assert not any(lower.values())
    return out

@lru_cache(None)
def cg(a,b,j,m,n):
    if abs(m)>a or abs(n)>b or abs(m+n)>j or not abs(a-b)<=j<=a+b:return 0.
    A,d=columns(a,b,j)[m+n]
    u,v=a-m,b-n
    return A.get((u,v),0)*sqrt((comb(2*a,u)*comb(2*b,v))/d)

@lru_cache(None)
def check_pair(a,b):
    for m in range(-a-b,a+b+1):
        groups=[]
        for j in range(max(abs(a-b),abs(m)),a+b+1):
            z,d=columns(a,b,j)[m]
            assert all(sum(c*w.get((u,v),0)*comb(2*a,u)*comb(2*b,v) for (u,v),c in z.items())==0 for w in groups)
            groups.append(z)
            y,e=columns(b,a,j)[-m]
            assert d==e and y=={(2*b-v,2*a-u):c for (u,v),c in z.items()}
            r,e=columns(a,b,j)[-m]
            assert d==e and r=={(2*a-u,2*b-v):(-1)**(a+b-j)*c for (u,v),c in z.items()}
        assert len(groups)==sum(a+b-u-v==m for u in range(2*a+1) for v in range(2*b+1))
    return True

class Space:
    def __init__(self,js):
        self.js=tuple(js)
        d=self.d=sum(2*j+1 for j in js)
        self.q=d*d
        self.R=range(1+2*max(js))
        self.mag=np.array([j-k for j in js for k in range(2*j+1)])
        self.M=np.subtract.outer(self.mag,self.mag).ravel()
        self.bins=np.array([comb(2*j,k) for j in js for k in range(2*j+1)])
        self.pairs={}
        self.dims={}
        self.cols={}
        self.C={}
        self.tr={}
        start=[sum(2*j+1 for j in js[:k]) for k in range(len(js))]
        for J in self.R:
            pairs=self.pairs[J]=[(x,y) for x,y in product(range(len(js)),repeat=2) if abs(js[x]-js[y])<=J<=js[x]+js[y]]
            self.dims[J]=n=len(pairs)
            assert n>0
            for m in range(-J,J+1):
                A=np.zeros((d*d,n))
                vectors=[]
                for i,(x,y) in enumerate(pairs):
                    a,b=js[x],js[y]
                    assert check_pair(a,b)
                    z,den=columns(a,b,J)[m]
                    raw={}
                    for (u,v),w in z.items():
                        row=(start[x]+u)*d+start[y]+2*b-v
                        num=comb(2*a,u)*comb(2*b,v)
                        assert self.M[row]==m
                        raw[row]=(w*(-1)**v,num,den)
                        A[row,i]=w*(-1)**v*sqrt(num/den)
                    vectors.append(raw)
                self.cols[J,m]=vectors
                self.C[J,m]=A
                p=np.zeros((n,n),dtype=np.int64)
                for i,(x,y) in enumerate(pairs):
                    p[pairs.index((y,x)),i]=(-1)**(js[x]+js[y]-m)
                self.tr[J,m]=p
        assert sum((2*j+1)*v for j,v in self.dims.items())==d*d
        for (j,m),vv in self.cols.items():
            for i,(x,y) in enumerate(self.pairs[j]):
                sign=(-1)**(js[x]+js[y]-m)
                u=self.cols[j,-m][self.pairs[j].index((y,x))]
                assert {(r%d)*d+r//d:(sign*w,v,z) for r,(w,v,z) in vv[i].items()}==u
        assert all(check_pair(a,b) for a,b in product(self.R,repeat=2))
        self.weights=range(-max(self.R),max(self.R)+1)
        self.indices={m:np.flatnonzero(self.M==m).astype(np.int32) for m in self.weights}
        for m,ix in self.indices.items():assert len(ix)==sum(self.dims[j] for j in self.R if j>=abs(m))
