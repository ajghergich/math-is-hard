"""Project local double tensors onto spin multiplicities. Diagnostic dimensions through d20."""
from itertools import product
from functools import lru_cache
from math import prod,sqrt
import numpy as np
from angles import cg
from gauge17 import note,norm

SG=(1,1,-1,-1)
def mult(j):return 2*j+1
def signs(J,m):return (-1)**(J-m)
def legal(i,j,k):return abs(i-j)<=k<=i+j
def singlet(j,k,l,m,n):
    return signs(l,-m-n)*cg(j,k,l,m,n)/sqrt(mult(l))
def axis(X,U,i):
    n=X.shape[i]
    a,b=prod(X.shape[:i]),prod(X.shape[i+1:])
    assert U.shape[1]==n
    if b==1:T=X.reshape(-1,n)@U.T
    elif a==1:T=U@X.reshape(n,-1)
    else:T=U@X.reshape(a,n,b)
    return T.reshape(X.shape[:i]+(len(U),)+X.shape[i+1:])

class Frame:
    def __init__(self,space,s,W):
        self.space=space
        self.d,self.q=space.d,space.q
        self.r=space.R
        self.dim=space.dims
        self.weights=space.weights
        self.U={}
        self.col={}
        self.raw={}
        self.J=range(2*max(self.r)+1)
        self.pair={}
        self.size={}
        assert W.shape==(4,self.q,self.q) and len(s)==self.d
        e=np.diag(s).ravel()
        for m in self.weights:
            keep={}
            pos=0
            for j in self.r:
                if j>=abs(m):
                    keep[j]=slice(pos,pos+self.dim[j])
                    pos+=self.dim[j]
            self.col[m]=keep
            for i in range(4):
                z=SG[i]*m
                ix=self.raw[i,m]=space.indices[z]
                assert len(ix)==pos and pos<=116
                C=np.vstack([(1 if SG[i]==1 else signs(j,m))*space.C[j,z][ix].T for j in keep])
                P=np.eye(pos)-np.outer(e[ix],e[ix])
                G=W[i][np.ix_(ix,ix)]
                assert norm(G)<35
                self.U[i,m]=(C@G)@P
        for J in self.J:
            pos=0
            box={}
            for i,j in product(self.r,repeat=2):
                if legal(i,j,J):
                    n=self.dim[i]*self.dim[j]
                    box[i,j]=slice(pos,pos+n)
                    pos+=n
            self.pair[J]=box
            self.size[J]=pos
        assert sum(self.size.values())==sum(len(x)**2 for x in space.indices.values())
        assert sum(self.size[J]*mult(J) for J in self.J)==self.q**2
        if self.d==17:assert list(self.size.values())==[2051,4800,4864,3206,1482,484,108,15,1]

class Source:
    def __init__(self,b,K,legs):
        n=self.n=len(legs)
        assert K.shape==(16,)+(b.d,)*4 and norm(K)<8.
        closed=[j for j in range(4) if j not in legs]
        A=K.transpose([i+1 for i in legs]+[0]+[i+1 for i in closed]).reshape(b.d**n,-1)
        r=np.arange(b.d**n,dtype=np.int32)
        m=sum(SG[i]*b.space.mag[r//b.d**(n-j-1)%b.d] for j,i in enumerate(legs))
        if n==4:
            pm=np.array([2-bin(p).count('1') for p in range(16)])
            assert not np.any(A[pm[None,:]!=m[:,None]])
            self.packed=np.zeros((len(A),6))
            for w in range(-2,3):
                ids=np.flatnonzero(m==w)
                pi=np.flatnonzero(pm==w)
                self.packed[ids,:len(pi)]=A[np.ix_(ids,pi)]
        else:
            assert n in (2,3) and A.shape[1]<=6400
            self.row=np.zeros(len(A),dtype=np.int32)
            self.col=np.zeros(len(A),dtype=np.int32)
            rows=[np.flatnonzero(m==w) for w in np.unique(m)]
            self.data=np.empty(sum(len(u)**2 for u in rows))
            off=0
            for u in rows:
                N=len(u)
                self.row[u]=off+np.arange(N)*N
                self.col[u]=np.arange(N)
                Z=A[u]
                self.data[off:off+N*N]=(Z@Z.T).ravel()
                off+=N*N
            assert off==len(self.data)
        self.b,self.legs=b,legs
    def block(self,weights,alpha):
        b,d=self.b,self.b.d
        assert len(weights)==self.n and sum(weights)==0
        ix=[b.raw[i,m] for i,m in zip(self.legs,weights)]
        X=np.empty(tuple(map(len,ix)))
        step=max(1,400000//prod(X.shape[1:]))
        for lo in range(0,len(X),step):
            rows=slice(lo,lo+step)
            ind=np.ix_(ix[0][rows],*ix[1:])
            a=sum((x//d)*d**(self.n-i-1) for i,x in enumerate(ind))
            c=sum((x%d)*d**(self.n-i-1) for i,x in enumerate(ind))
            if self.n==4:
                np.einsum('...i,...i->...',self.packed[a],self.packed[c],out=X[rows])
            else:X[rows]=self.data[self.row[a]+self.col[c]]
        X*=alpha
        for i,(k,m) in enumerate(zip(self.legs,weights)):X=axis(X,b.U[k,m],i)
        return X

def low(b,K,legs,alpha):
    raw=Source(b,K,legs)
    n=len(legs)
    assert n in (2,3)
    out={}
    for first in product(b.weights,repeat=n-1):
        c=-sum(first)
        w=first+(c,)
        if c not in b.weights or w<tuple(-a for a in w):continue
        X=raw.block(w,alpha)
        for spins in product(*(b.col[m] for m in w)):
            if n==2:
                j,k=spins
                if j!=k:continue
                h=signs(j,w[0])/sqrt(mult(j))
            else:
                h=singlet(*spins,*w[:2])
                if not h:continue
            A=X[tuple(b.col[m][j] for m,j in zip(w,spins))]
            if spins not in out:out[spins]=np.zeros_like(A)
            out[spins]+=h*(1+int(any(w)))*A
    expected={(i,i) for i in b.r} if n==2 else {x for x in product(b.r,repeat=3) if legal(*x)}
    assert set(out)==expected
    return out

def lowmap(T,i):
    A={}
    for spins,Y in T.items():
        j=spins[i]
        Z=np.moveaxis(Y,i,0).reshape(Y.shape[i],-1)
        if j not in A:A[j]=np.zeros((len(Z),len(Z)))
        A[j]+=Z@Z.T/mult(j)
    return A

def lowmass(T):return sqrt(sum(norm(x)**2 for x in T.values()))

def high(b,K,order,alpha,report=True):
    assert len(order)==len(set(order))==4
    raw=Source(b,K,order)
    H={J:np.zeros((b.size[J],)*2) for J in b.J}
    count=0
    masses=0.
    for m,n in sorted(product(b.weights,repeat=2),key=lambda z:sum(abs(i) for i in z)):
        if (m,n)<(-m,-n):continue
        rep=1+int(bool(m or n))
        w=(m,-m,n,-n)
        X=raw.block(w,alpha)
        count+=rep*X.size
        masses+=rep*norm(X)**2
        for j,k,u,v in product(*(b.col[h] for h in w)):
            Y=X[b.col[m][j],b.col[-m][k],b.col[n][u],b.col[-n][v]]
            A=Y.reshape(b.dim[j]*b.dim[k],b.dim[u]*b.dim[v])
            for J in range(max(abs(j-k),abs(u-v)),min(j+k,u+v)+1):
                c=rep*cg(j,k,J,m,-m)*cg(u,v,J,n,-n)
                if c:H[J][b.pair[J][j,k],b.pair[J][u,v]]+=c*A
        del X,Y,A
        if report and (m,n) in ((0,0),(1,1),(2,2),(3,3),(4,4)):note('angular block',m,n,'covered',count)
    assert count==sum(b.size.values())**2
    mass=sum(norm(Y)**2 for Y in H.values())
    assert abs(masses-mass)<1.e-9*max(1.,mass),(masses,mass)
    if report:note('magnetic zero norm squared',mass,'all-charge norm',fullmass(H))
    return H
def fullmass(H):return sqrt(sum(mult(J)*norm(Y)**2 for J,Y in H.items()))
