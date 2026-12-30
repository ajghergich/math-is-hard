"""Make and check a spin-invariant reciprocal gauge for the frozen 011101 state."""
import sys, json, hashlib, resource
from pathlib import Path
from fractions import Fraction as Q
from itertools import product
from time import monotonic
from math import comb, sqrt
import numpy as np

if not __debug__:raise RuntimeError('Enable assertions')
HERE=Path(__file__).resolve().parent
R=HERE.parents[1]
JS=(0,1,1,1,0,1)
D=14
q=D*D
B=np.array([comb(2*j,k) for j in JS for k in range(2*j+1)])
WEIGHT=np.array([j-k for j in JS for k in range(2*j+1)])
M=np.subtract.outer(WEIGHT,WEIGHT).ravel()
MASKS=tuple(m for m in range(16) if bin(m).count('1')>=2)
ORD=((0,1,2,3),(0,3,2,1))
ALPHA=Q(16777215,16777216)
START=monotonic()
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def note(*a):print('time %.3f'%(monotonic()-START),'rss',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,*a,flush=True)
def norm(x):return float(np.linalg.norm(x))
def legs(m):return tuple(j for j in range(4) if m>>j&1)
def basis():
    # Give unnormalized integer columns. Normalize each to length one.
    starts=np.cumsum([0]+[2*j+1 for j in JS[:-1]]).tolist()
    columns={(j,m):[] for j in range(3) for m in range(-j,j+1)}
    for x,y in product(range(len(JS)),repeat=2):
        a,b=JS[x],JS[y]
        for j in range(abs(a-b),a+b+1):
            for m in range(-j,j+1):
                vals=[(u,v) for u,v in product(range(2*a+1),range(2*b+1)) if a+b-u-v==m]
                if len(vals)==1:co=[1]
                elif j==0:co=[1,-1,1]
                elif j==1:co=[1,-1] if len(vals)==2 else [1,0,-1]
                else:co=[1,1] if len(vals)==2 else [1,2,1]
                assert len(co)==len(vals)
                z=np.zeros((D,D),np.int64)
                for (u,v),w in zip(vals,co):
                    z[starts[x]+u,starts[y]+2*b-v]=(-1)**v*w
                columns[j,m].append(z.ravel())
    C={k:np.array(v).T for k,v in columns.items()}
    J=np.zeros((D,D),np.int64)
    for j,o in zip(JS,starts):
        if j:J[o,o+1]=J[o+1,o+2]=1
    I=np.eye(D,dtype=np.int64)
    H=np.kron(J,I)-np.kron(I,J.T)
    X=np.column_stack(list(C.values()))
    assert X.shape==(q,q) and np.max(abs(X))<=2
    assert np.array_equal(X.T@X,np.diag((X*X).sum(axis=0)))
    O={}
    tr=np.arange(q).reshape(D,D).T.ravel()
    for (j,m),V in C.items():
        assert not np.any(V[M!=m])
        s=(V*V).sum(axis=0)
        assert min(s)>0 and max(s)<=6
        if m==j:assert not (H@V).any()
        else:
            Y=C[j,m+1]
            t=(Y*Y).sum(axis=0)
            Z=H@V
            h=(Y*Z).sum(axis=0)
            assert min(h)>0 and np.array_equal(t*Z,h*Y)
            assert np.array_equal(2*h*h,(j-m)*(j+m+1)*s*t)
        U=C[j,-m]
        Z=U.T@V[tr]
        assert np.array_equal(np.abs(Z).sum(axis=0),s)
        P=np.sign(Z)
        assert np.array_equal(U@P,V[tr]) and np.array_equal(P@P.T,np.eye(len(P),dtype=np.int64))
        O[j,m]=V/np.sqrt(s)
    assert tuple(O[j,0].shape[1] for j in range(3))==(20,32,16)
    return O

def trans(C,j,m):
    tr=np.arange(q).reshape(D,D).T.ravel()
    return np.rint(C[j,-m].T@C[j,m][tr]).astype(np.int64)

def make_coeff(W):
    C=basis()
    out=[]
    for j in range(3):
        a=sum(C[j,m].T@W[:2]@C[j,m] for m in range(-j,j+1))/(2*j+1)
        P=trans(C,j,0)
        out.append((a+P@a@P.T)*.5)
    return out

def checked(coeff):
    # The exact positive-direction factors use inverse transposes on each multiplet.
    assert len(coeff)==3
    C=basis()
    W=np.zeros((4,q,q))
    for j,n in enumerate((20,32,16)):
        x=coeff[j]
        assert x.dtype==np.float64 and x.shape==(2,n,n) and np.isfinite(x).all()
        for m in range(-j,j+1):
            P=trans(C,j,m)
            assert np.array_equal(P@x@P.T,x)
        y=np.linalg.inv(x).swapaxes(1,2)
        for a,b in zip(x,y):
            assert norm(a)<9 and norm(b)<9 and norm(a.T@b-np.eye(n))<1.e-13
        z=np.concatenate((x,y))
        for m in range(-j,j+1):W+=C[j,m]@z@C[j,m].T
    assert np.isfinite(W).all() and not np.any(W[:,M[:,None]!=M[None,:]])
    assert norm(W[:2].transpose(0,2,1)@W[2:]-np.eye(q))<1.e-12
    for X in W:
        assert norm(X)<18
        L=np.linalg.cholesky(4.4*np.eye(q)-X.T@X)
        assert norm(L)<31 and norm(4.4*np.eye(q)-X.T@X-L@L.T)<1.e-10
    return W

def openket(Z,s,m):
    K=Z.astype(float)*2.**-59
    for i in range(4):np.moveaxis(K,i+1,-1)[:]*=np.sqrt(B/s if m>>i&1 else B)
    return K

def move(X,W,i):
    z=np.moveaxis(X,i,0)
    return np.moveaxis((W@z.reshape(z.shape[0],-1)).reshape((len(W),)+z.shape[1:]),0,i)
def low(Z,s,W):
    K=openket(Z,s,15)
    note('ket norm all open',norm(K))
    Q0=np.eye(q)-np.outer(np.diag(s).ravel(),np.diag(s).ravel())
    U=W@Q0
    out={}
    for m in MASKS[:-1]:
        L=legs(m)
        n=len(L)
        x=openket(Z,s,m).transpose([i+1 for i in L]+[0]+[i+1 for i in range(4) if i not in L]).reshape(D**n,-1)
        Y=(float(ALPHA)*(x@x.T)).reshape((D,)*(2*n)).transpose([k for i in range(n) for k in (i,n+i)]).reshape((q,)*n)
        for i,j in enumerate(L):Y=move(Y,U[j],i)
        out[m]=Y
    return out
def lowcaps(X):
    u=np.full((2,16),np.nan)
    for a,order in enumerate(ORD):
        for m,T in X.items():
            L=legs(m)
            n=sum(i in order[:2] for i in L)
            z=T.transpose([L.index(i) for i in order if i in L]).reshape(q**n,-1)
            if len(z)>z.shape[1]:z=z.T
            u[a,m]=sqrt(np.linalg.eigvalsh(z@z.T)[-1])
    return u
