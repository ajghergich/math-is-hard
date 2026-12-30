"""Define the spin-two candidate gauge and common local coordinates."""
from pathlib import Path
import sys,hashlib,resource
from fractions import Fraction as Q
from itertools import product
from time import monotonic
from functools import lru_cache
from math import comb
import numpy as np
from angles import Space

HERE=Path(__file__).resolve().parent
R=HERE.parents[1]
JS=(0,1,1,1,0,2,1,0)
D=20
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
@lru_cache(None)
def space():
    s=Space(JS)
    assert list(s.dims.values())==[26,49,31,9,1]
    assert [len(x) for x in s.indices.values()]==[1,10,41,90,116,90,41,10,1]
    return s
def basis():return {k:v.copy() for k,v in space().C.items()}
def trans(C,j,m):return space().tr[j,m].copy()
def make_coeff(W):
    assert W.shape==(4,q,q) and np.isfinite(W).all()
    C=basis()
    out=[]
    for j in space().R:
        a=sum(C[j,m].T@W[:2]@C[j,m] for m in range(-j,j+1))/(2*j+1)
        P=trans(C,j,0)
        out.append((a+P@a@P.T)*.5)
    return out
def checked(coeff):
    assert len(coeff)==5
    C=basis()
    W=np.zeros((4,q,q))
    for j,n in space().dims.items():
        x=coeff[j]
        assert x.shape==(2,n,n) and x.dtype==np.float64 and np.isfinite(x).all()
        for m in range(-j,j+1):
            P=trans(C,j,m)
            assert np.array_equal(P@x@P.T,x)
        y=np.linalg.inv(x).swapaxes(1,2)
        for a,b in zip(x,y):
            assert norm(a)<18 and norm(b)<18 and norm(a.T@b-np.eye(n))<2.e-13
        z=np.concatenate((x,y))
        for m in range(-j,j+1):W+=C[j,m]@z@C[j,m].T
    assert np.isfinite(W).all() and not np.any(W[:,M[:,None]!=M[None,:]])
    assert norm(W[:2].transpose(0,2,1)@W[2:]-np.eye(q))<5.e-12
    assert max(map(norm,W))<30
    return W

def openket(Z,s,m):
    K=Z.astype(float)*2.**-59
    for i in range(4):np.moveaxis(K,i+1,-1)[:]*=np.sqrt(B/s if m>>i&1 else B)
    return K
def move(X,W,i):
    z=np.moveaxis(X,i,0)
    return np.moveaxis((W@z.reshape(z.shape[0],-1)).reshape((len(W),)+z.shape[1:]),0,i)
