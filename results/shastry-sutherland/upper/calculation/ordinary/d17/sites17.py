"""Compute one angular site sweep for the frozen 0111020 fixture."""
import argparse
import sys
from math import sqrt
from pathlib import Path
import numpy as np
import gauge17 as g
import freeze17 as z
import radial17 as r
sys.path.insert(0,str(g.HERE.parent/'d14'))
import bounds14 as c
import spin14
sys.path.pop(0)
assert g.sha(Path(c.__file__))=='3931c917f8578e8b343bcd0b549d4ac9de72c28aafc506439f243958b8d2e0aa'
assert g.sha(Path(spin14.__file__))=='7a9c5b9278c181d26f6d481ce6aa5c79702afc17a4533286ce0db5da7438689e'
assert c.MASKS==g.MASKS and c.ORD==g.ORD
MASS=1.25e-6

def fbound(X):
    return (1+1.e-7)*g.norm(X)+1.e-11

def small(T,m,order):
    L=g.legs(m)
    left=[i for i,j in enumerate(L) if j in order[:2]]
    right=[i for i,j in enumerate(L) if j not in order[:2]]
    if not left or not right:return r.lowmass(T)*(1+1.e-7)+1.e-11
    i,=min((left,right),key=len)
    return sqrt(max(map(c.op,r.lowmap(T,i).values()))+2.e-9)

def maximum(H,keep=True,report=False):
    best=0.
    for J,Y in H.items():
        f=fbound(Y)
        if f<=best or f<1.e-10 or len(Y)==1:u=f
        else:u=min(f,c.big(Y.copy() if keep else Y))
        best=max(best,u)
        if report:g.note('spin',J,'size',len(Y),'bound',u,'max',best,'Frobenius bound',f)
    return best

def setup(label):
    root=z.folder(label)
    g.note('dependencies',*[g.sha(g.HERE/f) for f in ('angles.py','gauge17.py','exact17.py','freeze17.py','radial17.py','sites17.py')])
    Z,s,W,meta=z.load(root)
    b=r.Frame(g.space(),s,W)
    g.note('angular dimensions',b.size)
    T={m:r.low(b,g.openket(Z,s,m),g.legs(m),float(g.ALPHA)) for m in g.MASKS if m!=15}
    masses={k:r.lowmass(V) for k,V in T.items()}
    g.note('small masses',masses)
    assert max(masses.values())<1.5
    return b,T,g.openket(Z,s,15),meta

def check_low(T,t):
    order=g.ORD[t]
    one={i:small(V,i,order)+1.01*MASS for i,V in T.items()}
    g.note('low sites',t,one)
    A=max(r.lowmap(T[5],0).values(),key=c.op)
    c.wrong(lambda:c.small_test(A,.99*one[5]**2))
    return one

def sweep(b,K,T,t,keep=True):
    one=check_low(T,t)
    H=r.high(b,K,g.ORD[t],float(g.ALPHA))
    assert r.fullmass(H)<4
    one[15]=maximum(H,keep,True)+1.01*MASS
    assert set(one)==set(g.MASKS) and min(one.values())>1.e-4 and max(one.values())<1.
    g.note('sites',t,one)
    return one,H if keep else None

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('label')
    p.add_argument('--sweep',type=int,required=True,choices=(0,1))
    a=p.parse_args()
    b,T,K,meta=setup(a.label)
    one,_=sweep(b,K,T,a.sweep,False)
    g.note('PASS one sweep of 11 sites, rejected reduced mask 5',meta['state_sha256'],meta['g'])
