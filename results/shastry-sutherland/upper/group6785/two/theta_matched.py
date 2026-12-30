"""Positive theta bounds retaining the exact shorter polygon and its ports."""
import argparse
from fractions import Fraction as F
from functools import lru_cache
import json

import numpy as np

from common import (A, Ball, DIR, ExactPaths, LAMBDA, add, ceil_float, iprod,
                    moments, pin_model, q)
from certify_paths import spectral_upper
from geometry import continuations
from theta_generic import SPINS, assign
from theta_group import configurations


class Primitive:
    def __init__(self,paths,coefficients):
        self.paths=paths
        self.coefficients=coefficients

    @lru_cache(maxsize=4096)
    def path(self,word,mark=False):
        if len(word)==1:
            return tuple(F(0) if mark else F(1) for _ in range(3))
        return tuple(q(spectral_upper(Ball.stack([block[int(mark)]]))[0])
                     for block in self.paths.radial(word))

    @lru_cache(maxsize=1024)
    def pair(self,a,b):
        F0,V,E,D=self.coefficients
        A,B=self.path(a),self.path(b)
        X,Y=self.path(a,True),self.path(b,True)
        U=[sum(S) for S in zip(self.path(a[1:]),self.path(a[:-1]))] if len(a)>1 else [F(0)]*3
        Q=[sum(S) for S in zip(self.path(b[1:]),self.path(b[:-1]))]
        w,d,e=[F(0)]*3,[F(0)]*3,[F(0)]*3
        for k,(i,j,s) in enumerate(SPINS):
            o,v,h,g,t=map(q,(F0[k],V[k],E[0][k],E[1][k],E[2][k]))
            w[s]+=o*A[i]*B[j]
            d[s]+=v*A[i]*B[j]+o*(X[i]*B[j]+A[i]*Y[j])
            d[s]+=(h*U[i]*B[j]+g*A[i]*Q[j])/2
            e[s]+=t*A[i]*B[j]/2
        if len(a)==1:
            for j in range(3):
                for s in range(3):
                    d[s]+=q(D[j,s])*B[j]
        return w,d,e


def linear(a,b):
    return sum(x*y for x,y in zip(a,b))


@lru_cache(maxsize=512)
def explicit(a,b,target,forbid,lower,upper):
    out={}
    for c in continuations(a,b,target,forbid,lower,upper):
        out.setdefault((c[0],c[-1]),[]).append(c)
    return out


def prices(K,item,minimum,cut,direct_max):
    a,b,target,forbid,c0,c1=item
    m=len(a)+len(b)
    i,j=c0^2,c1^2
    p0,p1=DIR[c0],add(target,c1^2)
    Y,D,H=K.pair(a,b)
    L=[]
    R=[]
    for x in range(4):
        after=add(p0,x)
        if x!=c0^2 and after not in forbid and after not in ((0,0),target):
            L.append((x^2,after))
        before=add(p1,x^2)
        if x!=c1^2 and before not in forbid and before not in ((0,0),target):
            R.append(x^2)

    def sp(t,i,j,x,y,mark=False):
        return tuple(map(q,K.paths.sample(t,i,j,x[0]-y[0],x[1]-y[1],mark)))

    outw=outd=F(0)
    count=0
    for c in explicit(a,b,target,forbid,minimum-m,direct_max-m).get((c0,c1),()):
        O,J=K.path(c),K.path(c,True)
        U,V=K.path(c[1:]),K.path(c[:-1])
        n=m+len(c)-1
        outw+=n*A**(n-1)*linear(Y,O)
        outd+=A**n*(linear(D,O)+linear(Y,J)+linear(H,U)+linear(H,V))
        count+=1
    lo=max(3,len(b),minimum-m,direct_max+1-m)
    lo+=(len(b)-lo)%2
    for c in range(lo,cut+1,2):
        t=c-1
        O=sp(t,i,j,target,p0)
        W=linear(Y,O)
        G=linear(D,O)+linear(Y,sp(t,i,j,target,p0,True))
        G+=sum(linear(H,sp(t-1,x,j,target,after)) for x,after in L)
        G+=sum(linear(H,sp(t-1,i,x,p1,p0)) for x in R)
        n=m+c-1
        outw+=n*A**(n-1)*W
        outd+=A**n*G
    lo=max(lo,cut+1)
    lo+=(len(b)-lo)%2
    O,F0,G=moments(lo-1)
    outw+=A**(m-1)*(m*linear(Y,O)+linear(Y,F0))
    cost=linear(D,O)+linear(Y,G)
    cost+=(len(L)+len(R))*linear(H,tuple(x/y for x,y in zip(O,LAMBDA)))
    outd+=A**m*cost
    return outw,outd,count


def main():
    p=argparse.ArgumentParser()
    p.add_argument('section',type=int,choices=(4,6,8))
    p.add_argument('caps',nargs='+')
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int)
    p.add_argument('--cut',type=int,default=22)
    p.add_argument('--direct-max',type=int,default=14)
    p.add_argument('--minimum',type=int,default=10)
    a=p.parse_intermixed_args()
    C=pin_model()
    P=ExactPaths(C,True,a.cut)
    K=Primitive(P,assign(a.caps))
    all_=tuple(configurations(a.section))
    w=d=F(0)
    exact=0
    for case in all_[a.start:a.stop]:
        x,y,n=prices(K,case,a.minimum,a.cut,a.direct_max)
        w+=x
        d+=y
        exact+=n
    print(json.dumps(dict(family='theta-matched',section=a.section,start=a.start,stop=a.stop,
                          count=len(all_[a.start:a.stop]),total=len(all_),exact_count=exact,
                          cut=a.cut,minimum=a.minimum,direct_max=a.direct_max,
                          ordinary=ceil_float(w),derivative=ceil_float(d))),flush=True)


if __name__=='__main__':
    main()
