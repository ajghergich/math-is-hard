"""Compressed theta fusions with certified tensor reconstruction errors."""
import argparse
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
from itertools import product
import json

import numpy as np

from common import (A, Ball, DIR, ExactPaths, LAMBDA, ROOTDIM, STATE, add, ceil_float,
                    field, iprod, link_entries, moments, nuclear_upper, pin_model,
                    q, require)
from ball import reduction_error
from certified_cycles import spin_basis
from certify_paths import spectral_upper
from frobenius import Triples, World, UNDERFLOW, adjacent, norm
from geometry import continuations, theta_shapes
from theta_group import Core, configurations


SPINS = tuple(product(range(3),repeat=3))
SL = (slice(0,13),slice(13,76),slice(76,121))


@lru_cache(None)
def basis(B, side, retained):
    columns = []
    for s in range(3):
        M = spin_basis(s)[side//2]
        columns.append(M.transpose(1,2,0).reshape(121,-1))
    matrix = Ball(np.concatenate([M.m for M in columns],axis=1),
                  np.concatenate([M.r for M in columns],axis=1))
    return World.from_ball(matrix.T if retained else (B @ matrix).T)


class Packed:
    def __init__(self,sectors,error,size):
        self.sectors,self.error,self.size=sectors,error,size

    def permute(self,order):
        if order==(0,1,2):
            return self
        result={}
        for s,(C,W) in self.sectors.items():
            t=tuple(s[i] for i in order)
            new_C=C.transpose(*order,3)
            new_W=W.reshape(*[2*a+1 for a in s],-1).transpose(*order,3).reshape(W.shape)
            result[t]=(new_C ,new_W)
        return Packed(result,self.error,self.size)


def compress(X):
    """Build a numerical angular basis, then certify its reconstruction error."""
    result={}
    errors=X.r
    for s in SPINS:
        m=[2*a+1 for a in s]
        old=X.m[tuple(SL[a] for a in s)]
        p=[k//j for k,j in zip(old.shape,m)]
        R=np.ascontiguousarray(old.reshape(p[0],m[0],p[1],m[1],p[2],m[2])
                               .transpose(0,2,4,1,3,5)).reshape(np.prod(p),-1)
        n=norm(R)
        G=R.T @ R
        vals, V=np.linalg.eigh(G)
        keep=vals>max(1.e-23,vals[-1]*1.e-13)
        if not np.any(keep):
            errors+=n
            continue
        W=np.ascontiguousarray(V[:,keep])
        C=R @ W
        reconstruction=C @ W.T
        diff=R-reconstruction
        e=norm(diff)
        e+=q(reduction_error(W.shape[1]))*norm(C)*norm(W)
        e+=q(reduction_error(1))*(n+norm(reconstruction))
        e+=diff.size*UNDERFLOW
        errors+=e
        result[s]=(C.reshape(*p,-1),W)
    require(errors < F(1,10**5),'angular compression residual too large')
    return Packed(result,errors,X.cap()+errors)


class Compact:
    def __init__(self,C,paths,store=None):
        self.C,self.paths=C,paths
        self.T=Triples(C,cache_size=1)
        self.store=store
        if store is not None:
            store.mkdir(parents=True,exist_ok=True)
        self.pack=lru_cache(maxsize=48)(self.pack_cached)
        self.radial=lru_cache(maxsize=1024)(self.radial_new)

    def pack_cached(self,*args):
        if self.store is None:
            return self.pack_new(*args)
        label=repr((STATE,'theta-angular-v1',args))
        key=sha256(label.encode()).hexdigest()
        path=self.store/f'{key}.npz'
        if path.exists():
            with np.load(path,allow_pickle=False) as data:
                require(str(data['label'])==label,'angular cache state or role changed')
                sectors={}
                for s in SPINS:
                    name=''.join(map(str,s))
                    if name+'C' in data:
                        sectors[s]=(data[name+'C'],data[name+'W'])
                return Packed(sectors,F(str(data['error'])),F(str(data['size'])))
        pack=self.pack_new(*args)
        arrays=dict(label=np.array(label),error=np.array(str(pack.error)),size=np.array(str(pack.size)))
        for s,(C,W) in pack.sectors.items():
            name=''.join(map(str,s))
            arrays[name+'C'],arrays[name+'W']=C,W
        temp=path.with_suffix('.tmp.npz')
        np.savez_compressed(temp,**arrays)
        temp.replace(path)
        return pack

    def pack_new(self,legs,sides,kind,marked,following):
        C=self.C
        hold=-1
        if kind=='adjacent':
            V=adjacent(self.T,legs,marked,following)
        elif kind in ('field','vacant'):
            hold=marked
            rest=tuple(x for i,x in enumerate(legs) if i!=marked)
            raw=field(C,rest,legs[marked]) if kind=='field' else C.V.value(rest)
            qdims=tuple(1 if i==marked else 121 for i in range(3))
            edims=tuple(121 if i==marked else 1 for i in range(3))
            V=World.from_ball(raw.reshape(qdims)*C.V.edge.reshape(edims))
        else:
            V=self.T.get(legs,None if kind=='raw' else kind)
            if isinstance(kind,int):
                hold=marked
            elif kind=='raw':
                hold=marked
        for i,x in enumerate(sides):
            V=V.axis(basis(C.V.Q,x,i==hold),i,F(1))
        return compress(V)

    def vertex(self,legs,inward,kind=None,marked=-1,following=-1):
        order=tuple(sorted(range(3),key=lambda i:legs[i]))
        perm=tuple(order.index(i) for i in range(3))
        plain=tuple(legs[i] for i in order)
        slot=perm[marked] if marked>=0 else -1
        sides=tuple(e if inward else e^2 for e in plain)
        if kind=='adjacent':
            moved=following if inward else following^2
            sides=tuple(moved if i==slot else x for i,x in enumerate(sides))
        return self.pack(plain,sides,kind,slot,following).permute(perm)

    def radial_new(self,word,kind):
        if len(word)==1:
            i=word[0]^2
            output=[]
            for s in range(3):
                basis0=spin_basis(s)[i//2][s]
                p=basis0.m.shape[-1]
                if kind=='full':
                    M=Ball(np.eye(p))
                elif kind=='mark':
                    M=Ball(np.zeros((p,p)))
                elif s==0:
                    M=basis0.T @ self.C.V.Q @ basis0
                else:
                    M=Ball(np.eye(p))
                output.append(M)
            op=F(0) if kind=='mark' else F(1)
        else:
            output=[row[int(kind=='mark')] for row in self.paths.radial(word)]
            op=max(q(spectral_upper(Ball.stack([M]))[0]) for M in output)
        return tuple(World.from_ball(M) for M in output),op

    def clear(self):
        self.T.clear()
        self.pack.cache_clear()
        self.radial.cache_clear()


def pair(L,R, X, Y):
    """Fuse on the two short arms in the full spin basis, including all sectors."""
    out=[None]*3
    X,xcap=X
    Y,ycap=Y
    for k in L.sectors.keys() & R.sectors.keys():
        i,j,s=k
        A,M=L.sectors[k]
        B,N=R.sectors[k]
        angular=World(M).T @ World(N)
        V=World(A).axis(X[i].T,0).axis(Y[j].T,1)
        W=World(B) @ angular.T
        V=V.reshape(-1,V.m.shape[2],V.m.shape[3]).transpose(0,2,1).reshape(-1,V.m.shape[2])
        W=W.reshape(-1,W.m.shape[2],W.m.shape[3]).transpose(0,2,1).reshape(-1,W.m.shape[2])
        H=V.T @ W
        out[s]=H if out[s] is None else out[s]+H
    # L and R are enclosed independently. The mode actions have operator
    # norms bounded by the largest radial block of each full path.
    delta=(L.error*R.size+L.size*R.error)*xcap*ycap
    for s,p in enumerate((13,21,9)):
        H=out[s]
        if H is None:
            H=World(np.zeros((p,p)))
        # Magnetic folding contracts with the magnetic identity.
        radius=delta*q(np.nextafter(np.sqrt(2*s+1),np.inf))
        out[s]=World(H.m,H.r+radius)
    return tuple(out)


def add_rows(A,B,coefficient=None):
    if coefficient is not None:
        B=tuple(x.scale(coefficient) for x in B)
    return tuple(x+y for x,y in zip(A,B))


def ncap(Y):
    return np.asarray([ceil_float(q(nuclear_upper(Ball(X.m)))+q(ROOTDIM[s])*X.r)
                       for s,X in enumerate(Y)])


def trace_row(Y,X):
    return sum(y.inner(x) for y,x in zip(Y,X[0]))


class CompactCore:
    def __init__(self,K,a,b,c0,c1):
        self.K,self.a,self.b=K,a,b
        self.u=(a[0],b[0],c0)
        self.v=(a[-1]^2,b[-1]^2,c1^2)
        self.L,self.R=K.vertex(self.u,False),K.vertex(self.v,True)
        self.X,self.Y=K.radial(a,'plain'),K.radial(b,'plain')
        self.ordinary=pair(self.L,self.R,self.X,self.Y)

    def fuse(self,L,R):
        return pair(L,R,self.X,self.Y)

    def replace(self,s,K,L,R):
        return pair(L,R,K,self.Y) if s==0 else pair(L,R,self.X,K)

    def gradient(self):
        K,C=self.K,self.K.C
        S=self.u
        T=self.v
        w=self.fuse(K.vertex(S,False,'local'),self.R)
        w=add_rows(w,self.fuse(self.L,K.vertex(T,True,'local')))
        for side,word in enumerate((self.a,self.b)):
            e,z=word[0],word[-1]^2
            if len(word)==1:
                I=K.radial(word,'full')
                for i,j,c in link_entries(e):
                    E=self.replace(side,I,K.vertex(S,False,i,side),K.vertex(T,True,j,side))
                    w=add_rows(w,E,Ball.fraction(c))
                E=self.replace(side,I,K.vertex(S,False,'raw',side),K.vertex(T,True,'raw',side))
                w=add_rows(w,E,-C.b[e])
                E=self.replace(side,I,K.vertex(S,False,'field',side),K.vertex(T,True,'vacant',side))
                w=add_rows(w,E,Ball(-1.))
                E=self.replace(side,I,K.vertex(S,False,'vacant',side),K.vertex(T,True,'field',side))
                w=add_rows(w,E,Ball(-1.))
                continue
            w=add_rows(w,self.replace(side,K.radial(word,'mark'),self.L,self.R))
            L=K.vertex(S,False,'adjacent',side,word[1])
            R=K.vertex(T,True,'adjacent',side,word[-2]^2)
            w=add_rows(w,self.replace(side,K.radial(word[1:],'plain'),L,self.R))
            w=add_rows(w,self.replace(side,K.radial(word[:-1],'plain'),self.L,R))
        return w

    def end(self,left,x):
        K=self.K
        return self.fuse(K.vertex(self.u,False,'adjacent',2,x),self.R) if left else self.fuse(
                        self.L,K.vertex(self.v,True,'adjacent',2,x))


@lru_cache(maxsize=512)
def explicit(a,b,target,forbid,lower,upper):
    out={}
    for c in continuations(a,b,target,forbid,lower,upper):
        out.setdefault((c[0],c[-1]),[]).append(c)
    return out


def charge(K,item,minimum,cut,direct_max):
    a,b,target,forbid,c0,c1=item
    m=len(a)+len(b)
    p0,p1=DIR[c0],add(target,c1^2)
    i,j=c0^2,c1^2
    core=CompactCore(K,a,b,c0,c1)
    Y0,Yd0=core.ordinary,core.gradient()
    Y,Yd=ncap(Y0),ncap(Yd0)
    L,R={},{}
    for x in range(4):
        after=add(p0,x)
        if x!=c0^2 and after not in forbid and after not in ((0,0),target):
            H=core.end(True,x)
            L[x]=(after,H,ncap(H))
        before=add(p1,x^2)
        if x!=c1^2 and before not in forbid and before not in ((0,0),target):
            H=core.end(False,x^2)
            R[x]=(before,H,ncap(H))
    w=d=F(0)
    count=0
    for c in explicit(a,b,target,forbid,minimum-m,direct_max-m).get((c0,c1),()):
        v=m+len(c)-1
        X=K.radial(c,'plain')
        Q=K.radial(c,'mark')
        H=K.radial(c[1:],'plain')
        J=K.radial(c[:-1],'plain')
        M=trace_row(Y0,X)
        D=trace_row(Yd0,X)+trace_row(Y0,Q)
        D+=trace_row(L[c[1]][1],H)+trace_row(R[c[-2]][1],J)
        w+=v*A**(v-1)*q(M.absolute_upper())
        d+=A**v*q(D.absolute_upper())
        count+=1
    lo=max(len(b),3,minimum-m,direct_max+1-m)
    lo+=(len(b)-lo)%2

    def sp(t,i,j,x,y,mark=False):
        return K.paths.sample(t,i,j,x[0]-y[0],x[1]-y[1],mark)

    for c in range(lo,cut+1,2):
        t=c-1
        M=sp(t,i,j,target,p0)
        W=q(iprod(Y,M))
        D=q(iprod(Yd,M))+q(iprod(Y,sp(t,i,j,target,p0,True)))
        D+=sum(q(iprod(H,sp(t-1,x^2,j,target,after))) for x,(after,_,H) in L.items())
        D+=sum(q(iprod(H,sp(t-1,i,x^2,p1,p0))) for x,(prior,_,H) in R.items())
        n=m+c-1
        w+=n*A**(n-1)*W
        d+=A**n*D
    c=max(lo,cut+1)
    c+=(len(b)-c)%2
    O,F0,G=moments(c-1)
    linear=lambda a,b:sum(q(x)*y for x,y in zip(a,b))
    w+=A**(m-1)*(m*linear(Y,O)+linear(Y,F0))
    cost=linear(Yd,O)+linear(Y,G)
    cost+=sum(linear(H,tuple(o/l for o,l in zip(O,LAMBDA))) for _,_,H in (*L.values(),*R.values()))
    d+=A**m*cost
    return w,d,count


def controls(K):
    for e in (7,10):
        a,b,c=next(theta_shapes(e,e))
        core=CompactCore(K,a,b,c[0],c[-1])
        X=K.radial(c,'plain')
        w=trace_row(core.ordinary,X)
        d=trace_row(core.gradient(),X)+trace_row(core.ordinary,K.radial(c,'mark'))
        d+=trace_row(core.end(True,c[1]),K.radial(c[1:],'plain'))
        d+=trace_row(core.end(False,c[-2]^2),K.radial(c[:-1],'plain'))
        other=Core(K.C,K.T,K.paths,a,b,c[0],c[-1])
        v,h=other.weight(c)
        print("compact check before comparison",e,[U.endpoints() for U in (v,w,h,d)],flush=True)
        for X,Y in ((v,w),(h,d)):
            lo,hi=(X-Y).endpoints()
            require(lo<=0<=hi,'compact theta check fails')
        print('compact and independently grouped full theta agreement',e,w.endpoints(),d.endpoints(),flush=True)


def main():
    p=argparse.ArgumentParser()
    p.add_argument('section',choices=('controls','4','6','8'))
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int)
    p.add_argument('--direct-max',type=int,default=14)
    p.add_argument('--cut',type=int,default=22)
    p.add_argument('--minimum',type=int,default=10)
    p.add_argument('--packs',type=Path)
    a=p.parse_args()
    C=pin_model()
    P=ExactPaths(C,a.section!='controls',a.cut)
    K=Compact(C,P,a.packs)
    if a.section=='controls':
        controls(K)
        return
    entries=tuple(configurations(int(a.section)))
    w=d=F(0)
    count=0
    test=entries[a.start:a.stop]
    for item in test:
        x,y,c=charge(K,item,a.minimum,a.cut,a.direct_max)
        w+=x
        d+=y
        count+=c
    print(json.dumps(dict(family='theta-compact',section=int(a.section),start=a.start,
                          stop=a.stop,count=len(test),total=len(entries),exact_count=count,
                          cut=a.cut,minimum=a.minimum,direct_max=a.direct_max,
                          ordinary=ceil_float(w),derivative=ceil_float(d))),flush=True)


if __name__=='__main__':
    main()
