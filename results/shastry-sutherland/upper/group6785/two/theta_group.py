"""Exact LP3 short-pair fusion for theta arms."""
import argparse
from fractions import Fraction as F
from functools import lru_cache
import json

import numpy as np

from common import (A, Ball, DIR, EXACT, ExactPaths, LAMBDA, ROOTDIM, add, ceil_float, field,
                    iprod, link_entries, moments, nuclear_upper, outer, pin_model, q,
                    radial_pair, require)
from certified_branches import shape_scan
from frobenius import Triples, World
from geometry import continuations, core_pairs, edge_set, theta_shapes
from local_checker import P, scalar_interval


def pair(W,L,R, X, Y):
    """Contract both short-arm matrices, leaving the two long-arm ports."""
    L = L.axis(W(X).T,0).axis(W(Y).T,1)
    return L.reshape(-1,P).T @ R.reshape(-1,P)


class Core:
    def __init__(self,C,T,paths,a,b,c0,c1):
        self.C, self.T, self.paths = C,T,paths
        self.a, self.b = a,b
        self.start = (a[0],b[0],c0)
        self.stop = (a[-1]^2,b[-1]^2,c1^2)
        self.ports = (c0,c1^2)
        self.L,self.R = T.get(self.start),T.get(self.stop)
        self.X,self.Y = (paths.raw(w) for w in (a,b))
        self.plain = self.fuse(self.L,self.R)

    def fuse(self,L,R,X=None,Y=None):
        return pair(World.from_ball,L,R,self.X if X is None else X,
                    self.Y if Y is None else Y)

    def altered(self, side, L, R, matrix):
        return self.fuse(L,R,X=matrix) if side==0 else self.fuse(L,R,Y=matrix)

    def absent(self, legs, side):
        rest = tuple(d for i,d in enumerate(legs) if i!=side)
        C = field(self.C,rest,legs[side])
        shape = tuple(1 if i==side else P for i in range(3))
        vshape = tuple(P if i==side else 1 for i in range(3))
        return World.from_ball(C.reshape(shape)*self.C.V.edge.reshape(vshape))

    def fused_derivative(self, broken=False):
        C,T,paths = self.C,self.T,self.paths
        V = C.V
        out = self.fuse(T.get(self.start,'local'),self.R)
        out += self.fuse(self.L,T.get(self.stop,'local'))
        for side,word in enumerate((self.a,self.b)):
            e,z=word[0],word[-1]^2
            if len(word)==1:
                identity = Ball(np.eye(P))
                for i,j,c in link_entries(e):
                    R = self.altered(side,T.get(self.start,i),T.get(self.stop,j),identity)
                    out += R.scale(Ball.fraction(c))
                out -= self.altered(side,self.L,self.R,identity).scale(C.b[e])
                if not broken:
                    out -= self.altered(side,self.absent(self.start,side),self.R,identity)
                    out -= self.altered(side,self.L,self.absent(self.stop,side),identity)
                continue
            out += self.altered(side,self.L,self.R,paths.raw(word,True))
            out -= self.plain.scale(C.b[e]+C.b[z])
            x,y=word[1],word[-2]^2
            tail,head=paths.raw(word[1:]),paths.raw(word[:-1])
            for i,j,c in link_entries(e):
                X = V.value((e^2,x),j) @ tail
                out += self.altered(side,T.get(self.start,i),self.R,X).scale(Ball.fraction(c))
            for i,j,c in link_entries(z):
                Y = head @ V.value((y,z^2),j)
                out += self.altered(side,self.L,T.get(self.stop,i),Y).scale(Ball.fraction(c))
            if not broken:
                X = outer(V.edge,(field(C,(x,),e^2) @ tail).reshape(-1))
                Y = outer((head @ field(C,(y,),z^2)).reshape(-1),V.edge)
                out -= self.altered(side,self.L,self.R,X)
                out -= self.altered(side,self.L,self.R,Y)
        return out

    def prepare_end(self,left):
        e = self.ports[0 if left else 1]
        if left:
            return {i:self.fuse(self.T.get(self.start,i),self.R) for i,_,_ in link_entries(e)}
        return {i:self.fuse(self.L,self.T.get(self.stop,i)) for i,_,_ in link_entries(e)}

    def fuse_end(self,left,x,spins,broken=False):
        C,V = self.C,self.C.V
        u,z = self.ports
        base = self.plain
        if left:
            out = sum((World.from_ball(V.value((u^2,x),j)).T @ spins[i]).scale(Ball.fraction(c))
                      for i,j,c in link_entries(u))
            out -= (World.from_ball(V.value((u^2,x))).T @ base).scale(C.b[u])
            if not broken:
                co = World.from_ball(field(C,(x,),u^2)).reshape(P,1)
                out -= co @ (World.from_ball(V.edge).reshape(1,P) @ base)
        else:
            out = sum((spins[i] @ World.from_ball(V.value((x,z^2),j)).T).scale(Ball.fraction(c))
                      for i,j,c in link_entries(z))
            out -= (base @ World.from_ball(V.value((x,z^2))).T).scale(C.b[z])
            if not broken:
                co = World.from_ball(field(C,(x,),z^2)).reshape(1,P)
                out -= (base @ World.from_ball(V.edge).reshape(P,1)) @ co
        return out

    def weight(self, word, broken=False):
        P = self.paths
        X = P.raw(word)
        v = self.plain.inner(World.from_ball(X))
        d = self.fused_derivative(broken).inner(World.from_ball(X))
        d += self.plain.inner(World.from_ball(P.raw(word,True)))
        for left,x,w in ((True,word[1],word[1:]),(False,word[-2]^2,word[:-1])):
            end = self.fuse_end(left,x,self.prepare_end(left),broken)
            d += end.inner(World.from_ball(P.raw(w)))
        return v,d


def ncap(T, i, j, projection):
    # The folding operator is bounded by the square root of the magnetic dimension.
    W = projection.mm(T,F(1)).T
    W = projection.mm(W,F(1)).T
    return np.asarray([ceil_float(q(nuclear_upper(X))+q(m)*W.r)
                       for X,m in zip(radial_pair(Ball(W.m),i,j),ROOTDIM)])


def linear(xs, ys):
    return sum(q(a)*b for a,b in zip(xs,ys))


@lru_cache(maxsize=512)
def explicit(a,b,target,forbid,lower,upper):
    out={}
    for c in continuations(a,b,target,forbid,lower,upper):
        out.setdefault((c[0],c[-1]),[]).append(c)
    return out


def sum_one(C,T,paths,geometry,minimum,cut,direct_max):
    a,b,target,forbid,c0,c1 = geometry
    m=len(a)+len(b)
    p0=DIR[c0]
    p1=add(target,c1^2)
    i,j=c0^2,c1^2
    core=Core(C,T,paths,a,b,c0,c1)
    plain=core.plain
    grad=core.fused_derivative()
    Y=ncap(plain,i,j,T.projector)
    Yd=ncap(grad,i,j,T.projector)
    SL,SR=core.prepare_end(True),core.prepare_end(False)
    L,R=[],[]
    DL,DR={},{}
    for x in range(4):
        after=add(p0,x)
        if x!=c0^2 and after not in forbid and after not in ((0,0),target):
            DL[x]=core.fuse_end(True,x,SL)
            H=ncap(DL[x],x^2,j,T.projector)
            L.append((x^2,after,H))
        prior=add(p1,x^2)
        if x!=c1^2 and prior not in forbid and prior not in ((0,0),target):
            DR[x]=core.fuse_end(False,x^2,SR)
            H=ncap(DR[x],i,x^2,T.projector)
            R.append((x^2,prior,H))
    lo=max(len(b),3,minimum-m,direct_max+1-m)
    lo+=(len(b)-lo)%2

    def sp(t,i,j,x,y,mark=False):
        return paths.sample(t,i,j,x[0]-y[0],x[1]-y[1],mark)

    w=d=F(0)
    exact_count=0
    for c in explicit(a,b,target,forbid,minimum-m,direct_max-m).get((c0,c1),()):
        X=World.from_ball(paths.raw(c))
        W=plain.inner(X)
        D=grad.inner(X)+plain.inner(World.from_ball(paths.raw(c,True)))
        D+=DL[c[1]].inner(World.from_ball(paths.raw(c[1:])))
        D+=DR[c[-2]].inner(World.from_ball(paths.raw(c[:-1])))
        n=m+len(c)-1
        w+=n*A**(n-1)*q(W.absolute_upper())
        d+=A**n*q(D.absolute_upper())
        exact_count+=1
    for c in range(lo,cut+1,2):
        t=c-1
        M=sp(t,i,j,target,p0)
        W=q(iprod(Y,M))
        D=q(iprod(Yd,M))+q(iprod(Y,sp(t,i,j,target,p0,True)))
        D+=sum(q(iprod(H,sp(t-1,x,j,target,after))) for x,after,H in L)
        D+=sum(q(iprod(H,sp(t-1,i,x,p1,p0))) for x,prior,H in R)
        n=m+c-1
        w+=n*A**(n-1)*W
        d+=A**n*D
    c=max(lo,cut+1)
    c+=(len(b)-c)%2
    O,F0,G=moments(c-1)
    w+=A**(m-1)*(m*linear(Y,O)+linear(Y,F0))
    charge=linear(Yd,O)+linear(Y,G)
    charge+=sum(linear(H,tuple(o/l for o,l in zip(O,LAMBDA))) for _,_,H in L+R)
    d+=A**m*charge
    return w,d,exact_count


def configurations(perimeter):
    for a,b,target,forbid in core_pairs(perimeter):
        for c0 in range(4):
            if c0 in (a[0],b[0]):
                continue
            for c1 in range(4):
                if c1 in (a[-1],b[-1]):
                    continue
                p0,p1 = DIR[c0],add(target,c1^2)
                if p0 not in forbid and p0!=target and p1 not in forbid and p1!=(0,0):
                    yield a,b,target,forbid,c0,c1


def controls(C,T,paths):
    shapes=shape_scan()
    ref={}
    for log in (EXACT/'logs').glob('branch-*.log'):
        lines=log.read_text().splitlines()
        require(lines[-1].startswith('Light exit 0,'),'invalid frozen branch reference')
        for line in lines:
            if line.startswith('{"stage": "certified short branch"'):
                row=json.loads(line)
                ref[row['index']]=row
    require(len(ref)==24,'incomplete frozen branch reference')
    for word in (next(theta_shapes(7,7)),next(theta_shapes(9,9))):
        a,b,c=word
        if len(a)!=1:
            raise ValueError('expected direct core for the raw control')
        core=Core(C,T,paths,a,b,c[0],c[-1])
        w,d=core.weight(c)
        idx=shapes.index(tuple(sorted(edge_set(word))))
        w_lo,w_hi=scalar_interval(w)
        d_lo,d_hi=scalar_interval(d)
        row=ref[idx]
        dw,dd=(w_lo-row['w'][1],w_hi-row['w'][0]),(d_lo-row['d'][1],d_hi-row['d'][0])
        print('grouped raw check',word,scalar_interval(w),scalar_interval(d),dw,dd,flush=True)
        require(dw[0]<=0<=dw[1] and dd[0]<=0<=dd[1], 'full subset control disjoint')
        bug=core.weight(c,broken=True)[1]
        interval=scalar_interval(bug-d)
        print('omitted correction difference',interval,flush=True)
        require(interval[1]<0 or interval[0]>0,'dropped edge field control passed')
    print('theta raw comparisons passed',flush=True)


def main():
    p=argparse.ArgumentParser()
    p.add_argument('section',choices=('controls','4','6','8','count'))
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int)
    p.add_argument('--cut',type=int,default=22)
    p.add_argument('--minimum',type=int,default=10)
    p.add_argument('--direct-max',type=int,choices=(9,14),default=9)
    a=p.parse_args()
    if a.section=='count':
        print('number of grouped short core configurations',
              {m:len(tuple(configurations(m))) for m in (4,6,8)},flush=True)
        return
    C=pin_model()
    T=Triples(C,cache_size=4)
    paths=ExactPaths(C,a.section!='controls',a.cut)
    if a.section=='controls':
        controls(C,T,paths)
        return
    entries=tuple(configurations(int(a.section)))
    w=d=F(0)
    exact_count=0
    for item in entries[a.start:a.stop]:
        x,y,n=sum_one(C,T,paths,item,a.minimum,a.cut,a.direct_max)
        w+=x
        d+=y
        exact_count+=n
    result=dict(family='theta-group',section=int(a.section),start=a.start,
                stop=a.stop,count=len(entries[a.start:a.stop]),total=len(entries),
                cut=a.cut,minimum=a.minimum,ordinary=ceil_float(w),
                derivative=ceil_float(d))
    if a.direct_max==14:
        result.update(family='theta-exact',direct_max=14,exact_count=exact_count)
    print(json.dumps(result),flush=True)


if __name__=='__main__':
    main()
