"""Bound trivalent contractions with a sparse approximate center.

Retain the complete Frobenius error in each operation. Charge any discarded
part to the radius, even if one expects exact magnetic selection.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
import numpy as np
from ball import Ball, reduction_error, enclosing_norm_radius
from exact_tensor import JS,D
from local_checker import ZOPS, P
from frobenius import World, Triples, UNDERFLOW, norm
from common import q

def hypot_upper(vals):
    v=sum(x*x for x in vals)
    if not v:return F(0)
    y=float(np.sqrt(float(v)))
    while q(y)**2<v:y=float(np.nextafter(y,np.inf))
    return q(y)
def bounded_norm(x):
    a=x.ravel()
    return hypot_upper(norm(a[i:i+(1<<22)]) for i in range(0,a.size,1<<22))
def step(n):return q(reduction_error(n))
def pieces(k):
    return {int(x):np.flatnonzero(k==x) for x in np.unique(k)}
MAG=np.array([j-i for j in JS for i in range(2*j+1)])
GRID=pieces(np.subtract.outer(MAG,MAG).ravel())
assert P==D**2 and MAG.shape==(D,)
def trim(M):
    def unused(c):
        rest=M.m.copy()
        for i,a in GRID.items():rest[np.ix_(a,GRID[c*i])]=0.
        return norm(rest)
    f,r=min((unused(c),c) for c in [1,-1])
    assert f<F(1,10**7)
    return r,f

class Mag:
    def __init__(self, data, radius, grids=None):
        self.data=data
        self.grids=grids or (GRID,GRID,GRID)
        self.r=radius
        assert all(v.shape==tuple(len(g[k]) for g,k in zip(self.grids,key)) for key,v in data.items())
        assert radius>=0
    def cap(self):return self.N+self.r
    @property
    def N(self):
        if not hasattr(self,'_N'):self._N=hypot_upper(norm(v) for v in self.data.values())
        return self._N
    def dense(self):
        x=np.zeros((P,P,P))
        for k,v in self.data.items():
            x[np.ix_(*(g[j] for g,j in zip(self.grids,k)))]=v
        out=World(x,self.r)
        out._N=self.N
        return out
    def transpose(self,*axes):
        assert sorted(axes)==[0,1,2]
        return Mag({tuple(k[i] for i in axes):v.transpose(*axes) for k,v in self.data.items()},
                   self.r,tuple(self.grids[i] for i in axes))
    def __add__(self,other):
        if isinstance(other,int) and other==0:return self
        assert all(x is y for x,y in zip(self.grids,other.grids))
        result=dict(self.data)
        for k,v in other.data.items():
            result[k]=v if k not in result else result[k]+v
        return Mag(result,self.r+other.r+step(1)*(self.N+other.N)+P**3*UNDERFLOW,self.grids)
    __radd__=__add__
    def __neg__(self):return Mag({k:-v for k,v in self.data.items()},self.r,self.grids)
    def __sub__(self,other):return self+(-other)
    def scale(self,b):
        w=World.from_ball(b)
        assert w.m.ndim==0
        return Mag({k:v*w.m for k,v in self.data.items()},
                   self.r*w.cap()+self.N*(w.r+step(1)*w.N)+P**3*UNDERFLOW,self.grids)
    def axis(self,matrix,axis,exact_op=None):
        assert self.grids[axis] is GRID and matrix.m.shape[1]==P
        if matrix.m.shape[0]!=P:
            # Only the separate low-dimensional comparison takes this path.
            return self.dense().axis(matrix,axis,exact_op)
        if exact_op is None:
            s,f=trim(matrix)
            out=GRID
            dest={k:s*k for k in GRID}
        else:
            # Select one input sector for each output row. Pay the discarded norm.
            assert exact_op==1
            ix=np.empty(P,int)
            for k,a in GRID.items():ix[a]=k
            rowids=ix[np.argmax(np.abs(matrix.m),axis=1)]
            out=pieces(rowids)
            rest=matrix.m.copy()
            for i,a in out.items():rest[np.ix_(a,GRID[i])]=0.
            f=norm(rest)
            assert f<F(1,10**7)
            dest={k:k for k in GRID}
        grids=list(self.grids);grids[axis]=out
        blocks={}
        for k,v in self.data.items():
            t=k[axis]
            if dest[t] not in out:continue
            m=matrix.m[np.ix_(out[dest[t]],GRID[t])]
            z=np.moveaxis(v,axis,0)
            y=m@z.reshape(z.shape[0],-1)
            shape=(len(m),)+z.shape[1:]
            b=k[:axis]+(dest[t],)+k[axis+1:]
            assert b not in blocks
            blocks[b]=np.moveaxis(y.reshape(shape),0,axis)
        cap=matrix.cap() if exact_op is None else exact_op
        e=cap*self.r+(matrix.r+f+step(P)*matrix.N)*self.N+P**3*UNDERFLOW
        return Mag(blocks,e,tuple(grids))
@lru_cache(4)
def gather(legs):
    # Partition rows of the ket matrix by their total signed weight.
    sg=tuple((1,1,-1,-1)[i] for i in legs)
    z=sum(np.ix_(*(s*MAG for s in sg))).ravel()
    groups=list(pieces(z).values())
    offsets=np.empty(len(z),np.int32)
    within=offsets.copy()
    size=0
    for ids in groups:
        within[ids]=np.arange(len(ids))
        offsets[ids]=size+len(ids)*within[ids]
        size+=len(ids)**2
    assert size<2**24
    where={}
    for key in product(GRID,repeat=3):
        if sum(x*y for x,y in zip(sg,key)):continue
        vals=[GRID[t].astype(np.int32) for t in key]
        def flat(left):
            return sum(v*D**(2-i) for i,v in enumerate(np.ix_(*(
                t//D if left else t%D for t in vals))))
        i,j=flat(True),flat(False)
        assert np.array_equal(z[i],z[j])
        where[key]=offsets[i]+within[j]
    assert sum(u.size for u in where.values())==size
    return groups,size,where

def raw(self,legs,mode):
    V=self.V
    A=V.gauged_ket(legs)
    if mode is None:B,repair=A,Ball(1.)
    elif mode=='local':B,repair=self.F.linear_action(A,legs)
    else:
        assert type(mode) is int and 0<=mode<4
        B=A*ZOPS[mode].reshape(16,1,1,1,1)
        repair=None
    order=tuple(1+j for j in legs)+(0,)+tuple(1+j for j in range(4) if j not in legs)
    X=World.from_ball(A.transpose(order).reshape(D**3,-1))
    Y=X if A is B else World.from_ball(B.transpose(order).reshape(D**3,-1))
    groups,size,where=gather(legs)
    # A column of X is supported in at most one sector. Remove from Y
    # only coefficients without support in this sector. Bound all leakage.
    seen=np.zeros(X.m.shape[1],bool)
    used=Y.m.copy()
    values=np.empty(size)
    offset=0
    for ix in groups:
        cols=np.flatnonzero(np.any(X.m[ix]!=0,axis=0))
        assert not np.any(seen[cols])
        seen[cols]=True
        ii=np.ix_(ix,cols)
        used[ii]=0.
        h=len(ix)
        values[offset:offset+h*h].reshape(h,h)[:]=Y.m[ii]@X.m[ii].T
        offset+=h*h
    assert offset==size
    leakage=norm(used)
    assert leakage<F(1,10**6)
    e=Y.cap()*X.r+(Y.r+leakage+step(X.m.shape[1])*Y.N)*X.N+P**3*UNDERFLOW
    z=Mag({k:values[ix] for k,ix in where.items()},e).scale(Ball.fraction(V.a))
    if repair is not None:
        t=Ball.fraction(V.tau)*repair
        for i,j in enumerate(legs):
            v=V.residuals[j].reshape(P)*V.w
            omit=v.m.copy()
            omit[GRID[0]]=0.
            # The unrounded component intervals may be nonzero outside.
            # The center support must still pass an exact zero test.
            assert not np.any(omit)
            val=World.from_ball(v)
            if i==0:rz=World.from_ball(t)
            block=rz.m[...,None]*v.m[GRID[0]]
            rr=rz.r*val.cap()+rz.N*(val.r+step(1)*val.N)+P**(i+1)*UNDERFLOW
            rz=World(block,rr)
        z=z+Mag({(0,0,0):rz.m},rz.r)
    return z

def pair(raw,edge,slot):
    # Split the exposed vacuum leg. Keep each nonzero charge block.
    v=World.from_ball(edge)
    r=World.from_ball(raw)
    unused=v.m.copy()
    unused[GRID[0]]=0.
    assert not np.any(unused)
    blocks={}
    for i,j in product(GRID,repeat=2):
        b=r.m[np.ix_(GRID[i],GRID[j])]
        if not np.any(b):continue
        y=b[:,:,None]*v.m[GRID[0]]
        key=[i,j];key.insert(slot,0)
        blocks[tuple(key)]=np.moveaxis(y,2,slot)
    radius=r.r*v.cap()+r.N*(v.r+step(1)*v.N)+P**3*UNDERFLOW
    return Mag(blocks,radius)

def expand(x):return x.dense() if isinstance(x,Mag) else x

def enable():
    Triples.unsorted=raw
    print('bounded trivalent kernel',D,tuple(len(v) for v in GRID.values()),flush=True)
