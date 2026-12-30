"""Binary64 centers with outward Frobenius errors for rank-three contractions."""
from fractions import Fraction as F
from functools import lru_cache

import numpy as np

from common import Ball, ceil_float, q
from ball import TINY, enclosing_norm_radius, reduction_error, up, upper_reduction
from exact_tensor import D, G
from local_bounds import FrobeniusChecker
from local_checker import P, ZOPS

UNDERFLOW = F.from_float(TINY)


def norm(m):
    v = m.ravel()
    return q(up(np.sqrt(upper_reduction(np.dot(v,v),v.size))))


class World:
    """Represent an exact array within a Frobenius ball about its dyadic center."""

    def __init__(self, m, r=F(0)):
        self.m = np.asarray(m, dtype=np.float64)
        self.r = r

    @classmethod
    def from_ball(cls, x):
        return cls(x.m, q(enclosing_norm_radius(x)))

    @property
    def N(self):
        if not hasattr(self, '_N'):
            self._N = norm(self.m)
        return self._N

    def cap(self):
        return self.N+self.r

    @property
    def T(self):
        return self.transpose(*reversed(range(self.m.ndim)))

    def transpose(self, *axes):
        ans = World(self.m.transpose(axes), self.r)
        ans._N = self.N
        return ans

    def reshape(self, *shape):
        ans = World(self.m.reshape(shape), self.r)
        ans._N = self.N
        return ans

    def moveaxis(self, source, dest):
        ans = World(np.moveaxis(self.m, source, dest), self.r)
        ans._N = self.N
        return ans

    def __neg__(self):
        ans = World(-self.m, self.r)
        ans._N = self.N
        return ans

    def __add__(self, other):
        if isinstance(other,int) and other==0:
            return self
        center = self.m+other.m
        error = self.r+other.r+q(reduction_error(1))*(self.N+other.N)
        return World(center,error+center.size*UNDERFLOW)

    __radd__ = __add__

    def __sub__(self, other):
        return self+(-other)

    def scale(self, v):
        x = World.from_ball(v)
        assert x.m.ndim == 0
        m = self.m*x.m
        e = x.cap()*self.r+x.r*self.N+q(reduction_error(1))*x.N*self.N
        return World(m,e+m.size*UNDERFLOW)

    def mm(self, B, left_op=None):
        out = self.m @ B.m
        left = self.cap() if left_op is None else left_op
        err = left*B.r+self.r*B.N
        err += q(reduction_error(self.m.shape[-1]))*self.N*B.N
        err += out.size*UNDERFLOW
        return World(out,err)

    def __matmul__(self, B):
        return self.mm(B)

    def axis(self, matrix, axis, exact_op=None):
        X = self.moveaxis(axis,0)
        Y = matrix.mm(X.reshape(X.m.shape[0],-1),exact_op)
        return Y.reshape(matrix.m.shape[0],*X.m.shape[1:]).moveaxis(0,axis)

    def inner(self, X):
        Y = self.reshape(1,-1) @ X.reshape(-1,1)
        val = float(Y.m[0,0])
        return Ball(val,ceil_float(Y.r))


class Triples:
    def __init__(self,C,cache_size=8):
        self.C = C
        self.V = C.V
        self.F = FrobeniusChecker(C.V,C)
        self.projector = World.from_ball(C.V.Q)
        self.raw_cache = lru_cache(maxsize=cache_size)(self.unsorted)

    def clear(self):
        self.raw_cache.cache_clear()

    def unsorted(self, legs, mode):
        V = self.V
        if mode is None or isinstance(mode,int):
            return World.from_ball(V.value(legs,mode))
        assert mode == 'local'
        A = V.gauged_ket(legs)
        B, repair = self.F.linear_action(A,legs)
        order = (*[1+j for j in legs],0,*[1+j for j in range(4) if j not in legs])
        X = A.transpose(order).reshape(D**3,-1)
        Y = B.transpose(order).reshape(D**3,-1)
        matrix = Y @ X.T
        term = matrix.reshape((D,)*6).transpose(0,3,1,4,2,5).reshape(P,P,P)*V.a
        correction = Ball.fraction(V.tau)*repair
        for i,e in enumerate(legs):
            leg = V.residuals[e].reshape(-1)*V.w
            correction = correction*leg.reshape((1,)*i+(P,)+(1,)*(2-i))
        return World.from_ball(term+correction)

    def get(self, legs, mode=None):
        order = tuple(sorted(legs))
        keys = tuple(order.index(leg) for leg in legs)
        return self.raw_cache(order,mode).transpose(*keys)

    def project(self, T, axes):
        for i in axes:
            T = T.axis(self.projector,i,F(1))
        return T


def adjacent(T, legs, side, following):
    """Fuse a trivalent vertex and its marked edge to a degree-two vertex."""
    from common import field, outer
    from local_checker import link_entries
    C,V = T.C,T.C.V
    e = legs[side]
    rest = (e^2,following)
    raw = T.get(legs)
    marked = sum(T.get(legs,i).axis(World.from_ball(V.value(rest,j)).T,side).scale(Ball.fraction(c))
                 for i,j,c in link_entries(e))
    marked -= raw.axis(World.from_ball(V.value(rest)).T,side).scale(C.b[e])
    correction = outer(field(C,(following,),e^2),V.edge)
    marked -= raw.axis(World.from_ball(correction),side)
    return marked
