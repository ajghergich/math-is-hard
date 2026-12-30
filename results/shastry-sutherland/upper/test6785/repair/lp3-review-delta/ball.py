"""Binary64 entrywise enclosures with outward rounding and dot-product bounds."""

from fractions import Fraction

import numpy as np


# A deliberately coarse absolute allowance for underflow. Every check uses
# arrays with at most 2**24 terms per reduction, and finite intermediate values.
TINY = 2.0**-900


def up(x):
    return np.nextafter(x, np.inf)


def down(x):
    return np.nextafter(x, -np.inf)


def positive_add(a, b):
    return up(a+b)


def positive_mul(a, b):
    return up(a*b)


def err_round(midpoint):
    return up(up(np.ldexp(np.abs(midpoint), -52)) + TINY)


def reduction_error(n):
    # (n+4)2^-50 is an upper bound for gamma_(2n+2) and for the
    # conversion of a rounded positive reduction to an upper bound.
    assert 0 <= n <= 2**24
    return (n+4)*2.0**-50


def upper_reduction(midpoint, n):
    return up(up(midpoint * (1+reduction_error(n))) + TINY)


def upper_mm(a, b):
    return upper_reduction(a @ b, a.shape[-1])


def upper_sum(array, axis=None):
    n = array.size if axis is None else array.shape[axis]
    return upper_reduction(array.sum(axis=axis), n)


def fraction_pair(x):
    assert isinstance(x, Fraction)
    m = float(x)
    r = abs(x-Fraction.from_float(m))
    return m, up(float(r)) if r else 0.0


class Ball:
    """The exact entries lie within radius of midpoint."""

    def __init__(self, midpoint, radius=0.):
        self.m = np.asarray(midpoint, dtype=np.float64)
        self.r = np.broadcast_to(np.asarray(radius, dtype=np.float64), self.m.shape)

    @staticmethod
    def fraction(x):
        return Ball(*fraction_pair(x))

    @staticmethod
    def fractions(xs):
        ms, rs = zip(*(fraction_pair(x) for x in xs))
        return Ball(ms, rs)

    @staticmethod
    def dyadics(a, bits):
        assert a.dtype == np.int64
        mid = np.ldexp(a.astype(np.float64), -bits)
        radius = np.where(np.abs(a) <= (1 << 53), 0., err_round(mid))
        return Ball(mid, radius)

    @staticmethod
    def stack(rows, axis=0):
        return Ball(np.stack([x.m for x in rows], axis=axis),
                    np.stack([x.r for x in rows], axis=axis))

    def absolute_upper(self):
        return up(np.abs(self.m)+self.r)

    def endpoints(self):
        return down(self.m-self.r), up(self.m+self.r)

    def inf_upper(self):
        assert self.m.ndim <= 2
        if self.m.ndim <= 1:
            value = self.absolute_upper().max()
        else:
            value = upper_sum(self.absolute_upper(), axis=1).max()
        assert np.isfinite(value)
        return value

    def frob_upper(self):
        u = self.absolute_upper()
        value = up(np.sqrt(upper_sum(positive_mul(u, u))))
        assert np.isfinite(value)
        return value

    def trace(self):
        return Ball(np.diagonal(self.m, axis1=-2, axis2=-1),
                    np.diagonal(self.r, axis1=-2, axis2=-1)).sum(axis=-1)

    def sqrt(self):
        low, high = self.endpoints()
        assert np.all(low >= 0)
        m = np.sqrt(self.m)
        r = up(np.maximum(m-down(np.sqrt(low)), up(np.sqrt(high))-m))
        return Ball(m, r)

    def reciprocal(self):
        low, high = self.endpoints()
        assert np.all(low*high > 0)
        m = 1/self.m
        r = up(np.maximum(m-down(1/high), up(1/low)-m))
        return Ball(m, r)

    def reshape(self, *shape):
        return Ball(self.m.reshape(*shape), self.r.reshape(*shape))

    def transpose(self, *axes):
        return Ball(self.m.transpose(*axes), self.r.transpose(*axes))

    @property
    def T(self):
        return self.transpose()

    def moveaxis(self, source, destination):
        return Ball(np.moveaxis(self.m, source, destination),
                    np.moveaxis(self.r, source, destination))

    def __getitem__(self, index):
        return Ball(self.m[index], self.r[index])

    def __neg__(self):
        return Ball(-self.m, self.r)

    def __add__(self, other):
        b = convert(other)
        m = self.m + b.m
        r = positive_add(positive_add(self.r, b.r), err_round(m))
        return Ball(m, r)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-convert(other))

    def __rsub__(self, other):
        return convert(other) + (-self)

    def __mul__(self, other):
        b = convert(other)
        m = self.m * b.m
        r = positive_add(positive_mul(np.abs(self.m), b.r),
                         positive_mul(self.r, np.abs(b.m)))
        r = positive_add(r, positive_mul(self.r, b.r))
        return Ball(m, positive_add(r, err_round(m)))

    __rmul__ = __mul__

    def __truediv__(self, other):
        return self * convert(other).reciprocal()

    def __matmul__(self, other):
        a = self if self.m.ndim != 1 else self.reshape(1, -1)
        b = convert(other)
        if b.m.ndim == 1:
            b = b.reshape(-1, 1)
        m = a.m @ b.m
        absolute = upper_mm(np.abs(a.m), np.abs(b.m))
        r = positive_mul(absolute, reduction_error(a.m.shape[-1]))
        r = positive_add(r, TINY)
        for x, y in ((np.abs(a.m), b.r), (a.r, np.abs(b.m)), (a.r, b.r)):
            r = positive_add(r, upper_mm(x, y))
        return Ball(m, r)

    def sum(self, axis=None):
        m = self.m.sum(axis=axis)
        n = self.m.size if axis is None else self.m.shape[axis]
        r = positive_mul(reduction_error(n), upper_sum(np.abs(self.m), axis=axis))
        r = positive_add(positive_add(r, TINY), upper_sum(self.r, axis=axis))
        return Ball(m, r)


def convert(x):
    if isinstance(x, Ball):
        return x
    if isinstance(x, Fraction):
        return Ball.fraction(x)
    return Ball(x)


def enclosing_norm_radius(x):
    r = x.r.reshape(-1)
    return up(np.sqrt(upper_sum(positive_mul(r, r))))


def diagonals(a):
    return Ball(np.diag(a.m), np.diag(a.r))
