"""Exact integer-pattern reconstruction of the frozen tree11 ket."""

from fractions import Fraction
from functools import lru_cache
from io import BytesIO
from itertools import product
from math import comb, gcd, isqrt, lcm
from pathlib import Path
import hashlib
import json

import numpy as np


G = Fraction(1357, 2000)
JS = (0, 1, 1, 1, 0)
SIZES = tuple(2*j + 1 for j in JS)
STARTS = (0, 1, 4, 7, 10)
D = sum(SIZES)
BITS = 59
SOURCE = Path(__file__).resolve().parents[2] / "fast" / "tree11.npy"
SOURCE_HASH = "af68a413191076bcb4b717b7f6350937507a101a8f06109ed6c5fb7cc4d5130a"
LP3_HASH = "bd14bb7606b78eda2987fe97603159d143cd5000d530f482b30a4e911687fb47"
LP3_STATE = Path(__file__).resolve().parent / "lp3-state.json"
INTRA = ((0, 1), (1, 3), (3, 2), (2, 0))
CROSS = (((1, 0), (3, 2), (3, 0)), ((2, 0), (3, 1), (2, 1)))
BINS = np.array([comb(2*j, m) for j in JS for m in range(2*j+1)])
SHAPE = (16, D, D, D, D)
Z = np.array([[Fraction(1, 2) - ((p >> (3-i)) & 1)
               for p in range(16)] for i in range(4)], dtype=float)


def internal_four_times():
    result = -4 * np.eye(16, dtype=np.int64)
    for a, b in INTRA:
        for p in range(16):
            flip = ((p >> (3-a)) ^ (p >> (3-b))) & 1
            q = p ^ (flip * ((1 << (3-a)) | (1 << (3-b))))
            result[q, p] += 2
    return result


H4 = internal_four_times()


def check_geometry(broken=False):
    """Check the bond sets with rational weights on a 10 by 8 torus."""
    nx, ny = 10, 8
    bonds = {}
    candidate = {}

    def add(table, x, y, weight):
        key = tuple(sorted(((x[0] % nx, x[1] % ny), (y[0] % nx, y[1] % ny))))
        assert key not in table
        table[key] = weight

    dimers = set()
    for x, y in product(range(nx), range(ny)):
        add(bonds, (x, y), (x+1, y), G)
        add(bonds, (x, y), (x, y+1), G)
        if x % 2 == y % 2:
            a = ((x+x%2) % nx, y)
            b = ((x+1-x%2) % nx, (y+1) % ny)
            assert a not in dimers and b not in dimers
            dimers.update((a, b))
            add(bonds, a, b, 1)

    for x, y in product(range(0, nx, 2), range(1, ny, 2)):
        sites = [(x+p%2, y+p//2) for p in range(4)]
        for a, b in INTRA:
            add(candidate, sites[a], sites[b], G)
        for ax, (dx, dy) in enumerate(((2, 0), (0, 2))):
            for rank, (a, b) in enumerate(CROSS[ax]):
                if broken and (x, y, ax, rank) == (0, 1, 0, 2):
                    continue
                add(candidate, sites[a], (sites[b][0]+dx, sites[b][1]+dy),
                    G if rank < 2 else 1)
    assert len(dimers) == nx*ny
    assert len(bonds) == nx*ny*5//2
    assert candidate == bonds, "cell edges differ from the physical Hamiltonian"


def physical_types():
    """Enumerate the paired physical sectors in the frozen file's order."""
    sectors = []
    for j, k in product((0, 1), repeat=2):
        for l in range(abs(j-k), j+k+1):
            energy = (l*(l+1) - j*(j+1) - k*(k+1)) // 2
            sectors.append((j, k, l, energy))
    return sorted(sectors, key=lambda sector: sector[3])


@lru_cache(None)
def angular_raw(a, b, c):
    """Rational CG factors with arguments equal to twice the spins."""
    assert abs(a-b) <= c <= a+b and (a+b-c) % 2 == 0
    jump = (a+b-c) // 2
    raw = {(0, jump, 0): Fraction(1)}
    for i in range(1, jump+1):
        j = jump-i
        raw[i, j, 0] = -raw[i-1, j+1, 0] * Fraction(b-j, a-i+1)
    for m in range(1, c+1):
        for i in range(max(0, jump+m-b), min(a, jump+m)+1):
            j = jump+m-i
            value = (i*raw.get((i-1, j, m-1), 0)
                     + j*raw.get((i, j-1, m-1), 0))
            if value:
                raw[i, j, m] = Fraction(value, m)

    # Dividing by the binomial on the coupled magnetic index gives the
    # norm of the corresponding magnetic column, apart from one common factor.
    norms = [Fraction(0) for _ in range(c+1)]
    for (i, j, m), coeff in raw.items():
        norms[m] += coeff**2 * Fraction(comb(a, i)*comb(b, j), comb(c, m))
    assert norms[0] > 0 and len(set(norms)) == 1
    for i,j,m in product(range(a+1),range(b+1),range(c+1)):
        raised = (a-i)*raw.get((i+1,j,m),0) + (b-j)*raw.get((i,j+1,m),0)
        assert raised == (c-m+1)*raw.get((i,j,m-1),0)
    return raw


@lru_cache(None)
def physical_raw(j, k, l):
    """Rational paired amplitudes, apart from the final magnetic binomial."""
    left, right = angular_raw(1, 1, 2*j), angular_raw(1, 1, 2*k)
    pair = angular_raw(2*j, 2*k, 2*l)
    physical = {}
    for (a, d, u), A in left.items():
        for (b, c, v), B in right.items():
            for m in range(2*l+1):
                value = A * B * pair.get((u, v, m), 0)
                if value:
                    p = 8*a + 4*b + 2*c + d
                    assert (p, m) not in physical
                    physical[p, m] = value
    return tuple((p, m, x) for (p, m), x in physical.items())


def verify_template(W, j, k, l, m, energy):
    """Check the angular momentum and the physical energy in integer arithmetic."""
    size = W.shape
    for p in range(16):
        for a, b, c, d in product(*(range(n) for n in size[1:])):
            if W[p, a, b, c, d]:
                assert 2-bin(p).count("1")+l-c+m-d == j-a+k-b

    for raising in (True, False):
        result = np.zeros_like(W)
        for spin_axis in range(4):
            bit = 1 << (3-spin_axis)
            for p in range(16):
                if bool(p & bit) != raising:
                    result[p] += W[p ^ bit]
        for axis, spin in enumerate((j, k, l, m), start=1):
            incoming = axis <= 2
            array = np.moveaxis(W, axis, 0)
            target = np.moveaxis(result, axis, 0)
            for r in range(2*spin):
                if raising != incoming:
                    target[r] += (-1 if incoming else 1)*(2*spin-r)*array[r+1]
                else:
                    target[r+1] += (-1 if incoming else 1)*(r+1)*array[r]
        assert not np.any(result), "pattern violates the angular momentum identity"
    assert np.array_equal(H4 @ W.reshape(16, -1), 4*energy*W.reshape(16, -1))


@lru_cache(None)
def templates(j, k, l, m):
    """Make integer angular patterns, and check orthogonality exactly."""
    shape = (16, *(2*a+1 for a in (j,k,l,m)))
    output = []
    binoms = tuple(np.array([comb(2*z, a) for a in range(2*z+1)])
                   for z in (j,k,l,m))
    scale = (binoms[0][:, None, None, None] * binoms[1][None, :, None, None]
             * binoms[2][None, None, :, None] * binoms[3][None, None, None, :])
    weight = np.broadcast_to(scale, shape).ravel()
    for i in range(abs(j-k), j+k+1):
        for o in range(abs(l-m), l+m+1):
            incoming = angular_raw(2*j, 2*k, 2*i)
            outgoing = angular_raw(2*l, 2*m, 2*o)
            for u, v, f, energy in physical_types():
                if not abs(o-f) <= i <= o+f:
                    continue
                joined = angular_raw(2*f, 2*o, 2*i)
                elements = {}
                for p, mp, P in physical_raw(u, v, f):
                    for (a, b, mi), I in incoming.items():
                        for (c, d, mo), O in outgoing.items():
                            Gc = joined.get((mp, mo, mi), 0)
                            if Gc:
                                key = p, a, b, c, d
                                assert key not in elements
                                elements[key] = P*I*O*Gc / comb(2*i, mi)
                denominator = lcm(*(x.denominator for x in elements.values()))
                integers = [int(x*denominator) for x in elements.values()]
                common = gcd(*integers)
                W = np.zeros(shape, dtype=np.int64)
                for key, value in zip(elements, integers):
                    W[key] = value // common
                assert int(np.abs(W).max())**2 * int(weight.sum()) < 1 << 60
                norm = int((W.ravel()**2) @ weight)
                assert norm > 0
                verify_template(W, j, k, l, m, energy)
                output.append((W, norm, energy))

    patterns = np.array([W.ravel() for W, _, _ in output])
    assert np.array_equal((patterns*weight) @ patterns.T,
                          np.diag([norm for _, norm, _ in output]))
    return tuple(output)


def nearest_radical(x, norm):
    """Round x/sqrt(norm) to the fixed dyadic denominator."""
    num, den = float(x).as_integer_ratio()
    a, b = (abs(num) << BITS)**2, den**2 * norm
    n = isqrt(a // b)
    assert n*n*b <= a < (n+1)*(n+1)*b
    if (2*n+1)**2*b < 4*a:
        n += 1
    return -n if num < 0 else n


def rational_edges(q):
    """Project a nearby dyadic vector to the weighted unit sphere."""
    guess = 1 + np.sqrt(1 - np.dot(np.array(SIZES[1:]), q*q))
    t = [Fraction.from_float(float(x/guess)) for x in q]
    x = sum(k*a*a for k, a in zip(SIZES[1:], t))
    s = [(1-x)/(1+x)] + [2*a/(1+x) for a in t]
    assert len(s) == len(SIZES) and min(s) > 0
    assert sum(k*a*a for k, a in zip(SIZES, s)) == 1
    return tuple(a for k, a in zip(SIZES, s) for _ in range(k))


def read_source(source=SOURCE, expected_hash=None):
    source = Path(source)
    data = source.read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    if source.resolve() == SOURCE.resolve():
        assert digest == SOURCE_HASH
    if expected_hash is not None:
        assert digest == expected_hash
    y = np.load(BytesIO(data), allow_pickle=False)
    assert y.dtype == np.float64 and y.shape == (6858,) and np.isfinite(y).all()
    return y, digest


def build(broken=False, source=SOURCE, expected_hash=None):
    """Return integer ket, rational edge coefficients, exact norm and energy."""
    y, digest = read_source(source, expected_hash)
    weights = y[:-4]
    if digest == LP3_HASH:
        state = json.loads(LP3_STATE.read_text())
        assert state["source_sha256"]==digest
        s = tuple(Fraction(x) for x in state["s"])
        assert len(s)==D and min(s)>0 and sum(x*x for x in s)==1
        for start,n in zip(STARTS,SIZES):
            assert len(set(s[start:start+n]))==1
    else:
        s = rational_edges(y[-4:])
    if broken:
        s = (s[-1], *s[1:-1], s[0])
    dense = np.zeros(SHAPE, dtype=np.int64)
    norms = [0, 0, 0]
    position = 0
    for legs in product(range(len(JS)), repeat=4):
        indices = tuple(slice(STARTS[k], STARTS[k]+SIZES[k]) for k in legs)
        W = dense[(slice(None), *indices)]
        partial_bound = 0
        for template, norm, energy in templates(*(JS[k] for k in legs)):
            c = nearest_radical(weights[position], norm)
            position += 1
            partial_bound += abs(c)*int(np.abs(template).max())
            assert partial_bound < 1 << 62, "integer accumulation would overflow"
            W += c*template
            norms[0] += c*c*norm
            norms[1] += c*c*norm*energy
            norms[2] += norm
    assert position == len(weights)
    norm, energy = (Fraction(n, 1 << (2*BITS)) for n in norms[:2])
    rounding_square = Fraction(norms[2], 1 << (2*BITS+2))
    return dense, s, norm, energy, rounding_square, digest
