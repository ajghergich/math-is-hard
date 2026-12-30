"""Shared outward enclosures for the exact repaired LP3 state."""
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
FROZEN = HERE.parents[1] / 'test6785'
EXACT = FROZEN / 'repair' / 'lp3-review-delta'
THETA = FROZEN / 'theta'
sys.path.insert(0, str(EXACT))
from ball import Ball, up, positive_add, positive_mul, upper_sum
from local_checker import Cavity, Local, require, link_entries, outer
from certified_cycles import spin_basis, DIR, powers
from certified_branches import dot
from exact_tensor import D, G
from local_checker import P

# Import the frozen-state implementation before the older path replay modules.
sys.path.append(str(THETA))
from certify_paths import conditioned_blocks, radial_words, spectral_upper, validate_caps
from certify_sparse import path_tables
from geometry import polygons, add, path_vertices

SOURCE = EXACT / 'lp3.npy'
DIGEST = 'bd14bb7606b78eda2987fe97603159d143cd5000d530f482b30a4e911687fb47'
STATE = 'c7fc82fedf3f683b06f5d7fa8f2c1ed5adddb299f7aba2a92d55aad59e54e174'
A = F(250, 249)
LAMBDA = tuple(F(n, 1000) for n in (170, 507, 43))
COEFF = tuple(F(n, 100) for n in (161, 158, 200))
MARK = tuple(F(n, 100) for n in (177, 80, 229))
CROSS = tuple(F(n, 1000) for n in (76, 307, 10))
MULT = np.asarray([1, 3, 5])
ROOTDIM = up(np.sqrt(np.asarray([13., 63., 45.])))
RADIALDIM = up(np.sqrt(np.asarray([13., 21., 9.])))


def q(x):
    return F.from_float(float(x))


def upper(x):
    return float(x.endpoints()[1])


def ceil_float(x):
    v = float(x)
    return float(up(v)) if q(v) < x else v


def positive_sqrt(x):
    return float(up(np.sqrt(max(0., upper(x)))))


def iprod(a, b):
    return upper_sum(positive_mul(a, b))


def pin_model():
    v = Local(source=SOURCE, expected_hash=DIGEST)
    require(v.state_sha256 == STATE, 'different exact LP3 state')
    c = Cavity(v)
    c.solve()
    return c


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def path_check(output):
    from certify_paths import rows
    B = conditioned_blocks(pin_model())
    data = rows(6)
    u = np.zeros((7, 4, 4, 13, 13, 3))
    d = np.zeros_like(u)
    e = np.zeros((4, 4, 13, 13, 3))
    for s, matrices in enumerate(B):
        for t, items in enumerate(data):
            for start in range(0, len(items), 128):
                block = items[start:start+128]
                X, H = radial_words(matrices, block)
                ordinary = spectral_upper(X) if t else np.ones(len(block))
                marked = spectral_upper(H) if t else np.zeros(len(block))
                if t == 2:
                    words = np.asarray([word for word, _ in block], dtype=int)
                    cross = spectral_upper(matrices[2][words[:, 0], words[:, 1], words[:, 2]])
                for i, (word, (x, y)) in enumerate(block):
                    idx = (word[0], word[-1], x+6, y+6, s)
                    u[t][idx] = positive_add(u[t][idx], ordinary[i])
                    d[t][idx] = positive_add(d[t][idx], marked[i])
                    if t == 2:
                        e[idx] = positive_add(e[idx], cross[i])
    print('path word counts', [len(p) for p in data], flush=True)
    validate_caps(u, d, e, model='lp3')
    try:
        validate_caps(u, d, e, broken=True, model='lp3')
    except ValueError as exc:
        require('rate' in str(exc), 'wrong failed rate control')
    else:
        raise ValueError('understated rate passed')
    require(not output.exists(), 'path table output exists')
    np.savez_compressed(output, u=u, d=d, cross=e, state=np.array(STATE))
    print('frozen-state path table', output.name, digest(output), flush=True)


# Filled after the primitive table is first computed using the frozen chart.
PATH_HASH = "e636477ddda52e9aa06b3bdf625c4ab76562529542c935bd949d17328e7a28ce"


def read_paths(path=None):
    if path is None:
        path = HERE / 'paths.npz'
    require(digest(path) == PATH_HASH, 'path table hash mismatch')
    with np.load(path, allow_pickle=False) as data:
        require(str(data['state']) == STATE, 'path table state mismatch')
        return data['u'], data['d'], data['cross']


def moments(t0, step=2):
    """Exact zeroth and first ordinary moments and zeroth marked moment."""
    o, f, d = [], [], []
    for lam, c, m, h in zip(LAMBDA, COEFF, MARK, CROSS):
        r = A*lam
        geom = r**t0/(1-r**step)
        mean = t0+step*r**step/(1-r**step)
        o.append(c*geom)
        f.append(c*geom*mean)
        d.append(c*c*(m+h/(6*lam*lam))*geom*mean)
    return tuple(map(tuple, (o, f, d)))


def fv(xs):
    return np.asarray([ceil_float(x) for x in xs])


def np_moments(t0, step=2):
    return tuple(fv(row) for row in moments(t0, step))


def nuclear_upper(X):
    """Validate the nuclear norm from arbitrary binary64 SVD factors."""
    U, s, V = np.linalg.svd(X.m, full_matrices=False)
    U, V = Ball(U), Ball(V)
    ident = Ball(np.eye(len(s)))
    a = (1+Ball((U.T @ U-ident).frob_upper())).sqrt()
    b = (1+Ball((V @ V.T-ident).frob_upper())).sqrt()
    error = (X-(U*s) @ V).frob_upper()
    root = Ball.fraction(F(len(s))).sqrt()
    return upper(a*b*Ball(s).sum()+root*error)


def radial_pair(Y, i, j):
    """Fold magnetic diagonal for a matrix paired entrywise with a radial arm."""
    ans = []
    for s in range(3):
        L = spin_basis(s)[i//2].transpose(0, 2, 1)
        R = spin_basis(s)[j//2]
        ans.append((L @ Y @ R).sum(axis=0))
    return tuple(ans)


def projected(V, matrix):
    return V.Q @ matrix @ V.Q


def field(C, legs, edge):
    V = C.V
    result = V.value(legs, fields={edge: V.boundary_field(C.u[edge^2])})
    for op in range(4):
        if (edge, op) in C.msg:
            h = V.boundary_field(C.msg[edge, op])
            result += V.value(legs, op, {edge: h})
    return result-C.b[edge]*V.value(legs)


class ExactPaths:
    def __init__(self, C, with_tables=True, cut=18):
        self.C = C
        self.B = conditioned_blocks(C)
        if with_tables:
            self.U, self.D = path_tables(read_paths(), cut+1)

    @lru_cache(maxsize=512)
    def radial(self, word):
        labels = tuple(t^2 for t in word)
        return tuple(tuple(x[0] for x in radial_words(B, [(labels, None)])) for B in self.B)

    def raw(self, word, mark=False):
        i, j = word[0]^2, word[-1]^2
        ans = Ball(0.)
        for s, pair in enumerate(self.radial(word)):
            X = spin_basis(s)[i//2]
            Y = spin_basis(s)[j//2].transpose(0, 2, 1)
            ans += (X @ pair[int(mark)] @ Y).sum(axis=0)
        if len(word) == 1:
            return self.C.V.Q if not mark else Ball(np.zeros((P, P)))
        return ans

    def polygon_radial(self, word):
        # Use the first complete turn of the loop to close its open root.
        e, z = word[0], word[-1]^2
        ans = Ball(0.)
        for s, ((X, _), (M, _, _)) in enumerate(zip(self.radial(word), self.B)):
            ans += (X @ M[z, e^2]).trace() * (2*s+1)
        return ans

    def sample(self, t, i, j, x, y, mark=False):
        if abs(x)+abs(y) > t:
            return np.zeros(3)
        return (self.D if mark else self.U)[t][:, i, j, t+x, t+y]

    @lru_cache(None)
    def closed(self, n, u, z):
        t = n-1
        dx, dy = DIR[u]
        if t > 6:
            return (self.sample(t, u^2, z, -dx, -dy),
                    self.sample(t, u^2, z, -dx, -dy, True))
        out = np.zeros((2, 3))
        for word in rooted_polygons(n):
            if word[0] != u or word[-1]^2 != z:
                continue
            for s, pair in enumerate(self.radial(word)):
                mats = Ball.stack(pair)
                out[:, s] = positive_add(out[:, s], spectral_upper(mats))
        return out


@lru_cache(None)
def rooted_polygons(n):
    """The two directed traversals of every polygon at each root."""
    result = set()
    for seq in polygons(n):
        if len(seq) != n:
            continue
        word = tuple(j for _, j in seq)
        for w in (word, tuple(j^2 for j in word[::-1])):
            for i in range(n):
                result.add(w[i:]+w[:i])
    return tuple(sorted(result))


def pair_field(V, X):
    R = X*V.w[:, None]*V.w[None, :]
    return R.reshape(D, D, D, D).transpose(0, 2, 1, 3).reshape(P, P)


def short_loop(C, paths, word, remaining):
    """Fuse a closed short lobe before taking norms of its ordinary and marked outputs."""
    V = C.V
    e, z = word[0], word[-1]^2
    occupied = (e, z)
    X = paths.raw(word)
    collar = {occupied: pair_field(V, X)}
    Y = V.value(remaining, fields=collar)
    marked = C.site_raw(remaining, collar)
    marked += V.value(remaining, fields={occupied: pair_field(V, paths.raw(word, True))})
    marked -= (C.b[e]+C.b[z])*Y
    u, v = word[1], word[-2]^2
    tail, head = paths.raw(word[1:]), paths.raw(word[:-1])
    for op in range(4):
        a = sum(V.value((e^2, u), j)*c for i, j, c in link_entries(e) if i == op)
        b = sum(V.value((v, z^2), j)*c for i, j, c in link_entries(z) if i == op)
        if not isinstance(a, Ball) and not isinstance(b, Ball):
            continue
        F = a @ tail if isinstance(a, Ball) else Ball(0.)
        if isinstance(b, Ball):
            F += head @ b
        marked += V.value(remaining, op, {occupied: pair_field(V, F)})
    for F in (outer(V.edge, (field(C, (u,), e^2) @ tail).reshape(-1)),
              outer((head @ field(C, (v,), z^2)).reshape(-1), V.edge)):
        marked -= V.value(remaining, fields={occupied: pair_field(V, F)})
    spins = [V.value(remaining, op, collar) for op in range(4)]
    return Y, marked, spins


def loop_path(paths, u, z, n):
    O, D = paths.closed(n, u, z)
    k = n-2
    L, R = {}, {}
    for x in range(4):
        if x != u^2:
            dx, dy = add(DIR[u], x)
            L[x] = paths.sample(k, x^2, z, -dx, -dy)
        if x != z^2:
            dx, dy = DIR[z][0]-DIR[u][0], DIR[z][1]-DIR[u][1]
            R[x] = paths.sample(k, u^2, x, dx, dy)
    return O, D, L, R


if __name__ == '__main__':
    path_check(Path(sys.argv[1]))
