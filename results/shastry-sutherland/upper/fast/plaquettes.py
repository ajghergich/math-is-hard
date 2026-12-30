"""Small independent empty-plaquette checks for the Shastry-Sutherland model."""
import numpy as np
from scipy.linalg import eigh
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh

G = 0.675
# Sites 0,1,2,3 = lower-left, lower-right, upper-left, upper-right.
INTRA = ((0, 1), (1, 3), (3, 2), (2, 0))
CROSS = (((1, 0), (3, 2), (3, 0)), ((2, 0), (3, 1), (2, 1)))
SPINS = np.array([[.5 - ((p >> (3-i)) & 1) for p in range(16)] for i in range(4)])


def hdot(n, i, j):
    col = np.arange(1 << n)
    flip = ((col >> (n-1-i)) ^ (col >> (n-1-j))) & 1
    swap = col ^ flip * ((1 << (n-1-i)) | (1 << (n-1-j)))
    return .5 * np.eye(1 << n)[swap] - .25 * np.eye(1 << n)


def crossing(g, axis):
    m = np.zeros((4,4))
    for (i, j), c in zip(CROSS[axis], [g, g, 1.]):
        m[i, j] += c
    return m


H0 = sum(hdot(4, i, j) for i, j in INTRA)


def check_geometry():
    m, n = 5, 4
    def s(x, y):
        return x % (2*m), y % (2*n)
    def edge(x, y):
        return tuple(sorted((x,y)))
    phys = {}
    for x in range(2*m):
        for y in range(2*n):
            for dx,dy in ((1,0), (0,1)):
                phys[edge(s(x,y), s(x+dx, y+dy))] = G
            if x%2 == y%2:
                phys[edge(s(x+x%2, y), s(x+1-x%2, y+1))] = 1.
    test = {}
    for i in range(m):
        for j in range(n):
            def p(k, di=0, dj=0):
                return s(2*(i+di)+k%2, 2*(j+dj)+1+k//2)
            for k,l in INTRA:
                test[edge(p(k), p(l))] = G
            for r, (di, dj) in enumerate(((1,0), (0,1))):
                for (k,l), t in zip(CROSS[r], [G,G,1.]):
                    test[edge(p(k), p(l,di,dj))] = t
    assert phys == test and len(phys) == 10*m*n
    test.pop(next(iter(test)))
    assert test != phys
    print("10x8 torus: all 200 bonds agree, missing bond rejected")


def perturbative(g=G):
    e, states = eigh(g * H0)
    assert abs(e[0] + 2*g) < 1.e-13
    gs = states[:,0]
    # S_z plaquette response to ground state in excited m=0 space.
    q = np.nonzero(SPINS.sum(axis=0)==0)[0]
    levels, u = eigh(g*H0[np.ix_(q,q)])
    triplets = np.flatnonzero(np.abs(levels+g) < 1.e-9).tolist()
    triplets.extend(np.flatnonzero(np.abs(levels) < 1.e-9).tolist())
    t = (SPINS * gs)[:,q] @ u[:,triplets]
    # Separate the accidental second singlet at energy zero.
    _,_,v = np.linalg.svd(t[:,1:], full_matrices=False)
    t = np.c_[t[:,0], t[:,1:] @ v[:2].T]
    gaps = np.array([g, 2*g, 2*g])
    denom = gaps[:,None] + gaps[None,:]
    print("one triplet flavor at g, two at 2g")
    full = 0.
    best = 0.
    first = []
    for r in range(2):
        J = crossing(g,r)
        c = t.T @ J @ t
        amplitude = -c/denom
        first.append(amplitude)
        u, d, v = np.linalg.svd(amplitude)
        print("axis", r, "amplitude", amplitude, "singular values", d, sep="\n")
        de = -3*np.sum(c*c/denom)
        full += de
        print("two-block second order", de)
        # Optimize one real amplitude direction on each end, all three spin components.
        a, b = u[:,0], v[0]
        for _ in range(50):
            a = (c @ b)/(gaps+b@(gaps*b))
            a /= np.linalg.norm(a)
            b = (c.T @ a)/(gaps+a@(gaps*a))
            b /= np.linalg.norm(b)
        delta = -3*(a @ c @ b)**2/(a@(gaps*a)+b@(gaps*b))
        best += delta
        print("one-channel optimum", delta, "retained", delta/de)
        bond = sum(J[i,j]*hdot(8,i,j+4) for i,j in zip(*np.nonzero(J)))
        h = g*(np.kron(H0,np.eye(16))+np.kron(np.eye(16),H0))
        x = np.kron(gs, gs)
        assert np.linalg.norm(h@x+4*g*x)<1.e-12
        reduced = np.linalg.solve(h+4*g*np.eye(256)+np.outer(x,x), bond@x)
        assert abs(x @ bond @ reduced + de) < 1.e-11
        ep, psi = eigh(h+bond, subset_by_index=[0,0])
        s = np.linalg.svd(psi.reshape(16,16), compute_uv=False)
        print("pair energy change",ep[0]+4*g,"Schmidt coefficients",s)
        print("Schmidt weight lost d=4,7,10",*(np.sum(s[d:]**2) for d in (4,7,10)))
    print("free second-order estimates per spin", -g/2 + full/4, -g/2 + best/4,
          "required gain per spin", .375-g/2)
    L = np.linalg.svd(first[0])[2][0]
    D = np.linalg.svd(first[1])[2][0]
    print("incoming principal-channel overlap",abs(L@D))
    print("outgoing principal-channel overlap",
          abs(np.linalg.svd(first[0])[0][:,0]@np.linalg.svd(first[1])[0][:,0]))


if __name__ == '__main__':
    np.set_printoptions(precision=9, suppress=True)
    check_geometry()
    perturbative()
