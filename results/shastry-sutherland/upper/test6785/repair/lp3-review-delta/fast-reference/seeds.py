"""Initialize a plaquette tensor by the one-triplet response."""
import argparse
import time
import numpy as np
from causal import Model, physical_basis
from plaquettes import SPINS


def polar(z):
    u,d,v = np.linalg.svd(z, full_matrices=False)
    return u@v


def leading(m, seed):
    rng = np.random.default_rng(seed)
    phys = physical_basis()
    psi = phys[0][2][:,0]
    T = np.array([SPINS@(psi*Q[:,1]) for j,en,Q in phys if j==1]).T
    C = T.T@m.J@T
    Y = polar(rng.normal(size=(3,2)))
    from itertools import count
    for _ in range(50):
        X = polar(np.stack([C[k]@Y[:,k] for k in (0,1)]).T)
        Y = polar(np.stack([C[k].T@X[:,k] for k in (0,1)]).T)
    return X, Y


def seed(m, seed=1, q=.08, noise=.001):
    f = m.f
    rng = np.random.default_rng(seed)
    x = m.start(seed,scale=q, noise=0.)
    v = m.v
    first = [next(a for a,(j,l,r,_) in enumerate(v) if (l,r)==lr)
             for lr in [(1,0),(0,1)]]
    p = [k for k,(j,en,Q) in enumerate(physical_basis()) if j==1]
    X, Y = leading(m,seed)
    x[m.grid[0,0,0]] = np.sqrt(x[0]**2-2*x[m.grid[first[0],first[0],0]]**2)
    for i,a in enumerate(first):
        w = abs(x[m.grid[a,a,0]])
        x[m.grid[a,a,0]] = 0.
        x[m.grid[0,a,p]] = X[:,i]*w
        x[m.grid[a,0,p]] = Y[:,i]*w
    assert np.max(abs(m.cons(x)))<1.e-12
    x[:m.N] += rng.normal(size=m.N)*(noise/np.sqrt(m.N))
    return x


if __name__ == '__main__':
    a = argparse.ArgumentParser()
    a.add_argument('--n',type=int,default=4)
    a.add_argument('--save',default='stationary-4.npy')
    a.add_argument('--iters',type=int,default=300)
    a.add_argument('--q',type=float,default=.08)
    p = a.parse_args()
    start = time.monotonic()
    m = Model()
    best = 0
    for s in range(p.n):
        x = seed(m,s,q=p.q,noise=0.)
        m.report(x,'seed %d'%s)
        x = m.slsqp(seed(m,s,q=p.q),it=p.iters)
        v = m.value(x)[0]
        if v<best and np.max(abs(m.cons(x)))<1.e-7:
            best = v
            np.save(p.save,x)
    print('time',time.monotonic()-start)
