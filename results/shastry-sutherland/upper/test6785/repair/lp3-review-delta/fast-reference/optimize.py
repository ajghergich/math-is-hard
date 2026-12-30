"""Retracted limited-memory optimization for stationary tensors."""
import time
import argparse
import numpy as np
from scipy import linalg
from causal import Model
from seeds import seed


def orth(m,x):
    J = m.jac(x)
    scale = 1./np.maximum(1.e-14,np.linalg.norm(J,axis=1))
    K = J*scale[:,None]
    A = K@K.T
    A.flat[::len(A)+1] += 5.e-12
    c = linalg.cho_factor(A,check_finite=False)
    def inv(b):
        return K.T@linalg.cho_solve(c,b*scale,check_finite=False)
    def proj(z):
        return z - inv(J@z)
    return inv,proj


def retract(m,y,tol=5.e-12,it=10):
    for _ in range(it):
        if min(y[m.N:])<.003 or np.sum(y[m.N:]**2)>.20:
            return None
        c = m.cons(y)
        if np.max(abs(c))<tol:
            return y
        inv, _ = orth(m,y)
        v = inv(c)
        if np.linalg.norm(v)>.8:
            return None
        y = y - v
    return None


def lbfgs(g, hist):
    q = g.copy()
    z = []
    for s,y,si in hist[::-1]:
        a = si*(s@q)
        z.append(a)
        q -= a*y
    if hist:
        s,y,si = hist[-1]
        q *= (s@y)/(y@y)
    else:
        q *= .1
    for (s,y,si),a in zip(hist,z[::-1]):
        q += s*(a-si*(y@q))
    return q


def fit(m,y,it=200,tol=1.e-7,echo=0,tr=.12,wall=25):
    start = time.monotonic()
    y = retract(m,y,it=24)
    assert y is not None
    hist=[]
    E,d = m.value(y)
    _,project = orth(m,y)
    g = project(d)
    for i in range(it):
        if echo and i%echo==0:
            m.report(y,"it=%d |g|=%.3g"%(i,np.linalg.norm(g)))
        if np.linalg.norm(g)<tol or time.monotonic()-start>wall:
            break
        p = -project(lbfgs(g,hist))
        if g@p > -1.e-6*np.linalg.norm(g)*np.linalg.norm(p):
            hist = []
            p = -.1*g
        alpha = min(1.,tr/np.linalg.norm(p))
        while alpha>2.e-8:
            z = retract(m,y+alpha*p)
            if z is not None:
                Ez,dz = m.value(z)
                if Ez <= E+1.e-4*alpha*(p@g):
                    break
            alpha *= .5
        else:
            break
        _,project = orth(m,z)
        gz = project(dz)
        s = z-y
        dy = gz-g
        pd = s@dy
        if pd>1.e-6*np.linalg.norm(s)*np.linalg.norm(dy):
            hist.append((s,dy,1./pd))
            hist=hist[-24:]
        elif len(hist)>6:
            hist=hist[-6:]
        y,g,E = z,gz,Ez
    m.report(y,"last=%d |g|=%.3g in %.3fs"%(i,np.linalg.norm(g),time.monotonic()-start))
    return y


if __name__=='__main__':
    a = argparse.ArgumentParser()
    a.add_argument('--flavors',type=int,default=1)
    a.add_argument('--iters',type=int,default=250)
    a.add_argument('--echo',type=int,default=20)
    a.add_argument('--wall',type=float,default=24)
    a.add_argument('--seed',type=int,default=0)
    a.add_argument('--noise',type=float,default=.01)
    a.add_argument('--q',type=float,default=.09)
    a.add_argument('--g',type=float,default=.675)
    a.add_argument('--load')
    a.add_argument('--save')
    p = a.parse_args()
    m = Model(p.flavors,p.g)
    y = np.load(p.load) if p.load else seed(m,p.seed,q=p.q,noise=p.noise)
    if p.load and p.noise:
        y[:m.N] += np.random.default_rng(p.seed).normal(size=m.N)*p.noise/np.sqrt(m.N)
    y = fit(m,y,it=p.iters,echo=p.echo,wall=p.wall)
    if p.save:
        np.save(p.save,y)
