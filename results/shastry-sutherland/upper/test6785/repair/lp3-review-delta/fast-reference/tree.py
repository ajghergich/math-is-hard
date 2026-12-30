"""Gauge the plaquette tensor on each single leg. The energy here is a tree estimate."""
import argparse
import time
import numpy as np
from scipy.sparse import vstack, eye
from causal import Model, physical_basis
from plaquettes import G, SPINS
from optimize import fit


class Tree(Model):
    def __init__(self,f=2,g=G):
        super().__init__(f,g)
        grid=np.arange(self.map.shape[0]).reshape([16]+[self.d]*4)
        ops=[eye(self.N,format='csr')]
        inds=[-1]
        for k in range(4):
            W = [self.map[np.take(grid,1+3*a,axis=k+1).ravel()] for a in range(f)]
            for i,A in enumerate(W):
                for j,B in enumerate(W[:i+1]):
                    M=A.T@B
                    ops.append((M+M.T)*.5)
                    inds.append(i if i==j else -1)
        self.O=vstack(ops).tocsr()
        self.inds=np.array(inds)
        self.m=len(ops)
        self.C=np.eye(f+1)[self.inds,:-1]
        self.C[0]=0.

    def cons(self,y):
        x,q=y[:self.N],y[self.N:]
        v=(self.O@x).reshape(self.m,self.N)@x-self.C@(q*q)
        v[0]-=1
        return v

    def jac(self,y):
        return np.c_[2*(self.O@y[:self.N]).reshape(self.m,self.N),-2*self.C*y[self.N:]]

    def start(self,scale=1.,seed=1,noise=.0002):
        p=physical_basis()
        v=self.v
        phys=[i for i,(k,e,M) in enumerate(p) if k==1]
        T=np.array([SPINS@(p[0][2][:,0]*p[i][2][:,1]) for i in phys]).T
        e=self.g*np.array([2+p[i][1] for i in phys])
        x=np.zeros(self.N+self.f)
        for axis in range(2):
            c=T.T@self.J[axis]@T
            L,d,R=np.linalg.svd(c/(e[:,None]+e[None,:]))
            for a in range(self.f):
                t=a+1
                pair=(t,0) if axis==0 else (0,t)
                i=next(k for k,(j,l,r,W) in enumerate(v) if (l,r)==pair)
                w=max(d[a]*scale,.01)
                x[self.grid[i,0,phys]]=np.sqrt(3)*w*R[a]
                x[self.grid[0,i,phys]]=np.sqrt(3)*w*L[:,a]
                x[self.N+a]=w
        x[0]=np.sqrt(1-np.sum(x[:self.N]**2))
        assert np.max(abs(self.cons(x)))<1.e-12
        x[:self.N]+=np.random.default_rng(seed).normal(size=self.N)*noise/np.sqrt(self.N)
        return x


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--g',type=float,default=.675)
    ap.add_argument('--f',type=int,default=2)
    ap.add_argument('--scale',type=float,default=1.25)
    ap.add_argument('--load')
    ap.add_argument('--save')
    ap.add_argument('--iters',type=int,default=120)
    a=ap.parse_args()
    m=Tree(a.f,a.g)
    y=m.start(a.scale) if not a.load else np.load(a.load)
    print("These are tree estimates. No square lattice loop has yet been counted.")
    m.report(y,'init')
    z=fit(m,y,it=a.iters,echo=20)
    if a.save:
        np.save(a.save,z)
