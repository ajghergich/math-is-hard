"""Check four-charge placement and two opposing seams on small arrays."""
from itertools import product,permutations
from math import sqrt
import numpy as np
import charged as c
import checkblocks
from blocks import project,sign,legs,norm

def gramcase():
    dev=checkblocks.toy((0,1))
    n=dev.d
    dev.W=(dev.K*2**51).astype(np.int64).reshape((16,)+(n,)*4)
    dev.s=np.array([.5]*n)
    dev.e=np.diag(dev.s).ravel()
    dev.w=np.ones(n)
    dev.gauge=np.sqrt(1/dev.s)
    dev.K=dev.openket(15).reshape(16,-1)
    dev.iI=np.eye(16)
    dev.iH=np.diag([1-2*(a%2) for a in range(16)]).astype(float)
    dev.isp=np.array([[.5-(p>>(3-a)&1) for p in range(16)] for a in range(4)])
    dev.iz=np.zeros((4,4,n*n))
    dev.T={m:dev.local(m) for m in range(15) if m.bit_count()>=2}
    make=c.physical_grams(dev)
    caps=c.LocalCaps(dev)
    for op,mark in [(dev.iI,None),(dev.iH,-1),(np.diag(dev.isp[2]),(1,2))]:
        Z=dev.K.T@op@dev.K
        A=Z.reshape((n,)*8).transpose(0,4,1,5,2,6,3,7).reshape((n*n,)*4)
        G=make(op)
        def squares(A):
            idx={q:np.flatnonzero(np.subtract.outer(dev.m,dev.m).ravel()==q) for q in dev.ar}
            return np.array([np.sum(A[np.ix_(*(idx[sg*y] for sg,y in zip(sign,key)))]**2)
                             for key in product(dev.ar,repeat=4)]).reshape(G.shape)
        assert np.max(abs(G-squares(A)))<1.e-12
        for j in range(4):
            if mark!=(1,2) or j!=1:project(A,dev.e,j)
        assert np.max(squares(A)-caps.f[mark]**2)<0
    print('PASS three dense charge norms and projected block upper bounds')

def atomcase():
    def make(k):
        # Put the two nonzero half tensors on an oriented charge path.
        E,A,B,D=k
        q=-E-A
        assert D+B-q==0
        L={(E,A,q):np.ones((2,3,5))}
        M={(D,B,-q):np.ones((3,2,5))}
        P,R=(np.arange(30).reshape(6,5)%h-1 for h in (3,5))
        U,T=(np.arange(i*2).reshape(i,2)%3-1 for i in (6,5))
        V=R@T
        out={}
        c.separate(out,L,M,P,R,U,V,P-U@T.T,lambda x,y:np.sum(x*y))
        want=tuple(norm(z) for z in (P@R.T,P@R.T-U@V.T,U@V.T))
        assert list(out)==[k]
        assert all(abs(a-1.00001*b)<1.e-10 for a,b in zip(out[k],want,strict=True))
        return out
    X=make((1,1,0,-2))
    Y=make((2,-2,1,-1))
    caps=c.LocalCaps.__new__(c.LocalCaps)
    caps.qmax=2
    t=[1,2,4,1]
    for axes in permutations(range(4)):
        z=np.zeros((5,)*4)
        pos=tuple(t[axes.index(i)] for i in range(4))
        z[pos]=5.
        caps.f={None:z}
        x=next(iter(X.values()))
        y=next(iter(Y.values()))
        bound=c.charge_bound(caps,axes,None,(X,0,0),(Y,0,0),x[0],y[0],x[2],y[2],10)
        want=1.0001*5*min(x[1]*y[0]+x[2]*y[1],y[1]*x[0]+y[2]*x[1])
        assert abs(bound-want)<1.e-9
        bad=c.charge_bound(caps,axes,None,(X,0,0),({(-1,-2,1,2):y},0,0),x[0],y[0],x[2],y[2],10)
        assert bad<1.e-54 and want>1
    print('PASS all 24 axis orders, wrong seam mismatch detected')

if __name__=='__main__':gramcase();atomcase()
