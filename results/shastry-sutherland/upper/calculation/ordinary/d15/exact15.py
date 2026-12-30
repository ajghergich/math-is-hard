"""Check the expanded four-triplet gauge against exact signed radical expressions."""
import sys
from math import isqrt
from itertools import product
import numpy as np
import gauge15 as g
sys.path.insert(0,str(g.HERE.parent/'portable'))
import integer_gauge as ig
sys.path.pop(0)
assert g.sha(g.Path(ig.__file__))=='51217aaf75df21cb34dbf8e0bde893a94dbe14e093e8ee51d4fc0ff59189642b'

def verify(space,C,W,limit=250):
    assert len(C)==len(space.R) and W.shape==(4,space.q,space.q)
    q=space.q
    D=ig.D
    M,E=[[[[0]*q for _ in range(q)] for _ in range(4)] for _ in range(2)]
    for j,pairs in space.pairs.items():
        n=len(pairs)
        sign=[(-1)**(space.js[x]+space.js[y]) for x,y in pairs]
        perm=[pairs.index((y,x)) for x,y in pairs]
        assert C[j].shape==(2,n,n)
        for axis in (0,1):
            X,k=ig.parts(C[j][axis])
            x,y=ig.checked(X,k,limit,sign,perm)
            for z,L in ((axis,x),(axis+2,y)):
                for m in range(-j,j+1):
                    vs=space.cols[j,m]
                    for a,V in enumerate(vs):
                        for b,U in enumerate(vs):
                            coeff0=L[a][b]
                            for (i,(w,r,s)),(k1,(v,t,u)) in product(V.items(),U.items()):
                                h=isqrt(D*D*r*t//(s*u))
                                M[z][i][k1]+=w*v*h*coeff0
                                E[z][i][k1]+=abs(w*v)*(abs(coeff0)+h+1)
    radii=[ig.distance(M,E,i,w) for i,w in enumerate(W)]
    assert max(radii)<10**6
    g.note('exact center errors in 1e-18 units',radii,'operator limit',limit,'/100')
    return radii

def control():
    a=g.space()
    g.note('multiplicities',a.dims,'charges',list(map(len,a.indices.values())))
    I=np.broadcast_to(np.eye(g.q),(4,g.q,g.q))
    rng=np.random.default_rng(9387)
    C=g.make_coeff(I+rng.integers(-3,4,size=I.shape)/512)
    W=g.checked(C)
    verify(a,C,W)
    bad=W.copy()
    bad[0,0,0]+=2.**-27
    ig.rejected(lambda:verify(a,C,bad))
    bad=[x.copy() for x in C]
    bad[2][0]=.3*np.eye(len(bad[2][0]))
    ig.rejected(lambda:verify(a,bad,W))
    g.note('PASS 0111010 four-triplet basis, exact inverse, rejected changed center and excessive inverse')
if __name__=='__main__':control()
