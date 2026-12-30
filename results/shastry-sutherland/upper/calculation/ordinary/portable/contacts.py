"""Compare the remaining small and common-leg root formulas with full contraction."""
from pathlib import Path
from itertools import product
import sys
import numpy as np
import provenance as spec
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
import fixtures as fx
c=fx.ch

def shapes(X,L,p,Y,K,front):
    U=np.tensordot(X,Y,axes=(L.index(p),K.index(p^2)))
    ordered=tuple(i for i in L if i!=p)+tuple(i for i in K if i!=p^2)
    left=[j for j,i in enumerate(ordered) if i in front]
    right=[j for j,i in enumerate(ordered) if i not in front]
    return U.transpose(left+right).reshape(c.q**len(left),-1)
def run():
    N=roots=0
    kinds=set()
    F=fx.array((0,1,2,3),2.**-8)
    B={z:F[np.ix_(*(fx.IX[x] for x in z))] for z in product(c.CH,repeat=4) if sum(i*j for i,j in zip(c.SIGN,z))==0}
    for (s,key),t in spec.EXPECTED.items():
        order=c.ORD[s]
        front=order[:2]
        if t=='direct':
            axis,i,j=key
            p=axis+2
            L,K=c.legs(i),c.legs(j)
            X,Y=fx.array(L,2.**-7),fx.array(K,2.**-7)
            A,D=c.arrange(X,i,front,p),c.arrange(Y,j,front,p^2)
            expected=fx.sv(shapes(X,L,p,Y,K,front))[0]
            assert max(c.norm(X),c.norm(Y))<1.2
            est=c.direct(A,D)
            # All dyadic products in the dense reference are exact at this scale.
            assert expected<est<expected+6.e-5,(s,key,expected,est)
            kinds.add((A.shape,D.shape))
            N+=1
        if t=='root-gate':
            a,i,j=key
            p,m=(a+2,j) if i==15 else (a,i)
            L=c.legs(m)
            A=fx.array(L,2.**-7)
            G=c.rootgate(A,m,p)
            H=c.four(B,order,p,G)
            Y=fx.restricted(F,(0,1,2,3),p,A,L,front)
            u,v=fx.sv(H),fx.sv(Y)
            fx.equal(u*u,v*v)
            c.wrong(lambda:fx.equal(u*u,.999*v*v))
            roots+=1
    assert (N,roots)==(128,8)
    print('PASS dense direct contractions',N,'distinct shape pairs',len(kinds),'zero-weight common-leg root Grams',roots,'rejected 0.1 percent reductions')
if __name__=='__main__':run()
