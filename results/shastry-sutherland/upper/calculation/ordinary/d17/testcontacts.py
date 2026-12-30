"""Compare all reduced pair classes with direct dense contractions."""
from itertools import product
from collections import Counter
from math import sqrt
import numpy as np
from contacts17 import *
from test17 import raw,model,coupled,match

def dense_reference(R,key,front):
    ax,m,n=key
    a,h=ax+2,ax
    A=np.tensordot(R[m],R[n],axes=(g.legs(m).index(a),g.legs(n).index(h)))
    ext=[(m,i) for i in g.legs(m) if i!=a]+[(n,i) for i in g.legs(n) if i!=h]
    assert len(ext)==A.ndim
    left=[i for i,x in enumerate(ext) if x[1] in front]
    right=[i for i,x in enumerate(ext) if x[1] not in front]
    if len(left)>len(right):left,right=right,left
    Y=A.transpose(left+right).reshape(A.shape[0]**len(left),-1)
    G=Y@Y.T
    return G,[ext[i] for i in left]

def verify_matrix(b,H,Y,ext):
    x,u=ext
    if x[0]!=15:
        n=b.q
        Y=Y.reshape(n,n,n,n).transpose(1,0,3,2).reshape(n*n,n*n)
        x,u=u,x
    assert x[0]==15
    V=np.zeros_like(Y)
    for J,Z in H.items():
        for M in range(-J,J+1):
            U=coupled(b,x[1],u[1],J,M)
            V+=(-1)**J*U@Z@U.T
    match(Y,V)
    return V

def verify_all():
    b,K,s,W,alpha=model((0,1),416)
    R={m:raw(K,g.legs(m),s,W,alpha) for m in g.MASKS}
    T={m:r.low(b,K,g.legs(m),alpha) for m in g.MASKS if m!=15}
    keys=sorted(k for k in c.expected() if type(k)==tuple)
    for order in g.ORD:
        H=r.high(b,K,order,alpha,False)
        seen=set()
        counts=Counter()
        gap=0.
        for key in keys:
            kind=category(key,order)
            counts[kind]+=1
            if kind in ('four','dense'):continue
            A,_=dense_reference(R,key,order[:2])
            v=sqrt(np.linalg.eigvalsh(A)[-1])
            t=pair(b,T,H,order,key)
            assert v<=t<v+2.e-4,(key,kind,v,t)
            gap=max(gap,t-v)
            seen.add(key)
        for side in range(2):
            P=sidegram(b,H,side)
            front=order[2*side:2*side+2]
            for key,p,m in cases(order,side):
                A,ext=dense_reference(R,key,front)
                v=sqrt(np.linalg.eigvalsh(A)[-1])
                G=dense(b,P,front,p,T[m],m)
                V=verify_matrix(b,G,A,ext)
                bad={k:x.copy() for k,x in G.items()}
                bad[1]*=-1
                c.wrong(lambda:verify_matrix(b,bad,A,ext))
                t=dense_price(G)
                assert v<=t<v+2.e-4,(key,v,t)
                gap=max(gap,t-v)
                assert key not in seen
                seen.add(key)
        assert seen==set(keys)-{(0,15,15),(1,15,15)}
        assert counts==dict(small=64,balanced=8,bend=4,root=4,cross=8,dense=8,four=2)
        g.note('PASS 96 direct pairs, rejected negated spin-one Gram',order,'max cap gap',gap,counts)
def verify_spin_two():
    b,K,s,W,alpha=model((0,2),891)
    H=r.high(b,K,(0,1,2,3),alpha,False)
    F=r.high(b,K,(0,2,1,3),alpha,False)
    Y=exchange(b,H)
    for J,Z in F.items():match(Z,Y[J])
    g.note('PASS spin two recoupling',list(F))
if __name__=='__main__':
    verify_all()
    verify_spin_two()
