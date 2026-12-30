"""Check angular projection against direct double tensor contractions."""
from itertools import product
from math import sqrt
import numpy as np
import gauge17 as g
import radial17 as r
from angles import Space,cg
from sites17 import small,c,maximum

def model(js,seed):
    s=Space(js)
    rng=np.random.default_rng(seed)
    d,q=s.d,s.q
    copy_indices=np.repeat(np.arange(len(js)),[2*j+1 for j in js])
    ket=np.zeros((16,d,d,d,d))
    modes={}
    for a,b,k,l in product(range(d),repeat=4):
        m,n,p,t=map(int,s.mag[[a,b,k,l]])
        if m+n!=p+t:continue
        copies=tuple(int(x) for x in copy_indices[[a,b,k,l]])
        A,B,C,D=[js[i] for i in copies]
        for J in range(max(abs(A-B),abs(C-D)),min(A+B,C+D)+1):
            key=copies+(J,)
            if key not in modes:modes[key]=float(rng.integers(-64,65))/512
            ket[3,a,b,k,l]+=modes[key]*cg(A,B,J,m,n)*cg(C,D,J,p,t)
    msg=(np.arange(1,len(js)+1)/8.)[copy_indices]
    msg/=g.norm(msg)
    W=np.zeros((4,q,q))
    for j,n in s.dims.items():
        x=np.eye(n)+rng.integers(-8,9,size=(2,n,n))/128.
        y=np.linalg.inv(x).swapaxes(1,2)
        for m in range(-j,j+1):
            C=s.C[j,m]
            W+=C@np.concatenate((x,y))@C.T
    alpha=float(g.ALPHA)
    return r.Frame(s,msg,W),ket,msg,W,alpha

def raw(K,legs,s,W,alpha):
    n=len(legs)
    d=len(s)
    X=K.transpose([i+1 for i in legs]+[0]+[i+1 for i in range(4) if i not in legs]).reshape(d**n,-1)
    A=(X@X.T).reshape((d,)*(2*n)).transpose([k for i in range(n) for k in (i,n+i)]).reshape((d*d,)*n)
    e=np.diag(s).ravel()
    for i,j in enumerate(legs):
        U=W[j]@(np.eye(d*d)-np.outer(e,e))
        A=np.moveaxis(np.tensordot(U,A,axes=(1,i)),0,i)
    return alpha*A

def coupled(b,a,h,J,M):
    def wire(z,j,m):
        if z<2:return b.space.C[j,m]
        return (-1)**(j+m)*b.space.C[j,-m]
    A=np.zeros((b.q**2,b.size[J]))
    for (i,j),sl in b.pair[J].items():
        for m in range(-i,i+1):
            n=M-m
            if abs(n)<=j:A[:,sl]+=cg(i,j,J,m,n)*np.kron(wire(a,i,m),wire(h,j,n))
    return A

def match(x,y):
    assert g.norm(x-y)<3.e-11*max(1.,g.norm(y)),g.norm(x-y)

def check(js):
    b,K,s,W,alpha=model(js,347)
    order0=g.ORD[0]
    for m in g.MASKS:
        if m==15:continue
        legs=g.legs(m)
        R=raw(K,legs,s,W,alpha)
        V=r.low(b,K,legs,alpha)
        match(r.lowmass(V),g.norm(R))
        for i in range(len(legs)):
            A=np.moveaxis(R,i,0).reshape(b.q,-1)
            Y=np.zeros((b.q,b.q))
            for j,X in r.lowmap(V,i).items():
                for h in range(-j,j+1):
                    C=b.space.C[j,h]
                    Y+=C@X@C.T
            match(Y,A@A.T)
        for order in g.ORD:
            p=[legs.index(k) for k in order if k in legs]
            d=b.q**sum(k in order[:2] for k in legs)
            t=np.linalg.svd(R.transpose(p).reshape(d,-1),compute_uv=False)[0]
            assert t<=small(V,m,order)<t+1.e-4
    g.note('PASS direct low contractions',js)
    R=raw(K,order0,s,W,alpha)
    for order in g.ORD:
        A=R.transpose(order).reshape(b.q**2,b.q**2)
        H=r.high(b,K,order,alpha,False)
        match(g.norm(A),r.fullmass(H))
        for J,Z in H.items():
            for M in range(-J,J+1):
                U=coupled(b,*order[:2],J,M)
                V=coupled(b,*order[2:],J,-M)
                match((U.T@A)@V,(-1)**M*Z)
        u=max(np.linalg.svd(Z,compute_uv=False)[0] for Z in H.values())
        assert u<=maximum(H)<u+2.e-4
        V=coupled(b,*order[2:],0,0)
        U=coupled(b,*order[:2],0,0)
        bad=H[0].copy()
        bad[0,0]+=1.e-5
        c.wrong(lambda:match(U.T@A@V,bad))
        c.wrong(lambda:match(g.norm(A),r.fullmass({k:v for k,v in H.items() if k!=1})))
        g.note('PASS full angular reconstruction',js,order,len(H),'sectors, rejected changed cell and missing sector')
if __name__=='__main__':
    for js in ((0,1),(0,2)):check(js)
