"""Measure degree-two propagation norms in the connected loop expansion."""
import numpy as np
import time
from itertools import product
from general import General
from cycle import Cavity


def build(file,js):
    from tree import Tree
    m=Tree(len(js)-1) if set(js[1:])=={'1'} else General(tuple(map(int,js)),freeze=True)
    v=Cavity(m,np.load(file))
    assert max(np.linalg.norm(v.value((k,))-v.edge) for k in range(4))<1.e-7
    v.model=None
    return v


def blocks(v):
    n=v.d**2
    T=np.zeros((4,4,n,n))
    for a,b in product(range(4),repeat=2):
        if a!=b:
            T[a,b]=v.P@v.value((a,b))@v.P
    return T


def expand(v):
    T=blocks(v)
    active=[(0,np.eye(v.d**2))]
    for length in range(1,6):
        active=[(e^2,a@T[k,e]) for k,a in active for e in range(4) if e!=k]
        s=np.array([np.linalg.svd(M,compute_uv=False) for _,M in active])
        v1=np.sum(s[:,0])
        print("length",length,"path sum",v1,"root",v1**(1/length),
              "F sum",np.linalg.norm(s,axis=1).sum(),"max-root",s[:,0].max()**(1/length),flush=True)
    # A quadratic metric minimizes the total path bound. Use the Ruelle map
    # on positive semidefinite weights to bound the sum of squared norms.
    V=np.array([v.P]*4)
    for i in range(30):
        X=np.stack([sum(T[a,b]@V[b^2]@T[a,b].T for b in range(4) if a!=b) for a in range(4)])
        k=np.linalg.norm(X)/np.linalg.norm(V)
        V=X/k
    print("quadratic map radius",k,"Cauchy bound for growth",np.sqrt(3*k))
    for a,b in [(0,1),(0,2),(0,3)]:
        A=T[a,b]
        print(a,b,"operator, Frobenius",np.linalg.norm(A,2),np.linalg.norm(A))
    for missing in (1,2,3):
        p=[i for i in range(4) if i!=missing]
        M=v.value(p)
        for j in range(3):
            M=np.moveaxis(np.tensordot(v.P,M,axes=(1,j)),0,j)
        M=M.reshape(len(v.P),-1)
        print("branch missing",missing,"op",np.sqrt(np.linalg.eigvalsh(M@M.T)[-1]),"F",np.linalg.norm(M))
    if v.d<=7:
        # A direct four-leg action would make a 2401 by 2401 matrix.
        K=v.value((0,1,2,3))
        for j in range(4):
            K=np.moveaxis(np.tensordot(v.P,K,axes=(1,j)),0,j)
        A=K.reshape(len(v.P),-1)
        print("four op 1-3",np.sqrt(np.linalg.eigvalsh(A@A.T)[-1]),"F",np.linalg.norm(K))
        for i in (1,2):
            A=np.moveaxis(K,i,1).reshape(len(v.P)**2,-1)
            x=np.random.default_rng(273).normal(size=A.shape[1])
            for j in range(18):
                x=A.T@(A@x);x/=np.linalg.norm(x)
            print("four op 2-2 (power iteration estimate), partner",i,np.linalg.norm(A@x))


if __name__=='__main__':
    import sys
    expand(build(*sys.argv[1:]))
