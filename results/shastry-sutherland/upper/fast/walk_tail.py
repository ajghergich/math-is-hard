"""A finite sufficient test for the simple-cycle subseries. Floating point screen."""
import argparse
import numpy as np
from path import build,blocks
from plaquettes import G


def weights(T,penalty=0.,niter=100):
    # T[a,b] enters via a, exits via b, then enters the next site via b^2.
    d=T.shape[-1]
    P=np.array([np.eye(d)]*4)
    for _ in range(niter):
        A=np.stack([sum(T[a,b]@P[b^2]@T[a,b].T for b in range(4) if a!=b) for a in range(4)])
        r=np.linalg.norm(A)/np.linalg.norm(P)
        P=A/r+penalty*np.eye(d)
        P=P/(np.max(np.linalg.eigvalsh(P)))
    return P


def gauges(T,r):
    n=T.shape[-1]
    P=np.array([np.eye(n)]*4)
    for i in range(100):
        H=np.stack([sum(T[a,b]@P[b^2]@T[a,b].T for b in range(4) if a!=b) for a in range(4)])
        old=P
        P=np.eye(n)+H/r
        if np.linalg.norm(P-old)<1.e-9*np.linalg.norm(P):break
    H=np.stack([sum(T[a,b]@P[b^2]@T[a,b].T for b in range(4) if a!=b) for a in range(4)])
    L=np.linalg.cholesky(P)
    B=np.linalg.inv(L)
    K=np.max(np.linalg.eigvalsh(B@H@B.transpose(0,2,1)))
    return L,B,K


def inserts(v,T,g):
    v.terms(g)
    A={}
    B={}
    Q=v.P
    for i,j in v.local:
        A[i,j]=Q@v.local[i,j]@Q
        for k in range(4):
            if j^2==k:continue
            M=0.
            C=v.edgeJ(g,j)
            for a,b in zip(*np.nonzero(C)):
                M=M+C[a,b]*(v.two(i,j)[a]@v.two(j^2,k)[b])
            B[i,j,k]=Q@M@Q-v.edges[j]*(T[i,j]@T[j^2,k])
    return A,B


def constants(v,T,r,g,check=False):
    n=len(v.edge)
    L,D,k=gauges(T,r)
    A,B=inserts(v,T,g)
    def norm(q):
        return np.sqrt(sum(np.sum((D[idx[0]]@x@L[idx[-1]^2])**2) for idx,x in q.items()))
    # For a fixed marked site (or marked edge) and orientation, use only the
    # remainder of the walk. Sum all first labels by Cauchy-Schwarz.
    C1=norm(A)*np.sqrt(3*n)*2.
    C2=norm(B)*np.sqrt(9*n)*2.
    # A fixed remaining path admits at most three first steps (one mark), or
    # three choices of the intermediate direction (two marks). The last label
    # must close on the first incident direction. See SIMPLE.md.
    t=np.sqrt(3*k)
    print("requested",r,"actual quadratic ratio",k,"growth",t,"energy constants",C1,C2,
          "condition",np.max(np.linalg.norm(L,axis=(1,2)))*np.max(np.linalg.norm(D,axis=(1,2))),flush=True)
    if check:
        from cycle import rectangle,sequence
        for seq in (rectangle(1,1),rectangle(1,2),sequence([2,2,3,0,3,0,1,1])):
            norm,local,edge,rel=v.trace_cycle(g,seq)
            total=0.
            for j,(a,b) in enumerate(seq):
                U=np.eye(n)
                for i in range(2,len(seq)):
                    U=U@T[seq[(j+i)%len(seq)]]
                q,k2=seq[(j+1)%len(seq)]
                total+=np.trace((A[a,b]@T[q,k2]+B[a,b,k2])@U)
            print("cycle control",len(seq),local+edge,total,flush=True)
            assert abs(total-(local+edge))<1.e-8
    for low in (14,18,22,26,30,34,38):
        tail=2*n*t**low/(1.-t*t)
        de=(C1*t**(low-1)+C2*t**(low-2))/(1.-t*t)
        print("N >=",low,"rooted norm tail",tail,"energy derivative tail per cell",de)
    return k,C1,C2


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('file')
    p.add_argument('js')
    p.add_argument('--g',type=float,default=.680)
    p.add_argument('--r',type=float,nargs='+',default=[.14,.15])
    a=p.parse_args()
    v=build(a.file,a.js)
    T=blocks(v)
    print("Only unbranched single cycles. No bound on the full lattice energy.")
    for i,r in enumerate(a.r):
        constants(v,T,r,a.g,check=i==0)
