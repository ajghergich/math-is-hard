"""Finite covariance and counting bounds for the simple-cycle subseries only."""
from collections import defaultdict
import numpy as np
from path import build,blocks
from walk_tail import inserts
from grid import Basis
from cycle import rectangle,sequence


def decompose(T,A,B,js):
    b=Basis(tuple(map(int,js)))
    L=[]
    d=b.d
    Y=np.zeros((d,d))
    for s,k in zip(b.sls,b.js):
        Y[s,s]=np.fliplr(np.diag((-1.)**np.arange(2*k+1)))
    Y2=np.kron(Y,Y)
    for C in b.C:
        z=C.transpose(1,0,2).reshape(d*d,-1)
        L.append([z,z,Y2@z,Y2@z])
    out=[]
    normtest=0.
    for k,Lk in enumerate(L):
        m=2*k+1
        p=b.n[k]
        def invariant(X,a,t):
            F=Lk[a].T@X@Lk[t]
            R=np.trace(F.reshape(p,m,p,m),axis1=1,axis2=3)/m
            return R
        M=np.zeros((4,4,p,p))
        D={}
        for a in range(4):
            for t in range(4):
                M[a,t]=invariant(T[a,t^2],a,t)
        for i,j,l in B:
            X=A[i,j]@T[j^2,l]+B[i,j,l]
            D[i,j^2,l^2]=invariant(X,i,l^2)
        out.append((M,D))
    for a in range(4):
        for t in range(4):
            X=sum(L[k][a]@np.kron(M[a,t],np.eye(2*k+1))@L[k][t].T
                  for k,(M,D) in enumerate(out))
            normtest=max(normtest,np.max(abs(X-T[a,t^2])))
    print('raw versus invariant norm transfer, max entry',normtest,flush=True)
    assert normtest<1.e-9
    return out


def counts(maxlen):
    # Count all closed nonbacktracking walks at the origin. Also reject a
    # four-step return wholly inside a longer loop, except at the initial closure.
    dirs=[(-1,0),(0,-1),(1,0),(0,1)]
    table=defaultdict(int)
    for a in range(4):
        for b in range(4):
            if b==a^2:continue
            last=a^2
            first=b^2
            for c in range(4):
                if c==b^2:continue
                sec=c^2
                x0=dirs[first][0]+dirs[sec][0]
                y0=dirs[first][1]+dirs[sec][1]
                # Exploit dihedral equivalence with first direction 0.
                if first!=0:continue
                S={(x0,y0,sec):1}
                for n in range(3,maxlen+1):
                    U=defaultdict(int)
                    for (x,y,h),z in S.items():
                        for j,(dx,dy) in enumerate(dirs):
                            if h==j^2:continue
                            xx,yy=x+dx,y+dy
                            if abs(xx)+abs(yy)>maxlen-n:continue
                            if xx==0 and yy==0:
                                if j==last and n%2==0:
                                    for rot in range(4):
                                        table[n,(a+rot)%4,(b+rot)%4,(c+rot)%4]+=z
                                continue
                            U[xx,yy,j]+=z
                    S=U
    return table


def direct(seq,out):
    s,w=0.,1.
    for k,(M,D) in enumerate(out):
        n=2*k+1
        l=[a for (a,b) in seq]
        size=len(l)
        P=np.eye(len(M[0,0]))
        for i,a in enumerate(l):
            P=P@M[a,l[(i+1)%size]]
        w+=n*np.trace(P)
        for j in range(size):
            Q=D[l[j],l[(j+1)%size],l[(j+2)%size]]
            for i in range(j+2,j+size):
                Q=Q@M[l[i%size],l[(i+1)%size]]
            s+=n*np.trace(Q)
    return w,s


def bound(out,table,maxlen):
    # P[n,a,b] is the sum of X X^T for all length-n paths from a to b.
    total=np.zeros(maxlen+1)
    norms=np.zeros_like(total)
    for k,(M,D) in enumerate(out):
        p=len(M[0,0])
        eig=np.eye(p)
        P=np.stack([np.stack([eig*(i==j) for j in range(4)]) for i in range(4)])
        block=np.zeros_like(total)
        for length in range(1,maxlen+1):
            P=np.stack([sum(M[i,j]@P[j]@M[i,j].T for j in range(4)) for i in range(4)])
            n=length+2
            if n%2 or n>maxlen:continue
            for (a,b,c),Y in D.items():
                num=table[n,a,b,c]
                assert num>0 or n<=6
                if not num: continue
                V=Y@P[c,a]@Y.T
                block[n]+=.5*(2*k+1)*np.sqrt(num*p*max(0.,np.trace(V)))
                X=M[a,b]@M[b,c]
                V=X@P[c,a]@X.T
                norms[n]+=.5*(2*k+1)*np.sqrt(num*p*max(0.,np.trace(V)))
        total+=block
        print('spin',k,'dimension',p,'per-cell derivative tail from 14',sum(block[14:]),'from 18',sum(block[18:]))
    print('start length, rooted norm sum, per-cell derivative sum up to',maxlen)
    for n in range(8,27,2):
        print(n,sum(norms[n:]),sum(total[n:]))
    return total,norms


if __name__=='__main__':
    import argparse
    a=argparse.ArgumentParser()
    a.add_argument('file');a.add_argument('js')
    a.add_argument('--maxlen',type=int,default=40)
    a.add_argument('--g',type=float,default=.680)
    z=a.parse_args()
    v=build(z.file,z.js)
    T=blocks(v)
    A,B=inserts(v,T,z.g)
    out=decompose(T,A,B,z.js)
    for seq in (rectangle(1,1),rectangle(2,1),rectangle(1,3),sequence([2,2,3,0,3,0,1,1])):
        x,y=direct(seq,out)
        s=v.trace_cycle(z.g,seq)
        print(len(seq),'check residual',x-1-s[0],y-s[1]-s[2])
        assert abs(x-1-s[0])+abs(y-s[1]-s[2])<1.e-8
    ts=counts(z.maxlen)
    for n in (4,6,8,10):
        print('closed count',n,sum(v for (l,a,b,c),v in ts.items() if l==n))
    bound(out,ts,z.maxlen)
