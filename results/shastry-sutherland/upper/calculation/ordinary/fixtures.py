"""Test all orientations of the local reductions on independent small dense tensors."""
import numpy as np
from itertools import product
import checker as ch
import dense34 as d3
import dense44 as d4

D=3
q=D*D
M=np.subtract.outer(np.arange(D),np.arange(D)).ravel()
IX={m:np.flatnonzero(M==m) for m in range(-2,3)}
N=sum(len(x)**2 for x in IX.values())
for mod in (ch,d3,d4):
    mod.D,mod.q,mod.M,mod.IX,mod.N=D,q,M,IX,N
d3.NEG=d3.change_sign()
d4.NEG=d3.NEG
rng=np.random.default_rng(13435)
def array(L,scale):
    dims=(q,)*len(L)
    a=rng.integers(-2,3,size=dims)
    z=sum(ch.SIGN[j]*r for j,r in zip(L,np.ix_(*(M for i in L))))
    a[z!=0]=0
    t=np.arange(q).reshape(D,D).T.ravel()
    return (a+a[np.ix_(*(t for i in L))]) * scale
def vectors(L):
    grid=np.arange(q**len(L)).reshape((q,)*len(L))
    out=[]
    for x in product(range(-2,3),repeat=len(L)):
        if sum(ch.SIGN[j]*m for j,m in zip(L,x)):continue
        out.extend(grid[np.ix_(*(IX[m] for m in x))].ravel())
    return out
def restricted(A,i,p,B,j,front):
    a=i.index(p)
    b=j.index(p^2)
    T=np.tensordot(A,B,axes=([a],[b]))
    L=i[:a]+i[a+1:]+j[:b]+j[b+1:]
    u=[t for t,k in enumerate(L) if k in front]
    v=[t for t,k in enumerate(L) if k not in front]
    Y=T.transpose(u+v).reshape(q**len(u),-1)
    return Y[np.ix_(vectors(tuple(L[k] for k in u)),vectors(tuple(L[k] for k in v)))]
def sv(A):return np.linalg.svd(A,compute_uv=False)
def equal(A,B):
    assert A.shape==B.shape and np.linalg.norm(A-B)<1.e-11
def run():
    L=(0,1,2,3)
    F=array(L,2.**-8)
    B={z:F[np.ix_(*(IX[x] for x in z))] for z in product(ch.CH,repeat=4) if sum(i*j for i,j in zip(ch.SIGN,z))==0}
    nums=[0,0,0,0,0]
    for s,order in enumerate(ch.ORD):
        for p in (2,3):
            for i,j in product(ch.MASKS,repeat=2):
                J,K=ch.legs(i),ch.legs(j)
                if len(J)!=3 or len(K)!=3 or p not in J or p^2 not in K:continue
                X,Y=array(J,2.**-6),array(K,2.**-6)
                A,C=ch.arrange(X,i,order[:2],p),ch.arrange(Y,j,order[:2],p^2)
                if A.shape!=C.shape or A.shape!=(q,q,q):continue
                def ext(R,k):return (k,)+tuple(t for t in order if t in R and t!=k)
                full=restricted(X,J,p,Y,K,order[:2])
                equal(full,ch.cross(A,C,ext(J,p),ext(K,p^2)))
                nums[4]+=1
        for front in (order[:2],order[2:]):
            H=d3.grams(B,front)
            for key,p,m in d3.cases(s,front):
                J=ch.legs(m)
                T=array(J,2.**-7)
                Y=restricted(F,L,p,T,J,front)
                G=d3.gram34(H,front,p,T,m)
                equal(G,Y@Y.T)
                ch.wrong(lambda:equal(G,Y[:,1:]@Y[:,1:].T))
                nums[0]+=1
            for p in front:
                for o in L:
                    if o==p^2:continue
                    J=tuple(sorted((p^2,o)))
                    T=array(J,2.**-6)
                    W=ch.gate2(T,p,o)
                    Y=restricted(F,L,p,T,J,front)
                    if o in front:
                        v=ch.four(B,order,p,W)
                        equal(sv(Y),sv(v))
                        nums[1]+=1
                    else:
                        l,=set(front)-{p}
                        # The production bend code uses a fixed 54 by 54 Gram.
                        G=np.zeros((len(IX[0]),)*2)
                        for z,S in B.items():
                            if z[l]:continue
                            U=ch.move(S,W[z[p]].T,p)
                            U=np.moveaxis(U,l,0).reshape(len(G),-1)
                            G+=U@U.T
                        equal(G,Y@Y.T)
                        nums[2]+=1
            back=tuple(i for i in L if i not in front)
            A,C={},{}
            for h in range(3):
                X=d3.maps(B,front,h)
                a,u,v=d4.propose(X,min(6,len(X)-1))
                assert a>0
                ch.wrong(lambda:d4.factor_check(X,np.zeros_like(u),1.e-10))
                A[h]=X
                C[-h]=X.T
            for p in front:
                Y=restricted(F,L,p,F,L,front)
                Z=d4.combine(A,C,front,back,p)
                equal(sv(Y),sv(Z))
                ch.wrong(lambda:equal(sv(Y),sv(Z*.998)))
                nums[3]+=1
    assert nums==[16,16,8,8,16],nums
    print('PASS direct 34, balanced, bend, direct 44, and 33 counts',nums)
if __name__=='__main__':run()
