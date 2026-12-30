"""Verify high-degree overlaps with spectator spins and multiplicity signs."""
from contact20 import *
from four17 import overlap,d4,p44

RANKS=(20,24,11,3)
def factors(B,H,t,s):
    assert r.fullmass(H)<3.
    assert set(H)=={j for j,n in B.sector[s].size.items() if n}
    shifts={}
    F=({}, {})
    for j in tuple(H):
        X=H.pop(j)
        k=RANKS[j] if j<len(RANKS) else 0
        if k:shifts[j],F[0][j],F[1][j]=d4.propose(X,k)
        else:shifts[j]=fbound(X)**2+1.e-12
        del X
        assert 0<shifts[j]<.02
        g.note('factor',t,s,j,k,shifts[j])
    for Y in F:assert sum(g.norm(x)**2 for x in Y.values())<10
    return shifts,F

def layout(B,F,R,sign):
    rows={}
    off=0
    for s in SIG:
        for J,X in F[s].items():
            for y in B.labels:
                if y[1]*s!=sign or not r.legal(J,y[0],R):continue
                n=X.shape[1]*B.dim[y]
                rows[J,s,y]=slice(off,off+n)
                off+=n
    return rows,off

def arm(B,F,row,p,J,s,x,i):
    b=B.sector[s]
    V=F[s][J]
    if p==row[1]:return V[b.pair[J][x,i]].reshape(b.dim[x],b.dim[i],-1)
    assert p==row[0]
    X=V[b.pair[J][i,x]].reshape(b.dim[i],b.dim[x],-1)
    return (-1)**(x[0]+i[0]-J)*X.transpose(1,0,2)

def combine(B,L,V,a,h,p,R,t):
    l,n=layout(B,L,R,t)
    m,d0=layout(B,V,R,t)
    assert n==d0 and n<=4906
    X=np.zeros((n,n))
    for (J,s,y),sl in l.items():
        for (K,u,x),sc in m.items():
            for j in B.b.r:
                i=(j,t*s*u)
                if i not in B.dim or not r.legal(x[0],j,J) or not r.legal(y[0],j,K):continue
                f=overlap(J,y[0],K,x[0],j,R)
                if not f:continue
                A=arm(B,L,a,p,J,s,x,i)
                C=arm(B,V,h,p^2,K,u,y,i)
                Y=np.einsum('cia,dib->adbc',A,C,optimize=True)
                X[sl,sc]+=f*Y.reshape(sl.stop-sl.start,-1)
    return X

def diag(B,F,R,t):
    rows,n=layout(B,F,R,t)
    z=np.empty(n)
    for (J,s,y),sl in rows.items():
        A=F[s][J]
        C=A.T@A
        v=C.diagonal().copy()
        C.flat[::len(C)+1]=0.
        assert g.norm(C)<1.e-6
        z[sl]=np.repeat(v+g.norm(C)+1.e-10,B.dim[y])
    assert 0<min(z)<=max(z)<.2
    return z

def price(B,F,p0,order,ax):
    p=ax+2
    a,h=order[:2],order[2:]
    L,V=F
    if p not in a:a,h,L,V=h,a,V,L
    for X in (L,V):
        assert set(X)==set(SIG)
        for s in SIG:
            assert set(X[s])==set(range(len(RANKS)))
            for j,k in enumerate(RANKS):assert X[s][j].shape==(B.sector[s].size[j],k)
            assert sum(g.norm(Z)**2 for Z in X[s].values())<10
    best=0.
    for R,t in product(range(max(B.b.r)+len(RANKS)),SIG):
        X=combine(B,L,V,a,h,p,R,t)
        u=p44.search(X,p0,diag(B,L,R,t),diag(B,V,R,t))
        g.note('four-four',ax,R,t,'width',len(X),'bound',u)
        del X
        assert u>0
        best=max(best,u)
    return best+9*MASS
