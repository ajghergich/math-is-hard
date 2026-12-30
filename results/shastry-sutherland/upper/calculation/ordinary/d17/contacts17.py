"""Contract adjacent ordinary sites in the normalized angular basis."""
from functools import lru_cache
from itertools import product
from math import sqrt
import numpy as np
from sites17 import c,g,r,MASS,maximum

def rearrange(T,m,order):
    """Order the wires of a three-leg singlet."""
    wires=g.legs(m)
    assert len(wires)==3 and set(wires)==set(order)
    ids=tuple(wires.index(k) for k in order)
    odd=sum(a>b for i,a in enumerate(ids) for b in ids[i+1:])%2
    return {tuple(x[k] for k in ids):((-1)**(odd*sum(x)))*V.transpose(ids) for x,V in T.items()}

def root(C):
    R={}
    for j,A in C.items():
        v,U=np.linalg.eigh(A)
        S=R[j]=U*np.sqrt(np.maximum(v,0))
        assert g.norm(S)<1.6 and g.norm(A-S@S.T)<1.e-10
    return R

def gate2(T,m,p):
    i=g.legs(m).index(p)
    return {j:(X.T if i else X)/sqrt(r.mult(j)) for (j,k),X in T.items()}

def direct(T,m,n,a,h,front):
    # Arrange the first site so it has no exterior wires on front.
    def ext(m,a):return set(g.legs(m))-{a}
    if len(ext(m,a)&set(front)) and ext(m,a)-set(front):
        return direct(T,n,m,h,a,front)
    if ext(m,a)&set(front):front=tuple(set(range(4))-set(front))
    assert not ext(m,a)&set(front)
    i=g.legs(m).index(a)
    l=g.legs(n).index(h)
    C=r.lowmap(T[m],i)
    left=ext(n,h)&set(front)
    right=ext(n,h)-set(front)
    if not left:
        D=r.lowmap(T[n],l)
        return abs(sum(r.mult(j)*float(np.sum(C[j]*D[j])) for j in C))
    S=root(C)
    if not right:
        D=r.lowmap(T[n],l)
        return max(c.op(S[j].T@D[j]@S[j]) for j in C)
    u,=left
    Y={x:r.axis(X,S[x[l]].T,l) for x,X in T[n].items()}
    return max(map(c.op,r.lowmap(Y,g.legs(n).index(u)).values()))

def changed_rows(b,J,X,index,gate):
    for (i,j),sl in b.pair[J].items():
        n,d=b.dim[i],b.dim[j]
        Y=X[sl].reshape(n,d,-1)
        yield i,j,sl,r.axis(Y,gate[(i,j)[index]].T,index)

def balance(b,H,order,p,gate):
    k=order.index(p)
    best=0.
    for J,A in H.items():
        X=A if k<2 else A.T
        Z=np.empty_like(X,order='C')
        for i,j,sl,Y in changed_rows(b,J,X,k%2,gate):
            Z[sl]=Y.reshape(sl.stop-sl.start,-1)
            del Y
        u=maximum({J:Z},keep=False) if best<1.e-10 or (1+1.e-7)*g.norm(Z)+1.e-11>best else best
        best=max(best,u)
        del Z
    return best

def bend(b,H,order,p,gate):
    k=order.index(p)
    A={i:np.zeros((b.dim[i],)*2) for i in b.r}
    for J,M in H.items():
        X=M if k<2 else M.T
        for i,j,sl,Y in changed_rows(b,J,X,k%2,gate):
            a=(j,i)[k%2]
            U=np.moveaxis(Y,1-k%2,0).reshape(b.dim[a],-1)
            A[a]+=(U@U.T)*(r.mult(J)/r.mult(a))
            del U,Y
    return max(map(c.op,A.values()))

@lru_cache(None)
def recouple(a,b,c0,d):
    """Change pairings from ab,cd to ac,bd on four integer spins."""
    left=tuple(range(max(abs(a-b),abs(c0-d)),min(a+b,c0+d)+1))
    right=tuple(range(max(abs(a-c0),abs(b-d)),min(a+c0,b+d)+1))
    assert len(left)==len(right)
    values=[]
    for m in range(-min(a,c0),min(a,c0)+1):
        for n in range(-min(b,d),min(b,d)+1):
            v=[r.cg(a,c0,K,m,-m)*r.cg(b,d,K,n,-n) for K in right]
            u=[(-1)**(m+n)*r.cg(a,b,J,m,n)*r.cg(c0,d,J,-m,-n) for J in left]
            values.append((v,u))
    L=np.array([[sum(v[k]*u[j] for v,u in values) for j in range(len(left))] for k in range(len(right))])
    if left:
        assert g.norm(L.T@np.diag(list(map(r.mult,right)))@L-np.diag(list(map(r.mult,left))))<1.e-11
    return left,right,L

def exchange(b,H):
    """Return the angular tensor after transposing its middle two wires."""
    X={J:np.zeros((b.size[J],)*2) for J in b.J}
    for i,j,k,l in product(b.r,repeat=4):
        src,dst,L=recouple(i,j,k,l)
        if not src:continue
        shape=b.dim[i],b.dim[j],b.dim[k],b.dim[l]
        for h,J in enumerate(src):
            if J not in H:continue
            V=H[J][b.pair[J][i,j],b.pair[J][k,l]].reshape(shape)
            Y=V.transpose(0,2,1,3).reshape(shape[0]*shape[2],-1)
            for v,K in enumerate(dst):
                if L[v,h]:X[K][b.pair[K][i,k],b.pair[K][j,l]]+=L[v,h]*Y
            del V,Y
    return X

def factor(b,T,J):
    Y=np.empty((b.size[J],b.dim[J]))
    for (i,j),sl in b.pair[J].items():
        Y[sl]=T[i,j,J].reshape(-1,b.dim[J])
    return Y

def triples(b,A,B):
    D={}
    for J in b.r:
        Y=factor(b,A,J)
        Z=Y if A is B else factor(b,B,J)
        D[J]=Y@Z.T
        D[J]*=(-1)**J/r.mult(J)
    return D

def cross(b,T,m,n,a,h,order):
    def arrange(k,w):
        ext=tuple(i for i in order if i in g.legs(k) and i!=w)
        assert len(ext)==2 and ext[0] in order[:2] and ext[1] in order[2:]
        return rearrange(T[k],k,ext+(w,))
    A,B=arrange(m,a),arrange(n,h)
    return exchange(b,triples(b,A,B))

def category(key,order):
    ax,m,n=key
    assert c.valid(ax,m,n)
    a,h=ax+2,ax
    front=order[:2]
    if m==15 and n==15:return 'four'
    if m==15 or n==15:
        p,l=(a,n) if m==15 else (h,m)
        ext=set(g.legs(l))-{p^2}
        if len(ext)==1:
            o,=ext
            return 'balanced' if (p in front)==(o in front) else 'bend'
        return 'dense' if len(ext&set(front))==1 else 'root'
    def split(k,w):
        ext=set(g.legs(k))-{w}
        return len(ext)==2 and len(ext&set(front))==1
    return 'cross' if split(m,a) and split(n,h) else 'small'

def pair(b,T,H,order,key):
    kind=category(key,order)
    ax,m,n=key
    a,h=ax+2,ax
    if kind=='small':
        square=direct(T,m,n,a,h,order[:2])
        return sqrt(square+2.e-9)+3.1*MASS
    if kind=='cross':
        Y=cross(b,T,m,n,a,h,order)
        return maximum(Y,keep=False)+3.1*MASS
    p,l=(a,n) if m==15 else (h,m)
    if kind=='root':
        S=root(r.lowmap(T[l],g.legs(l).index(p^2)))
        u=balance(b,H,order,p,S)
        return sqrt(u*u+6.e-9)+5.6*MASS
    assert kind in ('balanced','bend')
    S=gate2(T[l],l,p^2)
    if kind=='balanced':return balance(b,H,order,p,S)+5.6*MASS
    return sqrt(bend(b,H,order,p,S)+6.e-9)+5.6*MASS

def sidegram(b,H,side,consume=False):
    assert side in (0,1)
    G={}
    for J in b.J:
        X=H.pop(J) if consume else H[J]
        G[J]=X.T@X if side else X@X.T
        if J%2:G[J]*=-1
        del X
    return exchange(b,G)

def lowgram(b,T,m,a,u,w):
    R=rearrange(T[m],m,(a,u,w))
    return exchange(b,triples(b,R,R))

def dense(b,P,front,p,T,m):
    a=p^2
    u,=set(g.legs(m))&set(front)
    w,=set(g.legs(m))-{a,u}
    assert a not in front and w not in front and p in front
    G=lowgram(b,T,m,a,u,w)
    X={}
    for J in b.J:
        Y=P[J] if p==front[1] else P[J].T
        X[J]=Y@G.pop(J)
        if J%2:X[J]*=-1
    return exchange(b,X)

def cases(order,side):
    front=order[2*side:2*side+2]
    for p,u in product(front,repeat=2):
        a=p^2
        w,=set(order)-{*front,a}
        m=(1<<a)|(1<<u)|(1<<w)
        key=(p%2,15,m) if p>=2 else (p,m,15)
        assert category(key,order)=='dense'
        yield key,p,m

def dense_price(Y):
    return sqrt(maximum(Y,keep=False)+1.2e-8)+5.6*MASS
