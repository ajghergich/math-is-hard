"""Construct ordinary angular prices in the two signed sectors at dimension 20."""
import sys
from itertools import product
from math import sqrt
import numpy as np
import freeze20 as frozen
import gauge20 as g
from block20 import Signed,SIG
import angular20 as r
import contacts17 as d
from sites17 import c,maximum,fbound,small

MASS=1.25e-6
def setup(label):
    Z,s,W,m=frozen.load(frozen.folder(label))
    b=r.Frame(g.space(),s,W)
    assert list(b.size.values())==[4120,9606,9614,6167,2713,818,162,19,1]
    B=Signed(b)
    T={k:r.low(b,g.openket(Z,s,k),g.legs(k),float(g.ALPHA)) for k in g.MASKS if k!=15}
    V={k:B.low(A) for k,A in T.items()}
    for k in T:assert abs(r.lowmass(T[k])-r.lowmass(V[k]))<1.e-9
    assert max(r.lowmass(A) for A in T.values())<1.5
    assert max(r.lowmass(A) for A in V.values())<1.5
    g.note('signed setup',B.dim,'masses',{k:r.lowmass(Y) for k,Y in V.items()})
    return B,T,V,g.openket(Z,s,15),m

def rearrange(T,m,order):
    legs=g.legs(m)
    assert len(legs)==3 and set(legs)==set(order)
    ids=tuple(legs.index(i) for i in order)
    odd=sum(u>v for i,u in enumerate(ids) for v in ids[i+1:])%2
    return {tuple(x[k] for k in ids):((-1)**(odd*sum(j for j,s in x)))*V.transpose(ids) for x,V in T.items()}

def lowmap(T,i):
    out={}
    for names,A in T.items():
        x=names[i]
        Y=np.moveaxis(A,i,0).reshape(A.shape[i],-1)
        if x not in out:out[x]=np.zeros((len(Y),)*2)
        out[x]+=Y@Y.T/r.mult(x[0])
    return out

def gate(T,m,p):
    i=g.legs(m).index(p)
    return {x:(X.T if i else X)/sqrt(r.mult(x[0])) for (x,y),X in T.items()}

def bent(sec,H,order,p,gate0):
    k=order.index(p)
    out={x:np.zeros((sec.dim[x],)*2) for x in sec.r}
    for J,M in H.items():
        X=M if k<2 else M.T
        for i,j,sl,Y in d.changed_rows(sec,J,X,k%2,gate0):
            x=(j,i)[k%2]
            U=np.moveaxis(Y,1-k%2,0).reshape(sec.dim[x],-1)
            out[x]+=(U@U.T)*(r.mult(J)/r.mult(x[0]))
            del U,Y
    return out

def symblocks(B,s):
    b=B.sector[s]
    return {J:np.zeros((b.size[J],)*2) for J in b.J if b.size[J]}

def triple_gram(B,A,C,s):
    # Pair the exterior wires in positions 0,2 and 1,3.
    Z=symblocks(B,s)
    b=B.sector[s]
    pairs=[(a,c0) for a,c0 in product(B.labels,repeat=2) if a[1]*c0[1]==s]
    for (a,c0),(h,k) in product(pairs,repeat=2):
        src,dst,L=d.recouple(a[0],h[0],c0[0],k[0])
        parity=a[1]*h[1]
        for u,j in enumerate(src):
            x=(j,parity)
            if x not in B.dim:continue
            P=A[a,h,x].reshape(-1,B.dim[x])
            Q=C[c0,k,x].reshape(-1,B.dim[x])
            S=P@Q.T
            S*=(-1)**j/r.mult(j)
            shape=tuple(B.dim[t] for t in (a,h,c0,k))
            Y=S.reshape(shape).transpose(0,2,1,3).reshape(shape[0]*shape[2],-1)
            for v,J in enumerate(dst):
                if L[v,u]:Z[J][b.pair[J][a,c0],b.pair[J][h,k]]+=L[v,u]*Y
            del S,Y
    return Z

def crossed(B,V,key,order,s):
    ax,m,n=key
    def reorder(k,w):
        ext=tuple(i for i in order if i in g.legs(k) and i!=w)
        assert len(ext)==2 and ext[0] in order[:2] and ext[1] in order[2:]
        return rearrange(V[k],k,ext+(w,))
    return triple_gram(B,reorder(m,ax+2),reorder(n,ax),s)

def transform(B,H,a,h,c0,k):
    s=a[1]*h[1]
    t=a[1]*c0[1]
    assert s==c0[1]*k[1] and t==h[1]*k[1]
    src,dst,L=d.recouple(a[0],h[0],c0[0],k[0])
    b=B.sector[s]
    d0=B.sector[t]
    shape=tuple(B.dim[x] for x in (a,h,c0,k))
    out=[]
    for v,J in enumerate(dst):
        sl,sk=d0.pair[J][a,c0],d0.pair[J][h,k]
        Z=H[t][J][sl,sk]
        Y=np.zeros_like(Z)
        for u,j in enumerate(src):
            if not L[v,u]:continue
            A=H[s][j][b.pair[j][a,h],b.pair[j][c0,k]].reshape(shape)
            Y+=L[v,u]*A.transpose(0,2,1,3).reshape(Y.shape)
        out.append((Z,Y))
    return out

def exchange(B,H):
    # The transposition of the two central labels is an involution.
    for a,h,c0,k in product(B.labels,repeat=4):
        if h>c0 or a[1]*h[1]*c0[1]*k[1]!=1:continue
        pieces=transform(B,H,a,h,c0,k)
        if h!=c0:pieces.extend(transform(B,H,a,c0,h,k))
        for Z,Y in pieces:Z[:]=Y
        del pieces
    return H
def sidegrams(B,K,order,side,block=6):
    G={}
    for s in SIG:
        H=B.high(K,order,s,float(g.ALPHA),block,True)
        assert r.fullmass(H)<3
        for J in tuple(H):
            X=H.pop(J)
            G.setdefault(s,{})[J]=X.T@X if side else X@X.T
            if J%2:G[s][J]*=-1
            del X
        g.note('side Gram',side,s)
    return exchange(B,G)

def dense(B,P,front,p,V,m):
    l=p^2
    u,=set(g.legs(m))&set(front)
    w,=set(g.legs(m))-{l,u}
    assert p in front and l not in front and w not in front
    F=rearrange(V[m],m,(l,u,w))
    G={}
    for s in SIG:
        G[s]=triple_gram(B,F,F,s)
        for J,X in G[s].items():
            A=P[s][J] if p==front[1] else P[s][J].T
            for start in range(0,len(X),512):
                sl=slice(start,start+512)
                X[:,sl]=A@X[:,sl]
            if J%2:X*=-1
    return exchange(B,G)

def take_max(G):
    best=0.
    for s in SIG:
        order=sorted(G[s],key=lambda J:-g.norm(G[s][J]))
        for J in order:
            X=G[s].pop(J)
            if fbound(X)>best:best=max(best,maximum({J:X},keep=False))
            del X
    assert best>0
    return best

def lowcases(B,T,V,t):
    order=g.ORD[t]
    out={k:small(A,k,order)+1.01*MASS for k,A in T.items()}
    for k in sorted(key for key in c.expected() if type(key)==tuple):
        kind=d.category(k,order)
        axis,m,n=k
        if kind=='small':
            u=d.direct(T,m,n,axis+2,axis,order[:2])
            out[k]=sqrt(u+2.e-9)+3.1*MASS
        elif kind=='cross':
            best=0.
            for s in SIG:
                Y=crossed(B,V,k,order,s)
                best=max(best,maximum(Y,keep=False))
                del Y
            out[k]=best+3.1*MASS
            g.note('cross',t,k,best)
    assert len(out)==82
    return out

def gates(B,H,V,t,s):
    order=g.ORD[t]
    sec=B.sector[s]
    assert r.fullmass(H)<3.
    out={15:maximum(H,keep=True,report=True)+1.01*MASS}
    bends={}
    for key in sorted(k for k in c.expected() if type(k)==tuple):
        kind=d.category(key,order)
        if kind not in ('root','balanced','bend'):continue
        ax,m,n=key
        p,l=(ax+2,n) if m==15 else (ax,m)
        if kind=='root':
            D=d.root(lowmap(V[l],g.legs(l).index(p^2)))
            u=d.balance(sec,H,order,p,D)
            out[key]=sqrt(u*u+6.e-9)+6.1*MASS
        elif kind=='balanced':
            D=gate(V[l],l,p^2)
            out[key]=d.balance(sec,H,order,p,D)+6.1*MASS
        else:
            D=gate(V[l],l,p^2)
            bends[key]=bent(sec,H,order,p,D)
        g.note('gate',t,s,key,kind,out.get(key,'Gram'))
    assert len(out)==13 and len(bends)==4
    return out,bends

def finish_bends(records):
    assert set(records)==set(SIG)
    keys=set(records[1])
    assert keys==set(records[-1]) and len(keys)==4
    values={}
    for key in keys:
        Y,Z=(records[s][key] for s in SIG)
        assert Y.keys()==Z.keys()
        u=max(c.op(Y[x]+Z[x]) for x in Y)
        values[key]=sqrt(u+1.2e-8)+6.1*MASS
    return values
