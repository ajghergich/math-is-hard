"""Use exact integer arithmetic to check the dyadic coefficients and saved centers."""
from pathlib import Path
from itertools import product
from math import isqrt, isfinite
from collections import Counter
import argparse
import hashlib
import json
import numpy as np

if not __debug__:raise RuntimeError('Enable assertions')
O=Path(__file__).resolve().parent.parent
D=1<<160

def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def rejected(call):
    try:call()
    except AssertionError:return
    raise AssertionError('accepted invalid data')
def sparse_dot(a,b):
    return sum(w*b.get(i,0) for i,w in a.items())
def column(x,y,a,b,j,m,start):
    v={}
    for u in range(2*a+1):
        t=a+b-u-m
        if not 0<=t<=2*b:continue
        i,k=start[x]+u,start[y]+2*b-t
        w=1
        if a==b==1:
            if j==0:w=(-1)**u
            if j==1:w=(1 if u<t else -1 if u>t else 0)
            if j==2 and u==t==1:w=2
        if w:v[i,k]=w*(-1)**t
    return v
def build(js):
    start=[]
    info=[]
    for a in js:
        start.append(len(info))
        info.extend((u,2*a) for u in range(2*a+1))
    q=len(info)**2
    cols={}
    pairs={}
    blocks=[]
    for j in range(3):
        pairs[j]=[(x,y) for x,y in product(range(len(js)),repeat=2) if abs(js[x]-js[y])<=j<=js[x]+js[y]]
        for m in range(-j,j+1):
            for x,y in pairs[j]:
                V=column(x,y,js[x],js[y],j,m,start)
                assert V and all(info[i][1]//2-info[i][0]-info[k][1]//2+info[k][0]==m for i,k in V)
                cols[j,m,x,y]=V
                blocks.append(V)
    assert len(blocks)==q
    for i,v in enumerate(blocks):
        assert not any(sparse_dot(v,w) for w in blocks[:i])
    for (j,m,x,y),v in cols.items():
        s=(-1)**(js[x]+js[y]-m)
        assert {(k,i):s*w for (i,k),w in v.items()}==cols[j,-m,y,x]
        z=Counter()
        for (i,k),w in v.items():
            if info[i][0]>0:z[i-1,k]+=w
            if info[k][0]<info[k][1]:z[i,k+1]-=w
        z={i:w for i,w in z.items() if w}
        if m==j:assert not z
        else:
            u=cols[j,m+1,x,y]
            a,b,h=sparse_dot(v,v),sparse_dot(u,u),sparse_dot(z,u)
            assert h>0 and {i:b*w for i,w in z.items()}=={i:h*w for i,w in u.items()}
            assert 2*h*h==(j-m)*(j+m+1)*a*b
    return cols,pairs

def parts(A):
    assert A.dtype==np.float64 and all(isfinite(float(v)) for v in A.flat)
    data=[[float(v).as_integer_ratio() for v in row] for row in A]
    k=max(y for row in data for x,y in row)
    return [[x*(k//y) for x,y in row] for row in data],k
def exact(a,b):
    q,r=divmod(a,b)
    assert r==0
    return q
def positive(H):
    prev=1
    while H:
        d=H[0][0]
        assert d>0
        H=[[exact(d*x-row[0]*y,prev) for x,y in zip(row[1:],H[0][1:])] for row in H[1:]]
        prev=d
def inverse_transpose(X,k):
    n=len(X)
    M=[row+[int(i==j) for j in range(n)] for i,row in enumerate(X)]
    prev=1
    for p in range(n):
        candidates=[i for i in range(p,n) if M[i][p]]
        assert candidates
        u=candidates[0]
        M[u],M[p]=M[p],M[u]
        d=M[p][p]
        for i,row in enumerate(M):
            if p!=i:
                M[i]=[exact(d*x-row[p]*y,prev) for x,y in zip(row,M[p])]
        prev=d
    Y=[row[n:] for row in M]
    for i,j in product(range(n),repeat=2):
        assert sum(Y[i][a]*X[a][j] for a in range(n))==d*int(i==j)
    return [[D*k*Y[j][i]//d for j in range(n)] for i in range(n)]
def checked(X,k,t,sign,perm):
    n=len(X)
    for i,j in product(range(n),repeat=2):
        assert X[i][j]==sign[i]*sign[j]*X[perm[i]][perm[j]]
    G=[[sum(X[a][i]*X[a][j] for a in range(n)) for j in range(n)] for i in range(n)]
    positive([[int(i==j)*(k*t)**2-10000*G[i][j] for j in range(n)] for i in range(n)])
    positive([[t*t*G[i][j]-int(i==j)*(100*k)**2 for j in range(n)] for i in range(n)])
    return [[D*a//k for a in row] for row in X],inverse_transpose(X,k)
def distance(M,E,i,A):
    B,k=parts(A)
    h=sum((abs(k*x-D*D*y)+k*z)**2 for r,s,t in zip(M[i],E[i],B) for x,z,y in zip(r,s,t))
    den=D*D*k
    assert h*10**20<den*den
    return 1+isqrt(h*10**36//(den*den))
def run(root):
    if root==O:
        js='011100'
        meta={'coeff_sha256':'ed5727ba52e2c754f930bfa99078c4b4d706f47d0bb65c8c5e8c9da6a12d929c',
              'gauge_sha256':'423e6e6331d494edc0da7455d1199dbd2faf2b1f229c99202e2b2a28cf7a926c'}
    else:
        meta=json.loads((root/'manifest.json').read_text())
        js=meta['js']
    assert js in ('011100','011101')
    t=205 if js=='011100' else 210
    js=tuple(map(int,js))
    d=sum(2*j+1 for j in js)
    q=d*d
    assert digest(root/'coeff.npz')==meta['coeff_sha256']
    assert digest(root/'W.npy')==meta['gauge_sha256']
    print('inputs',meta['coeff_sha256'],meta['gauge_sha256'])
    C,P=build(js)
    print('integer angular basis',q,'multiplicities',[len(P[j]) for j in range(3)])
    M,E=[[[[0]*q for _ in range(q)] for _ in range(4)] for _ in range(2)]
    with np.load(root/'coeff.npz',allow_pickle=False) as coeff:
        assert sorted(coeff.files)==['c0','c1','c2']
        for j in range(3):
            pairs=P[j]
            n=len(pairs)
            sign=[(-1)**(js[x]+js[y]) for x,y in pairs]
            perm=[pairs.index((y,x)) for x,y in pairs]
            A=coeff['c%d'%j]
            assert A.shape==(2,n,n)
            for axis in (0,1):
                X,k=parts(A[axis])
                x,y=checked(X,k,t,sign,perm)
                for z,L in ((axis,x),(axis+2,y)):
                    for m in range(-j,j+1):
                        vs=[C[j,m,u,v] for u,v in pairs]
                        for a,V in enumerate(vs):
                            for b,U in enumerate(vs):
                                coeff0=L[a][b]
                                h=isqrt(D*D//(sparse_dot(V,V)*sparse_dot(U,U)))
                                for ((i,f),w),((r,g),v) in product(V.items(),U.items()):
                                    ii=i*d+f
                                    rr=r*d+g
                                    M[z][ii][rr]+=w*v*h*coeff0
                                    E[z][ii][rr]+=abs(w*v)*(abs(coeff0)+h+1)
    W=np.load(root/'W.npy',allow_pickle=False)
    assert W.shape==(4,q,q)
    u=[distance(M,E,i,w) for i,w in enumerate(W)]
    print('strict center radii in units 1e-18',u,'strict operator norm',t,'/ 100')
    bad=W[0].copy()
    bad[0,0]+=2.**-28
    rejected(lambda:distance(M,E,0,bad))
    rejected(lambda:checked([[2,0],[0,0]],2,t,[1,1],[0,1]))
    rejected(lambda:checked([[2,0],[0,3]],2,t,[1,1],[1,0]))
    assert inverse_transpose([[0,1],[2,1]],1)==[[-D//2,D],[D//2,0]]
    print('PASS exact reciprocal gauge, rejected changed center, singular block and broken exchange symmetry')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('folder',nargs='?',type=Path,default=O)
    run(p.parse_args().folder.resolve())
