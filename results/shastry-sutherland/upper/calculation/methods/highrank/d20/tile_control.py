"""Check every row of the tiled endpoint helper against a dense dyadic control."""
from pathlib import Path
from types import SimpleNamespace
from math import prod
from itertools import product
from tiling import generate,ROOT
import numpy as np
if not __debug__:raise RuntimeError('enable assertions')
generate()
d=4
q=d*d
s=(ROOT/'pairwise.py').read_text()
s=s[s.index('def spins('):s.index('def stage(')]
assert s.count('39000000')==2
s=s.replace('39000000','256')
ctx=dict(DIM=d,QMAX=2,np=np,prod=prod,product=product)
exec(compile(s,'small tiled kernel','exec'),ctx)
rng=np.random.default_rng(1999)
m=np.array([0,1,0,-1])
charge=np.subtract.outer(m,m).ravel()
idx={i:np.flatnonzero(charge==i) for i in range(-2,3)}
def draw(shape):return rng.integers(-2,3,size=shape).astype(float)
W=draw((4,q,q))*0.25*(charge[:,None]==charge)
K=draw((16,d**4))
e=(np.eye(d)*.5).ravel()
P=np.eye(q)-np.outer(e,e)
u=draw((4,q))*(charge==0)
z=draw((4,2,q))*(charge==0)
v=SimpleNamespace(K=K,alpha=.25,e=e,iu=u,iz=z,mag=m,sign=(1,1,-1,-1),idx=idx,W=W,
                  contact=lambda j:((0,1,1),(1,0,1)))
ix=ctx['grouped_indices'](v)
kets={-2:draw(K.shape),0:draw(K.shape),1:draw(K.shape)}
def dense(ket,j):
    A=.25*(K.T@ket).reshape((d,)*8).transpose(0,4,1,5,2,6,3,7).reshape((q,)*4)
    for k in range(4):
        if j!=k:A=np.moveaxis(np.tensordot(W[k]@P,A,axes=(1,k)),0,k)
    return np.moveaxis(A,j,-1)
counts=[0,0]
for j in range(4):
    G=dense(K,j)
    p=G@e[:,None]
    O=G@P
    expected={-1:O,-2:dense(kets[-2],j)@P,-3:p,-4:O@u[j^2,:,None]}
    for a in range(2):expected[a]=dense(kets[a],j)-p*z[j,a]
    for profile in product(idx,repeat=4):
        if sum(profile):continue
        L=[ix[h*sg][0] for h,sg in zip(profile,v.sign)]
        labels=[i for i in range(4) if i!=j]
        order=sorted(labels,key=lambda i:-len(L[i]))
        perm=tuple(labels.index(i) for i in order)+(3,)
        rows=list(ctx['four_columns'](v,j,ix,profile,kets))
        counts[len(rows)>1]+=1
        for t,Y in rows:assert np.array_equal(t,L[j])
        keys=sorted(a for a in expected if a not in (-3,-4) or not profile[j])
        assert all(sorted(Y)==keys for _,Y in rows)
        for a in keys:
            flat=np.vstack([Y[a] for _,Y in rows])
            col=L[j] if a not in (-3,-4) else [0]
            want=expected[a].transpose(perm)[np.ix_(*(L[i] for i in order),col)].reshape(-1,len(col))
            assert np.array_equal(flat,want),(j,profile,a,np.max(abs(flat-want)))
    assert not np.array_equal(O,-O)
assert min(counts)>0
print('PASS exact dyadics, all four seams, one and multiple tiles',counts)
