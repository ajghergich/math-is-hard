"""Verify the magnetic indexing on two small integer arrays."""
import numpy as np
from itertools import permutations
from blocks import Blocks,legs,sign
from model import levels

def toy(js):
    dev=Blocks.__new__(Blocks)
    dev.m=np.array(levels(js)[0])
    d=dev.d=len(dev.m)
    dev.ar=range(-2*max(js),2*max(js)+1)
    dev.idx={q:np.flatnonzero(np.subtract.outer(dev.m,dev.m).ravel()==q) for q in dev.ar}
    dev.a=1.
    shape=(16,d,d,d,d)
    p,x,y,z,w=np.indices(shape)
    support=dev.m[x]+dev.m[y]-dev.m[z]-dev.m[w]==np.array([2-i.bit_count() for i in range(16)])[p]
    X=((p+2*x+4*y+3*z+w)%5-2)*support
    dev.K=X.reshape(16,-1).astype(float)
    return dev

def compare(dev,L,M,Z,bad=False):
    z=dev.d
    A=np.zeros((z*z,)*len(L))
    for key,X in M.items():
        ids=[dev.idx[sign[j]*q] for j,q in zip(L,key,strict=True)]
        assert X.shape==tuple(map(len,ids))
        A[np.ix_(*ids)]=X
    h=len(L)
    B=A.reshape((z,z)*h).transpose([*range(0,2*h,2),*range(1,2*h,2)]).reshape(z**h,z**h)
    assert Z.shape==B.shape and np.max(abs(Z))<2**48
    if bad:B[0,0]+=1
    assert np.array_equal(B,Z),'double-index placement'

def check(js):
    dev=toy(js)
    d=dev.d
    K=dev.K.reshape((16,)+(d,)*4)
    hits=0
    for n in (2,3):
        for L in permutations(range(4),n):
            X=K.transpose([0]+[i+1 for i in range(4) if i not in L]+[i+1 for i in L]).reshape(-1,d**n)
            Y=X*np.arange(len(X))[:,None]
            out=dev.raw(X,Y,L)
            Z=X.astype('int64').T@Y.astype('int64')
            compare(dev,L,out,Z)
            if not hits:
                try:compare(dev,L,out,Z,True)
                except AssertionError as ex:assert str(ex)=='double-index placement'
                else:raise ValueError('accepted changed entry')
            hits+=1
    for i in range(4):
        seq=[i+1]+[1+j for j in range(4) if j!=i]
        L=tuple(t-1 for t in seq[1:])
        D=np.diag(np.arange(16))
        P=np.arange(d*d).reshape(d,d)*(dev.m[:,None]==dev.m)
        A=K.transpose([0]+seq).astype('int64').reshape(16,d,-1)
        Z=np.einsum('pij,pkl,ik,p->jl',A,A,P,D.diagonal(),optimize=True)
        out=dev.single_input(seq,D,P.ravel()[dev.idx[0]])
        compare(dev,L,out,Z)
        hits+=1
    print('PASS',js,'integer double-index and one-wire checks',hits,'changed entry rejected')

if __name__=='__main__':
    check((0,1))
    check((0,2))
