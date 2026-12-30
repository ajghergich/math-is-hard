"""Small integer controls for the transpose and batch identities."""
from itertools import product
from fractions import Fraction as Q
import numpy as np
import fused,readfused
from fused import fast

def tensors(mark=0):
    labels=range(-1,2)
    def sym(A):
        out={}
        for key,v in A.items():
            other=tuple(-j for j in key)
            out[key]=v+A[other][(slice(None,None,-1),)*v.ndim]
        return out
    def base(shape,seed):
        t=np.arange(int(np.prod(shape))).reshape(shape)
        return (t*7+(t*t+seed*3)%23+seed)%7-3
    def side(seed,sg):
        raw={}
        for e,a,q in product(labels,repeat=3):
            if e+a+sg*q:continue
            raw[e,a,q]=base((2,2,5+4*abs(q)),seed+7*e+5*a+3*q)
        symm=sym(raw)
        return {q:{(e,a):v for (e,a,r),v in symm.items() if r==q} for q in labels}
    W={k:base((2,)*4,mark+sum(t*a for t,a in zip(k,(11,7,5,3)))) for k in product(labels,repeat=4) if sum(k)==0}
    return [side(t+mark,s) for t,s in enumerate((1,-1,1,-1))],sym(W)

def half(P,R):
    result={}
    for q,L in P.items():
        for (e,a),A in L.items():
            for (d,t),B in R[q].items():
                assert (e,a,t,d) not in result
                result[e,a,t,d]=np.einsum('eav,dtv->eatd',A,B)
    return result

def direct(X,Y,H):
    totals={}
    for (e,a,t,d),A in X.items():
        for (l,j,k,m),B in Y.items():
            if l!=-d or m!=-e:continue
            q=-e-a
            r=d-j
            z=int(np.einsum('eatd,djke,atjk->',A,B,H[a,t,j,k]))
            totals[q,r]=totals.get((q,r),0)+z
    return totals

def spoke(U,V,J,dims):
    assert dims in [(0,3),(1,2)] and J is None
    pairs={}
    for (e,a),A in U.items():
        for (d,b),B in V.items():
            if e+d:continue
            T=np.einsum('eai,ebj->ijab',A,B).reshape(-1,2,2)
            assert (a,b) not in pairs
            pairs[a,b]=T
    return pairs

def packed(factors,H,active):
    L,R,N,M=factors
    def allcols(T):return {q:next(iter(v.values())).shape[2] for q,v in T.items()}
    stats=[0]*6
    value=0
    for p,w,F,G in fused.fused(spoke,None,L,R,N,M,allcols(L),allcols(N),active,stats):
        for (a,k),A in F.items():
            for (t,j),B in G.items():
                assert a+k==-p and t+j==p
                value+=int(np.einsum('rak,rtj,atjk->',A,B,H[a,t,j,k]))*w
    assert stats[4]>0 and stats[5]>0
    return value

def pay(X,U):
    norm=np.linalg.norm
    return ({k:(norm(A),norm(A-U[k]),norm(U[k])) for k,A in X.items()},0,0)

def orientation():
    for i in range(4):
        T,H=tensors(i)
        L,R,N,M=T
        X,Y=half(L,R),half(N,M)
        reference=direct(X,Y,H)
        assert all(reference[q,r]==reference[-q,-r] for q,r in reference)
        ref=sum(reference.values())
        assert ref and reference[0,0]
        active={k:2 if k!=(0,0) else 1 for k in reference if k>=(0,0)}
        assert packed(T,H,active)==ref
        assert ref!=2*sum(reference[k] for k in active)
        wrong=dict(active)
        del wrong[0,0]
        assert packed(T,H,wrong)!=ref
        # Force unrelated numerical losses on opposite orientations.
        T0=[{q:{k:v[...,:v.shape[-1]-(2 if q==(-1 if n<2 else 1) else 0)] for k,v in t.items()}
             for q,t in side.items()} for n,side in enumerate(T)]
        U,V=half(*T0[:2]),half(*T0[2:])
        caps=fast.LocalCaps.__new__(fast.LocalCaps)
        caps.qmax=1
        Z=np.zeros((3,)*4)
        for k,v in H.items():Z[tuple(1-j for j in k)]=np.linalg.norm(v)
        caps.f={None:Z}
        params=(caps,(0,1,2,3),None,pay(X,U),pay(Y,V))
        pairs=fused.charge_prices(*params,200.)
        for q,r in pairs:
            assert abs(reference[q,r])<=pairs[q,r][0]
        cost,which=fused.estimate(*params,0.,0.,0.,0.,200.)
        val=packed(T0,H,which)
        assert abs(val-ref)<=cost
        if i==0:
            assert val!=ref
            print('integer target',ref,'asymmetric retained',val,'fee',cost)
    print('PASS signed transposition, neutral singleton orbit, missing and double neutral rejected')

def packets():
    f=np.arange(6).reshape(1,2,3)
    g=np.arange(8).reshape(1,4,2)
    p,w,left,right=fused.combine([(2,2,{(1,1):f},{(-1,-1):g}),
                                   (2,2,{(0,2):f},{(0,-2):g})])
    assert w==p==2 and left[1,1][1].sum()==right[0,-2][0].sum()==0
    assert np.array_equal(left[1,1][0],f[0]) and np.array_equal(right[0,-2][1],g[0])
    def reject(fn):
        try:fn()
        except AssertionError:return
        raise RuntimeError('broken control accepted')
    reject(lambda:fused.combine([(0,1,{0:f},{0:g})]*65))
    reject(lambda:fused.combine([(0,1,{0:f},{0:g}),(1,1,{0:f},{0:g})]))
    reject(lambda:fused.representatives({(1,-2):(3.,4.)}))
    fee,choice=fused.representatives({(1,2):(10.,11.),(-1,-2):(12.,14.),(0,0):(7.,1.)})
    assert choice=={(0,0):1} and fee==21
    print('PASS ragged packets, group and multiplicity limits, missing partner, charged omission')

def arithmetic():
    m=116
    rho=lambda n:Q(n+4,2**51)
    assert 2*147*((1+rho(64*m*m))*(1+rho(m))**100*(1+rho(18*9**2*9*5))-1)<Q(1,10**6)
    assert 18*9**2*9*16*64*m**3*100<2**60
    for label in ('a12','j15','f17','g20'):
        z=readfused.context(label,False,None)[0]
        s=fused.source(z['frozen'])
        assert s.count('weight*apply0(')==2 and '1.01e-6*m0*m1+3e-17' in s
        assert '2*fee' in s and s.count('guard_test(')==6
        print('compiled and checked',label,z['kernel'])
if __name__=='__main__':orientation();packets();arithmetic()
