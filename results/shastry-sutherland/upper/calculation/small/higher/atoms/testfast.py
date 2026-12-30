"""Check exact coverage and the cost of an omitted block on small inputs."""
import fast,readfast,readall
from fractions import Fraction as Q
import itertools
import numpy as np

def rectangles():
    trials=0
    for n,m in itertools.product((1,2,7,8,9,12,18,24),repeat=2):
        for x,y in itertools.product({0,1,n//2,n-1,n},{0,1,m//2,m-1,m}):
            got=np.zeros((n,m),int)
            for i,j,k,l in fast.rectangles(n,m,x,y):
                assert 1<=j-i<=8 and 1<=l-k<=8
                got[i:j,k:l]+=1
            assert np.array_equal(got,(np.arange(n)[:,None]>=n-x)|(np.arange(m)>=m-y))
            assert got.sum()==n*m-(n-x)*(m-y)
            trials+=1
    print('PASS rectangle coverage',trials)

def omission():
    def factor(a,n,t):
        return ((np.arange(a*2*n).reshape(a,2,n)+t)%5-2)*(1+np.arange(n)//3)
    n,m=19,13
    A=factor(3,n,1)
    B=factor(4,n,3)
    C=factor(4,m,4)
    D=factor(3,m,2)
    H=(np.arange(16)%7-3).reshape((2,)*4)
    def raw(A,B,C,D):
        return int(np.einsum('aik,bjk,blr,amr,ijlm->',A,B,C,D,H,optimize=True))
    full=raw(A,B,C,D)
    def table(L,R):
        n=L.shape[-1]
        vals=fast.tails(L.reshape(-1,n),R.reshape(-1,n),lambda x,y:np.sum(x*y))
        for i in range(n+1):
            Z=L.reshape(-1,n)[:,:n-i]@R.reshape(-1,n)[:,:n-i].T
            assert int(np.sum(Z*Z))==vals[i]
        return fast.curve({2:vals})
    left=table(A,B);right=table(C,D)
    f=float(np.linalg.norm(H))+1e-6
    err=f*left[1][0][0]*right[1][0][0]*.2
    x,y,total,dropped,fee=fast.plan(left,right,f,err)
    assert 0<dropped<total and fee<=err*.20
    def boxed(t):return {2:{(0,0):t}}
    val=sum(raw(a[0,0],b[0,0],c[0,0],d[0,0]) for q,a,b,c,d in
            fast.jobs(*map(boxed,(A,B,C,D)),x,y))
    i=n-x[2]
    j=m-y[2]
    exact=raw(A[...,:i],B[...,:i],C[...,:j],D[...,:j])
    assert full==val+exact and 0<abs(exact)<fee
    assert full!=val and abs(full-val)>0
    try:fast.bound(left,{2:n+1})
    except AssertionError:pass
    else:raise AssertionError('accepted illegal retained count')
    print('PASS',total,'products, omitted',dropped,'change',exact,
          'rounded allowance',fee,'zero allowance and illegal count rejected')

def rates():
    m=116
    rho=lambda n:Q(n+4,2**51)
    # Each of two disjoint rectangles uses at most 3 x 3 tiles.
    assert 147*((1+rho(8*8*m*m))*(1+rho(m))**100*(1+rho(18*9**2*9*5))-1)<Q(1,10**7)
    assert 18*9**2*9*16*8*8*m**3*100<2**60
    assert 4*Q(10)**-55<Q(10)**-17
    for name in ('a12','j15','f17','g20'):
        print('checked metadata',name,readfast.context(name,False,None)[0]['kernel'])
if __name__=='__main__':rectangles();omission();rates()
