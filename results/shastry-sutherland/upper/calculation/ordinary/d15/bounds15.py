"""Use the guarded Rayleigh checks at side orders up to 5136."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'d14'))
import bounds14
import spin14
from bounds14 import *
sys.path.pop(0)
assert sha(Path(bounds14.__file__))=='3931c917f8578e8b343bcd0b549d4ac9de72c28aafc506439f243958b8d2e0aa'
assert sha(Path(spin14.__file__))=='7a9c5b9278c181d26f6d481ce6aa5c79702afc17a4533286ce0db5da7438689e'

def schur(X,U,f,f4,t):
    n,k=U.shape
    assert X.shape==(n,n) and n<=5136 and k<=1024
    assert norm(U)<33 and norm(U.T@U-np.eye(k))<1.e-10
    assert 0<t<1.1 and 0<f<1.001
    eps=1.e-8
    A=X@U
    G=A.T@A
    J=X.T@A-U@G
    tail=max(0.,f-norm(A)**2/(1+eps))+1.e-7
    if f4 is not None:
        tail=min(tail,sqrt(max(0.,f4-norm(G)**2/(1+eps)**2)+2.e-8))
    v=2.e-8
    gap=t-v-tail
    if gap<1.e-6 or norm(J)**2>60*gap:return False
    H=((1-eps)*t-v)*np.eye(k)-G-(J.T@J)/gap
    try:L=np.linalg.cholesky(H)
    except np.linalg.LinAlgError:return False
    return norm(L)<35 and norm(H-L@L.T)<1.e-9

def big(X):
    n=len(X)
    assert X.shape==(n,n) and 0<n<=5136
    f=norm(X)
    assert 0<f<16.
    scale=2.**(-frexp(f)[1])
    assert 2.**-20<=scale<=2.**40
    X*=scale
    f=norm(X)**2
    f4=None
    for k in (16,48,128,320,768,1024):
        k=min(n,k)
        U=np.random.default_rng(834).normal(size=(n,k))
        for it in range(6):
            U=np.linalg.qr(X.T@(X@U),mode='reduced')[0]
            if it not in (1,3,5):continue
            A=X@U
            t=float(np.linalg.eigvalsh(A.T@A)[-1])*1.0001+7.e-8
            if f-norm(A)**2>t-1.e-6:
                if k<=16:break
                if f4 is None:f4=fourth(X)
            if schur(X,U,f,f4,t):return sqrt(t)/scale+1.e-11
            if it>=3 and f4 is not None and f4-norm(A.T@A)**2>t*t:break
        if k==n:break
    raise ArithmeticError(('operator test undecided',n,f,k,t,f4))

