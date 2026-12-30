"""Rayleigh quotient checks for the 011101 operator tests."""
from spin14 import *
from math import ceil,frexp
MASS=4.e-7
def valid(axis,m,n):return m in MASKS and n in MASKS and (m&(4<<axis)) and (n&(1<<axis))
def wrong(f):
    try:f()
    except (AssertionError,np.linalg.LinAlgError):return
    raise AssertionError('accepted a deliberately broken input')
def op(A):
    assert A.ndim==2 and 0<len(A)<=196 and len(A)==A.shape[1]
    t=float(np.linalg.eigvalsh(A)[-1])+2.e-12
    small_test(A,t)
    return t+3.e-10
def small_test(A,t):
    assert 0<t<10 and norm(A)<10
    V=t*np.eye(len(A))-A
    L=np.linalg.cholesky(V)
    assert norm(L)<25 and norm(V-L@L.T)<1.e-10
def small(A):
    if A.shape[0]>A.shape[1]:A=A.T
    assert len(A)<=q and A.shape[1]<=q*q
    return sqrt(op(A@A.T)+4.e-10)+1.01*MASS
def arrange(T,m,side,p=None):
    L=legs(m)
    a=[i for i in L if i in side and i!=p]
    b=[i for i in L if i not in side and i!=p]
    v=[] if p is None else [p]
    return T.transpose([L.index(i) for i in v+a+b]).reshape((q,)*len(v)+(q**len(a),q**len(b)))
def direct(A,B):
    # On one side the first tensor has no external wire.
    _,a,b=A.shape
    _,c,d=B.shape
    if a*c>b*d:return direct(A.transpose(0,2,1),B.transpose(0,2,1))
    if a>c:return direct(B,A)
    assert a==1 and b<=q*q and c*d<=q*q
    X=A.reshape(q,-1)
    Y=B.reshape(q,-1)
    C=X@X.T
    if c==1:v=abs(float(np.sum(C*(Y@Y.T))))
    elif d==1:
        r,U=np.linalg.eigh(C)
        S=U*np.sqrt(np.maximum(r,0))
        assert norm(S)<1.3 and norm(C-S@S.T)<1.e-10
        v=op(S.T@(Y@Y.T)@S)
    else:
        assert c==q
        Z=(C@Y).reshape(B.shape).transpose(1,0,2).reshape(q,-1)
        v=op(Z@B.transpose(1,0,2).reshape(q,-1).T)
    return sqrt(v+5.e-9)+4.4*MASS

def expected():
    keys={m for m in MASKS}
    keys.update((a,i,j) for a,i,j in product(range(2),MASKS,MASKS) if valid(a,i,j))
    assert len(keys)==109
    return keys

def loc(k):
    if isinstance(k,int):return 'one',(k,)
    a,i,j=k
    return ('horizontal','vertical')[a],(i,j)
def val(table,k,s): 
    name,ind=loc(k)
    return float(table[name][(s,)+ind])
def arrs():
    return {'one':np.full((2,16),np.nan),'horizontal':np.full((2,16,16),np.nan),'vertical':np.full((2,16,16),np.nan)}
def check_arrays(a,sw):
    for name,v in arrs().items():
        assert a[name].shape==v.shape and a[name].dtype==np.float64
        for k in expected():
            label,ix=loc(k)
            if name==label:
                for s in sw:v[(s,)+ix]=1
        assert np.array_equal(np.isnan(v),np.isnan(a[name]))
        m=a[name][~np.isnan(v)]
        assert min(m)>.0001 and max(m)<1
def check_claim(a,b,sw):
    check_arrays(a,sw)
    check_arrays(b,sw)
    for s in sw:
        for k in sorted(expected(),key=str):
            assert val(b,k,s)>=val(a,k,s),('understated price',s,k,val(b,k,s),val(a,k,s))
def to_integer(a):
    d={}
    for name in arrs():
        T=np.zeros(a[name].shape,dtype=np.int64)
        for ix in np.ndindex(T.shape):
            x=float(a[name][ix])
            if np.isfinite(x):
                T[ix]=ceil(Q(x)*(1<<60))
                assert Q(int(T[ix]),1<<60)>=Q(x)>0
        d[name+'_i']=T
    return d
def fourth(X):
    total=0.
    for i in range(0,len(X),512):
        j=min(i+512,len(X))
        A=X[:,i:j].T@X[:,:j]
        total+=norm(A[:,i:])**2+2*norm(A[:,:i])**2
    return total

def schur(X,U,f,f4,t):
    n,k=U.shape
    assert X.shape==(n,n) and n<=4906 and k<=1024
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
    assert X.shape==(n,n) and 0<n<=4906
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

def save(tab,root,m,label):
    sw=[0,1]
    check_arrays(tab,sw)
    bad={k:x.copy() for k,x in tab.items()}
    bad['one'][0,5]*=.995
    wrong(lambda:check_claim(tab,bad,sw))
    bad['one'][0,5]=np.nan
    wrong(lambda:check_claim(tab,bad,sw))
    path=root/(label+'.npz')
    if not path.exists():
        with path.open('xb') as f:
            np.savez(f,**tab,**to_integer(tab),**m,checked_sweeps=np.array(sw))
    with np.load(path,allow_pickle=False) as z:
        for key,v in m.items():assert str(z[key])==v
        assert np.array_equal(z['checked_sweeps'],sw)
        check_claim(tab,z,sw)
        for k,y in to_integer(z).items():assert y.dtype==z[k].dtype and np.array_equal(y,z[k])
    note('verified',path.name,sha(path),'rejected missing and 0.5 percent reduced prices')
