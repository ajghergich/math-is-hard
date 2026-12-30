"""Make and check a spin-invariant reciprocal gauge for the frozen K12 state."""
import sys, json, hashlib, resource
from pathlib import Path
from fractions import Fraction as Q
from itertools import product
from time import monotonic
from math import comb, sqrt
import numpy as np

if not __debug__:raise RuntimeError('Enable assertions')
HERE=Path(__file__).resolve().parent
R=HERE.parent
A=R/'allow/first-k12'
RAW=R/'lead/k12-W.npy'
NATIVE=R/'methods/k12-native.npz'
SOURCE='a9dff0c7210e1b044686d2364b6091904f40e0198b8db43d7cc9b2d0f2458f5e'
STATE='991eca0684aed0988361145425dbf69f6a9afae6f5f729f17a77a6bfc1bd35c4'
RAW_HASH='df4c5b666455dc83a32189e90295cfe37d04c173b12e3431759713ba45c2783d'
JS=(0,1,1,1,0,0)
D=12
q=D*D
B=np.array([comb(2*j,k) for j in JS for k in range(2*j+1)])
WEIGHT=np.array([j-k for j in JS for k in range(2*j+1)])
M=np.subtract.outer(WEIGHT,WEIGHT).ravel()
MASKS=tuple(m for m in range(16) if bin(m).count('1')>=2)
ORD=((0,1,2,3),(0,3,2,1))
ALPHA=Q(16777215,16777216)
G=Q(13563,20000)
START=monotonic()
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def note(*a):print('time %.3f'%(monotonic()-START),'rss',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,*a,flush=True)
def norm(x):return float(np.linalg.norm(x))
def legs(m):return tuple(j for j in range(4) if m>>j&1)
def basis():
    # Give unnormalized integer columns. Normalize each to length one.
    starts=np.cumsum([0]+[2*j+1 for j in JS[:-1]]).tolist()
    columns={(j,m):[] for j in range(3) for m in range(-j,j+1)}
    for x,y in product(range(len(JS)),repeat=2):
        a,b=JS[x],JS[y]
        for j in range(abs(a-b),a+b+1):
            for m in range(-j,j+1):
                vals=[(u,v) for u,v in product(range(2*a+1),range(2*b+1)) if a+b-u-v==m]
                if len(vals)==1:co=[1]
                elif j==0:co=[1,-1,1]
                elif j==1:co=[1,-1] if len(vals)==2 else [1,0,-1]
                else:co=[1,1] if len(vals)==2 else [1,2,1]
                assert len(co)==len(vals)
                z=np.zeros((D,D),np.int64)
                for (u,v),w in zip(vals,co):
                    z[starts[x]+u,starts[y]+2*b-v]=(-1)**v*w
                columns[j,m].append(z.ravel())
    C={k:np.array(v).T for k,v in columns.items()}
    J=np.zeros((D,D),np.int64)
    for j,o in zip(JS,starts):
        if j:J[o,o+1]=J[o+1,o+2]=1
    I=np.eye(D,dtype=np.int64)
    H=np.kron(J,I)-np.kron(I,J.T)
    X=np.column_stack(list(C.values()))
    assert X.shape==(q,q) and np.max(abs(X))<=2
    assert np.array_equal(X.T@X,np.diag((X*X).sum(axis=0)))
    O={}
    tr=np.arange(q).reshape(D,D).T.ravel()
    for (j,m),V in C.items():
        assert not np.any(V[M!=m])
        s=(V*V).sum(axis=0)
        assert min(s)>0 and max(s)<=6
        if m==j:assert not (H@V).any()
        else:
            Y=C[j,m+1]
            t=(Y*Y).sum(axis=0)
            Z=H@V
            h=(Y*Z).sum(axis=0)
            assert min(h)>0 and np.array_equal(t*Z,h*Y)
            assert np.array_equal(2*h*h,(j-m)*(j+m+1)*s*t)
        U=C[j,-m]
        Z=U.T@V[tr]
        assert np.array_equal(np.abs(Z).sum(axis=0),s)
        P=np.sign(Z)
        assert np.array_equal(U@P,V[tr]) and np.array_equal(P@P.T,np.eye(len(P),dtype=np.int64))
        O[j,m]=V/np.sqrt(s)
    assert tuple(O[j,0].shape[1] for j in range(3))==(18,27,9)
    return O

def raw():
    assert sha(RAW)==RAW_HASH
    W=np.load(RAW,allow_pickle=False)
    assert W.shape==(4,q,q) and W.dtype==np.float64 and np.isfinite(W).all()
    return W

def trans(C,j,m):
    tr=np.arange(q).reshape(D,D).T.ravel()
    return np.rint(C[j,-m].T@C[j,m][tr]).astype(np.int64)

def make_coeff(W):
    C=basis()
    out=[]
    for j in range(3):
        a=sum(C[j,m].T@W[:2]@C[j,m] for m in range(-j,j+1))/(2*j+1)
        P=trans(C,j,0)
        out.append((a+P@a@P.T)*.5)
    return out

def checked(coeff):
    # The exact positive-direction factors use inverse transposes on each multiplet.
    assert len(coeff)==3
    C=basis()
    W=np.zeros((4,q,q))
    for j,n in enumerate((18,27,9)):
        x=coeff[j]
        assert x.dtype==np.float64 and x.shape==(2,n,n) and np.isfinite(x).all()
        for m in range(-j,j+1):
            P=trans(C,j,m)
            assert np.array_equal(P@x@P.T,x)
        y=np.linalg.inv(x).swapaxes(1,2)
        for a,b in zip(x,y):
            assert norm(a)<8 and norm(b)<8 and norm(a.T@b-np.eye(n))<1.e-13
        z=np.concatenate((x,y))
        for m in range(-j,j+1):W+=C[j,m]@z@C[j,m].T
    assert np.isfinite(W).all() and not np.any(W[:,M[:,None]!=M[None,:]])
    assert norm(W[:2].transpose(0,2,1)@W[2:]-np.eye(q))<1.e-12
    for X in W:
        assert norm(X)<16
        L=np.linalg.cholesky(4.2*np.eye(q)-X.T@X)
        assert norm(L)<25 and norm(4.2*np.eye(q)-X.T@X-L@L.T)<1.e-10
    return W

def freeze():
    U=raw()
    c=make_coeff(U)
    W=checked(c)
    for j in range(4):
        note('gauge',j,'F drift',norm(U[j]-W[j]),'norm',norm(W[j]),'max singular',np.linalg.svd(W[j],compute_uv=False)[0])
    with (HERE/'coeff.npz').open('xb') as f:np.savez(f,**{'c%d'%j:x for j,x in enumerate(c)})
    with (HERE/'W.npy').open('xb') as f:np.save(f,W)
    note('gauge coefficient hash',sha(HERE/'coeff.npz'),'centers hash',sha(HERE/'W.npy'))
    return W
def load():
    assert sha(HERE/'coeff.npz')=='ed5727ba52e2c754f930bfa99078c4b4d706f47d0bb65c8c5e8c9da6a12d929c'
    assert sha(HERE/'W.npy')=='423e6e6331d494edc0da7455d1199dbd2faf2b1f229c99202e2b2a28cf7a926c'
    with np.load(HERE/'coeff.npz',allow_pickle=False) as f:
        assert sorted(f.files)==['c0','c1','c2']
        return checked([f['c%d'%i] for i in range(3)])
def state():
    sys.path.insert(0,str(R/'lead'))
    import exact_state as t
    assert sha(Path(t.__file__))=='e3b4b0c72fbbbcd1292bce0fd2022e8dc2723289ede5255a65a4685c5559729b'
    assert sha(t.SRC/'SHA256SUMS')=='671d4ee164a8329eadb7619f29e602b35a984ed3e481ea8fee966050e92c3cf9'
    t.check_inputs()
    assert sha(A/'input.npy')==SOURCE and sha(A/'state.json')=='8af94aa2af10a7a3816789c99dd09c9b797436d8f60a2e3c585c355108f2ae01'
    ck=json.loads((A/'state.json').read_text())
    assert Q(ck['a'])==ALPHA and Q(ck['g'])==G and ck['state_sha256']==STATE
    Z,s,ss,e,_,src=t.raw(A/'input.npy',JS,ck)
    assert t.T.BITS==59 and Z.shape==(16,D,D,D,D) and Z.dtype==np.int64
    assert src==SOURCE and t.log_context.state_id(Z,s,ALPHA)==STATE
    assert ALPHA*G*e==Q(ck['onsite_exact'])
    _,_,_,rs=t.gram(Z,JS,ss,ALPHA,s,False)
    tau=1-ALPHA*ss
    dist=max(sum((r[i][j]/tau-int(i==j)*s[i]**2)**2/(s[i]*s[j]) for i,j in product(range(D),repeat=2)) for r in rs)
    assert 0<tau<Q(1,10**7) and dist<Q(1,10**6)
    note('state',STATE,'g',G,'tau',float(tau),'max repair distance squared',float(dist))
    return Z,np.array(s,float)

def openket(Z,s,m):
    K=Z.astype(float)*2.**-59
    for i in range(4):np.moveaxis(K,i+1,-1)[:]*=np.sqrt(B/s if m>>i&1 else B)
    return K

def move(X,W,i):
    z=np.moveaxis(X,i,0)
    return np.moveaxis((W@z.reshape(z.shape[0],-1)).reshape((len(W),)+z.shape[1:]),0,i)
def low(Z,s,W):
    K=openket(Z,s,15)
    note('ket norm all open',norm(K))
    Q0=np.eye(q)-np.outer(np.diag(s).ravel(),np.diag(s).ravel())
    U=W@Q0
    out={}
    for m in MASKS[:-1]:
        L=legs(m)
        n=len(L)
        x=openket(Z,s,m).transpose([i+1 for i in L]+[0]+[i+1 for i in range(4) if i not in L]).reshape(D**n,-1)
        Y=(float(ALPHA)*(x@x.T)).reshape((D,)*(2*n)).transpose([k for i in range(n) for k in (i,n+i)]).reshape((q,)*n)
        for i,j in enumerate(L):Y=move(Y,U[j],i)
        out[m]=Y
    return out
def lowcaps(X):
    u=np.full((2,16),np.nan)
    for a,order in enumerate(ORD):
        for m,T in X.items():
            L=legs(m)
            n=sum(i in order[:2] for i in L)
            z=T.transpose([L.index(i) for i in order if i in L]).reshape(q**n,-1)
            if len(z)>z.shape[1]:z=z.T
            u[a,m]=sqrt(np.linalg.eigvalsh(z@z.T)[-1])
    return u
def control():
    W=freeze()
    Z,s=state()
    X=low(Z,s,W)
    vals=lowcaps(X)
    with np.load(NATIVE) as f:
        assert str(f['js'])=='011100' and str(f['input_sha256'])==SOURCE and str(f['gauge_sha256'])==RAW_HASH
        old=f['one']
    note('max center frob',max(map(norm,X.values())))
    for m in MASKS[:-1]:note('site',m,vals[:,m],'ratio to native',vals[:,m]/old[:,m])
    note('worst site ratio',np.nanmax(vals/old))
    assert np.nanmax(vals/old)<1.01
    bad=make_coeff(raw())
    bad[0][0,0,0]*=12
    try:checked(bad)
    except (AssertionError,np.linalg.LinAlgError):note('rejected inflated scalar block')
    else:raise AssertionError('bad gauge accepted')
    note('gauge control PASS')
if __name__=='__main__':control()
