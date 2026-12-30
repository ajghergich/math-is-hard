"""Check a four by four contact by positive Gram bounds on the two adjacent sites."""
from dense34 import *
from scipy.linalg import cholesky

def factor_check(X,U,p):
    # Verify XX* <= pI + UU*. The test does not require orthonormal singular vectors.
    assert X.shape[0]==U.shape[0] and norm(X)<3.1 and norm(U)<3.1
    assert 0<p<.02 and U.shape[1]<=256 and X.shape[0]<=N
    A=X@X.T
    A*= -1.
    A+=U@U.T
    A.flat[::len(A)+1]+=p-2.e-9
    L=cholesky(A,lower=True,check_finite=False)
    assert norm(L)<12
    for i in range(0,len(A),512):
        A[i:i+512]-=L[i:i+512]@L.T
    assert norm(A)<5.e-10

def propose(X,k):
    assert 2<=k<min(X.shape)
    # Use a trial SVD from the left Gram. Check both sides independently.
    H=X@X.T
    n=len(H)
    v,Q=eigh(H.T,subset_by_index=(n-k-1,n-1),overwrite_a=True,check_finite=False)
    del H
    assert 0<v[0]<=v[-1]<.2
    p=1.0001*v[0]+1.e-8
    s=np.sqrt(np.maximum(0.,v[1:]-p+1.e-8))
    U=Q[:,1:]*s
    V=(X.T@Q[:,1:])*(s/np.sqrt(v[1:]))
    factor_check(X,U,p)
    factor_check(X.T,V,p)
    return p,U,V

def factors(B,s,ranks):
    front=ORD[s][:2]
    L,R={},{}
    p=0.
    for h,k in enumerate(ranks):
        X=maps(B,front,h)
        z,U,V=propose(X,k)
        del X
        note('Gram tail',s,h,'rank',k,'p',z)
        L[h]=U
        R[-h]=V
        p=max(p,z)
    return p,L,R

def stored(Y,order,h,u,v):
    # Return the multiplicity columns in the specified raw order.
    assert SIGN[order[0]]*u+SIGN[order[1]]*v==h
    if h not in Y:
        mirrored=stored(Y,order,-h,-u,-v)
        return mirrored[np.ix_(NEG[u],NEG[v])]
    slices,n=charge(*order,h)
    assert Y[h].shape[0]==n
    return Y[h][slices[u,v]].reshape(len(IX[u]),len(IX[v]),-1)

def arms(Y,order,p,h,x,i):
    if p==order[1]:return stored(Y,order,h,x,i)
    assert p==order[0]
    return stored(Y,order,h,i,x).transpose(1,0,2)
def widths(Y):
    rows={}
    off=0
    for h in CH:
        A=Y[h] if h in Y else Y[-h]
        k=A.shape[1]
        rows[h]=slice(off,off+k*len(IX[h]))
        off+=k*len(IX[h])
    return rows,off
def combine(L,R,o1,o2,p):
    b=p^2
    c,=set(o1)-{p}
    d,=set(o2)-{b}
    lr,n=widths(L)
    rc,m=widths(R)
    assert n==m and n<=12300
    X=np.zeros((n,m))
    for h,k in product(CH,repeat=2):
        x=k*SIGN[c]
        y=h*SIGN[d]
        i=(h-k)*SIGN[p]
        if i not in CH:continue
        U=arms(L,o1,p,h,x,i)
        V=arms(R,o2,b,k,y,i)
        # Rows index a left mode and spectator d. Columns index a right mode and c.
        X[lr[h],rc[k]]=np.einsum('cia,dib->adbc',U,V,optimize=True).reshape(U.shape[2]*len(IX[y]),-1)
    return X
def colbounds(Y):
    # Diagonal upper bound on U*U via the norm of the off-diagonal part.
    vals=[]
    for h in CH:
        U=Y[h] if h in Y else Y[-h]
        G=U.T@U
        a=G.diagonal().copy()
        G.flat[::len(G)+1]=0.
        d=a+norm(G)+1.e-10
        assert norm(G)<1.e-6 and min(d)>0 and max(d)<.2
        vals.extend(np.repeat(d,len(IX[h])))
    return np.array(vals)

def row_scales(t,p,d):
    # Each entry is an upper bound for t^(1/4) divided by the square root of the margin.
    assert 1.e-5<t<.02 and 0<p<.02
    u,g=np.unique(d,return_inverse=True)
    a=t-p*p-p*u
    assert np.min(a)>1.e-5
    b=t**.25/np.sqrt(a)*(1.+1.e-10)
    assert 0.<min(b)<=max(b)<100
    for y,x in zip(u,b):
        c=Q(t)-Q(p)**2-Q(p)*Q(float(y))
        assert c>0 and Q(float(x))**4*c*c>=Q(t)
    return b[g.ravel()]

def gram_control(X,U,f):
    # This is the larger rectangular version of the local Schur check.
    n,k=U.shape
    assert X.shape==(n,n) and n<=12300 and k<=512 and f<400.
    assert norm(U)<24. and norm(U.T@U-np.eye(k))<1.e-9
    eps=1.e-7
    A=X@U
    G=A.T@A
    J=X.T@A-U@G
    tail=max(0.,f-norm(A)**2/(1+eps))+1.e-4
    v=1.e-5
    t=1.-2.e-6
    gap=t-v-tail
    if gap<1.e-4 or norm(J)**2>1000*gap:return False
    H=((1-eps)*t-v)*np.eye(k)-G-(J.T@J)/gap
    try:L=np.linalg.cholesky(H)
    except np.linalg.LinAlgError:return False
    return norm(L)<30 and norm(H-L@L.T)<1.e-8

def rescale(X,f,g):
    for i in range(0,len(X),256):
        X[i:i+256]*=f[i:i+256,None]
        X[i:i+256]*=g
def find_cap(X,p,dl,dr,u):
    left=right=np.ones(len(X))
    rng=np.random.default_rng(841)
    v=u*1.008
    for rep in range(8):
        t=float(v*v)
        a=row_scales(t,p,dl)
        b=row_scales(t,p,dr)
        rescale(X,a/left,b/right)
        left,right=a,b
        f=norm(X)**2
        assert f<400.
        for k in (12,36,96,256,512):
            U=rng.normal(size=(len(X),k))
            for i in range(6):
                U=np.linalg.qr(X.T@(X@U),mode='reduced')[0]
                if i%2==0:continue
                A=X@U
                r=float(np.linalg.eigvalsh(A.T@A)[-1])
                tail=f-norm(A)**2
                if r>=1.-1.e-5:break
                if tail<1. and gram_control(X,U,f):
                    note('compression passed',rep,'modes',k,'ratio squared',r,'tail',tail)
                    return sqrt(t)+9.0*MASS
                if i>=3 and tail>=1.:break
            if r>=1.-1.e-5:break
        note('compression retry',rep,'price',v,'Ritz square',r,'tail',tail)
        v*=max(1.002,1.001*sqrt(r))
    raise ArithmeticError('no four-four Schur certificate')
def verify44(F,s):
    p,L,R=F
    out=[]
    old=native()
    for ax in range(2):
        p0=ax+2
        o1=ORD[s][:2]
        o2=tuple(i for i in range(4) if i not in o1)
        A,C=L,R
        if p0 not in o1:A,C,o1,o2=R,L,o2,o1
        K=combine(A,C,o1,o2,p0)
        u=clip_native(old,(ax,15,15),s)
        note('coupled cross',s,ax,'dimension',len(K),'trial native',u,'p',p)
        v=find_cap(K,p,colbounds(A),colbounds(C),u)
        del K
        note('bound',s,ax,15,15,'cap',v,'native',u,'ratio',v/u)
        out.append([s,ax,15,15,v])
    return out
def run44(a):
    sw=[0,1] if a.sweep is None else [a.sweep]
    ranks=tuple(map(int,a.ranks.split(',')))
    assert len(ranks)==3 and sum(n*k for n,k in zip((54,72,18),ranks))<=12300
    note('inputs',*[sha(HERE/p) for p in ('gauge.py','checker.py','dense34.py','dense44.py','coeff.npz','W.npy')])
    W=load()
    Z,s=state()
    B=assemble(Z,s,W)
    F={t:factors(B,t,ranks) for t in sw}
    del B
    gc.collect()
    records=[]
    for t in sw:records.extend(verify44(F[t],t))
    assert len(records)==len(sw)*2
    rec=dict(state=STATE,coeff=sha(HERE/'coeff.npz'),records=records)
    with (HERE/(a.label+'.json')).open('x') as f:
        print(json.dumps(rec,indent=2,allow_nan=False),file=f)
    note('PASS',len(records),'four-four pairs')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--sweep',type=int,choices=(0,1))
    p.add_argument('--ranks',default='96,72,48')
    p.add_argument('--label',default='dense44')
    run44(p.parse_args())
