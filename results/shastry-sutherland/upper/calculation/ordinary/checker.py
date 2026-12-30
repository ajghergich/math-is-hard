"""Bound the ordinary K12 sites and contacts in both sweeps. See PROOF.md."""
from gauge import *
from math import ceil
import argparse, gc
from scipy.linalg import eigh

CH=tuple(range(-2,3))
IX={z:np.flatnonzero(M==z).astype(np.int32) for z in CH}
SIGN=(1,1,-1,-1)
MASS=1.e-7
N=sum(len(x)**2 for x in IX.values())
assert N==5670
def valid(axis,m,n):return m in MASKS and n in MASKS and (m&(4<<axis)) and (n&(1<<axis))
def wrong(f):
    try:f()
    except (AssertionError,np.linalg.LinAlgError):return
    raise AssertionError('accepted a deliberately broken input')
def op(A):
    assert A.ndim==2 and 0<len(A)<=144 and len(A)==A.shape[1]
    t=float(np.linalg.eigvalsh(A)[-1])+2.e-12
    small_test(A,t)
    return t+3.e-10
def small_test(A,t):
    assert 0<t<10 and norm(A)<10
    V=t*np.eye(len(A))-A
    L=np.linalg.cholesky(V)
    assert norm(L)<20 and norm(V-L@L.T)<1.e-10
def small(A):
    if A.shape[0]>A.shape[1]:A=A.T
    assert len(A)<=q and A.shape[1]<=q*q
    return sqrt(op(A@A.T)+2.e-10)+1.01*MASS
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
    return sqrt(v+3.e-9)+4.4*MASS

def trial_bound(X,U,t,f):
    """Check the trial subspace by a Schur complement with a measured residual."""
    k=U.shape[1]
    assert X.shape==(N,N) and U.shape==(N,k) and k<=1024
    assert norm(U)<33 and norm(U.T@U-np.eye(k))<1.e-10
    assert 0<t<1 and 0<f<2
    eps=1.e-8
    A=X@U
    G=A.T@A
    J=X.T@A-U@G
    tail=max(0.,f-norm(A)**2/(1+eps))+1.e-7
    v=2.e-8
    gap=t-v-tail
    if gap<1.e-6 or norm(J)**2>50*gap:return False
    H=((1-eps)*t-v)*np.eye(k)-G-(J.T@J)/gap
    try:L=np.linalg.cholesky(H)
    except np.linalg.LinAlgError:return False
    return norm(L)<10 and norm(H-L@L.T)<1.e-9

def big(X,offset):
    assert X.shape==(N,N)
    f=norm(X)**2
    if f>=2:
        assert f<16,f
        X*=.25
        t,k=big(X,0.)
        return 4*t+offset,k
    assert 0<f<2
    for k in (16,48,128,320,768,1024):
        U=np.random.default_rng(753).normal(size=(N,k))
        for it in range(6):
            U=np.linalg.qr(X.T@(X@U),mode='reduced')[0]
            if it<1 or it%2==0:continue
            A=X@U
            t=float(np.linalg.eigvalsh(A.T@A)[-1])*1.00010+7.e-8
            if f-norm(A)**2>t-1.e-6:
                if it>=3:break
                continue
            if trial_bound(X,U,t,f):
                return sqrt(t)+offset,k
    raise ArithmeticError(('failed Schur test',f,k,t,f-norm(A)**2))

def assemble(Z,s,W):
    # The raw ket density has no entries between different magnetic levels.
    K=openket(Z,s,15).reshape(16,-1)
    assert norm(K)<4
    w0=np.arange(D**4,dtype=np.int32)
    h=sum(SIGN[i]*WEIGHT[w0//D**(3-i)%D] for i in range(4))
    assert not K[(2-np.array([bin(p).count('1') for p in range(16)]))[:,None]!=h[None,:]].any()
    groups=[np.flatnonzero(h==z) for z in range(-4,5)]
    assert max(map(len,groups))==N
    offset=0
    a0,b0=np.empty((2,len(h)),dtype=np.int32)
    rho=np.empty(sum(len(u)**2 for u in groups))
    for u in groups:
        a0[u]=offset+len(u)*np.arange(len(u))
        b0[u]=np.arange(len(u))
        Y=K[:,u]
        np.matmul(Y.T,Y,out=rho[offset:offset+len(u)**2].reshape(len(u),len(u)))
        offset+=len(u)**2
    assert offset==len(rho)<100000000
    rho*=float(ALPHA)
    e=np.diag(s).ravel()
    gu=W@(np.eye(q)-np.outer(e,e))
    blocks={}
    for z in product(CH,repeat=4):
        if sum(a*b for a,b in zip(z,SIGN)):continue
        # Assemble one block in ket-major double index order.
        indices=np.ix_(*[IX[h] for h in z])
        a=sum((i//D)*D**(3-j) for j,i in enumerate(indices))
        b=sum((i%D)*D**(3-j) for j,i in enumerate(indices))
        X=rho[a0[a]+b0[b]]
        del a,b
        for j,m in enumerate(z):X=move(X,gu[j][np.ix_(IX[m],IX[m])],j)
        blocks[z]=X
    assert sum(T.size for T in blocks.values())==len(rho)
    f=sqrt(sum(norm(T)**2 for T in blocks.values()))
    assert f<3.0,f
    note('assembled',len(blocks),'blocks',len(rho),'entries','four frob',f)
    return blocks

def sectors(i,j):
    off=0
    for z in CH:
        k=-z*SIGN[i]*SIGN[j]
        n=len(IX[z])**2
        yield z,k,slice(off,off+n)
        off+=n
    assert off==N

def four(B,order,p=None,gate=None):
    i,j,k,l=order
    X=np.empty((N,N))
    for a,b,r in sectors(i,j):
        for c,d,y in sectors(k,l):
            z=tuple((a,b,c,d)[order.index(t)] for t in range(4))
            T=B[z].transpose(order)
            if p is not None:T=move(T,gate[z[p]].T,order.index(p))
            X[r,y]=T.reshape(len(IX[a])**2,-1)
    return X

def gate2(T,p,o):
    # The two-leg site has legs p^2 (shared) and o. It imposes opposite signed weights.
    a=p^2
    if a>o:T=T.T
    return {m:T[np.ix_(IX[m],IX[-m*SIGN[a]*SIGN[o]])] for m in CH}

def bend(B,p,l,gate):
    A=np.zeros((54,54))
    for z,T in B.items():
        if z[l]:continue
        Y=move(T,gate[z[p]].T,p)
        Y=np.moveaxis(Y,l,0).reshape(54,-1)
        A+=Y@Y.T
    return sqrt(op(A)+2.e-9)+4.4*MASS

def rootgate(T,m,p):
    # Replace the external end by a square root of its common-wire Gram.
    a=p^2
    Y=np.moveaxis(T,legs(m).index(a),0).reshape(q,-1)
    C=Y@Y.T
    S=np.zeros_like(C)
    gate={}
    for z,u in IX.items():
        d,V=np.linalg.eigh(C[np.ix_(u,u)])
        gate[z]=V*np.sqrt(np.maximum(d,0))
        S[np.ix_(u,u)]=gate[z]
    assert norm(S)<1.3 and norm(C-S@S.T)<1.e-10
    return gate

def cross(A,B,d,e):
    # Each tensor has two external legs, one on each side of the sweep.
    a,u,v=d
    b,w,t=e
    assert a^b==2 and A.shape==B.shape==(q,q,q)
    X=np.zeros((N,N))
    for i,j,r in sectors(u,w):
        for k,l,c in sectors(v,t):
            z=-(SIGN[u]*i+SIGN[v]*k)*SIGN[a]
            if z not in CH:continue
            assert SIGN[b]*z+SIGN[w]*j+SIGN[t]*l==0
            L=A[np.ix_(IX[z],IX[i],IX[k])].reshape(len(IX[z]),-1)
            R=B[np.ix_(IX[z],IX[j],IX[l])].reshape(len(IX[z]),-1)
            T=(L.T@R).reshape(len(IX[i]),len(IX[k]),len(IX[j]),-1)
            X[r,c]=T.transpose(0,2,1,3).reshape(len(IX[i])**2,-1)
    return X

def metric_data(B,T):
    # Price a reversed edge. Each trial weight acts on a pair of spin multiplets.
    mult=np.repeat(np.arange(len(JS)),[2*j+1 for j in JS])
    labels=(mult[:,None]*len(JS)+mult[None,:]).ravel()
    data={}
    def add(Y,m,p,l,indices):
        H=np.moveaxis(Y,(legs(m).index(p),legs(m).index(l)),(0,1)).reshape(len(indices),54,-1)
        out=data.setdefault((m,p,l),np.zeros((36,54,54)))
        np.add.at(out,labels[indices],H@H.transpose(0,2,1))
    for m,Y in T.items():
        if len(legs(m))!=3:continue
        for p,l in product(legs(m),repeat=2):
            if (p+l)%2:add(np.take(Y,IX[0],axis=legs(m).index(l)),m,p,l,np.arange(q))
    for z,Y in B.items():
        for l in range(4):
            if z[l]:continue
            for p in ((l-1)%4,(l+1)%4):add(Y,15,p,l,IX[z[p]])
    assert len(data)==24
    for X in data.values():assert np.trace(X.sum(axis=0))<9.1
    return data

def metric_cap(A,B):
    def vec(h,Z):
        H=(h@Z.reshape(36,-1)).reshape(54,54)
        d,V=np.linalg.eigh(H)
        v=V[:,-1]
        return d[-1],h*(Z.reshape(36,-1)@np.outer(v,v).ravel())/d[-1]
    g=np.ones(36)
    best=1.e12
    for _ in range(100):
        a,x=vec(g,A)
        b,y=vec(1/g,B)
        if a*b<best:
            best=a*b
            h=g.copy()
        g=np.clip(g*((np.maximum(y,0)+1.e-12)/(np.maximum(x,0)+1.e-12))**.2,.02,50.)
    assert np.all((h>.01)&(h<100))
    def cap(H,x):
        return sqrt(op((x@H.reshape(36,-1)).reshape(54,54))+5.e-8)+sqrt(max(x))*1.01*MASS
    return cap(A,h)*cap(B,np.nextafter(1/h,np.inf))+1.e-10

def expected():
    keys={m for m in MASKS}
    keys.update((a,i,j) for a,i,j in product(range(2),MASKS,MASKS) if valid(a,i,j))
    assert len(keys)==109
    return keys

def native():
    assert sha(NATIVE)=='66f276e3d4c00a2bd4e0ab3620738195d8f830ad965c19692557d876d2ca767f'
    with np.load(NATIVE,allow_pickle=False) as f:
        assert str(f['js'])=='011100' and str(f['input_sha256'])==SOURCE and str(f['gauge_sha256'])==RAW_HASH
        return {k:f[k] for k in ('one','horizontal','vertical')}
def loc(k):
    if isinstance(k,int):return 'one',(k,)
    a,i,j=k
    return ('horizontal','vertical')[a],(i,j)
def val(table,k,s): 
    name,ind=loc(k)
    return float(table[name][(s,)+ind])
def clip_native(table,k,s):
    if isinstance(k,int):return val(table,k,s)
    return min(val(table,k,s),val(table,k[1],s)*val(table,k[2],s))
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
def save(a,sw,label,claim=None):
    check_arrays(a,sw)
    d=to_integer(a)
    b={k:v.copy() for k,v in a.items()}
    b['one'][sw[0],5]*=.995
    wrong(lambda:check_claim(a,b,sw))
    b['one'][sw[0],5]=np.nan
    wrong(lambda:check_claim(a,b,sw))
    note('rejected 0.5% cut on straight gate and missing gate')
    metadata=dict(js='011100',input_sha256=SOURCE,state_sha256=STATE,gauge_sha256=sha(HERE/'W.npy'),
                  coeff_sha256=sha(HERE/'coeff.npz'),g=str(G),checked_sweeps=np.asarray(sw))
    if claim is not None:
        with np.load(HERE/claim,allow_pickle=False) as z:
            assert set(z.files)==set(a)|set(d)|set(metadata)
            for k,x in metadata.items():assert np.array_equal(z[k],x)
            check_claim(a,z,sw)
            for k,x in to_integer(z).items():assert np.array_equal(z[k],x)
        note('verified',claim,sha(HERE/claim))
        return
    p=HERE/(label+'.npz')
    with p.open('xb') as f:np.savez(f,**a,**d,**metadata)
    with np.load(p,allow_pickle=False) as z:
        check_claim(a,z,sw)
        for k,x in d.items():assert np.array_equal(z[k],x)
    note('saved',p.name,sha(p))

class Prices:
    def __init__(self):
        W=load()
        assert norm(np.load(HERE/'W.npy',allow_pickle=False)-W)<1.e-13
        Z,s=state()
        for m in MASKS:assert norm(openket(Z,s,m))<4
        self.T=low(Z,s,W)
        assert max(map(norm,self.T.values()))<1.2
        self.B=assemble(Z,s,W)
        gc.collect()
        self.metric=metric_data(self.B,self.T)
        self.old=native()
        self.tab=arrs()
        note('ready for norm tests')
    def price(self,s,k,u,method,*details):
        t=clip_native(self.old,k,s)
        name,pos=loc(k)
        assert np.isnan(self.tab[name][(s,)+pos])
        self.tab[name][(s,)+pos]=u
        note('cost',s,k,method,'cap',u,'vs native',t,'ratio',u/t,*details)
    def run(self,s,sample):
        order=ORD[s]
        left=order[:2]
        def other(p):
            return next(i for i in order if i!=p and (i in left)==(p in left))
        T,B=self.T,self.B
        sites={m:small(arrange(Y,m,left)) for m,Y in T.items()}
        for m,u in sites.items():self.price(s,m,u,'site')
        H=arrange(T[5],5,left)
        wrong(lambda:small_test(H@H.T,sites[5]**2*.99))
        note('rejected a 1% cut on a squared Gram')
        X=four(B,order)
        u,k=big(X,1.01*MASS)
        sites[15]=u
        self.price(s,15,u,'site-big',k)
        del X
        counts={}
        for ax,i,j in product(range(2),MASKS,MASKS):
            if not valid(ax,i,j):continue
            a,b=ax+2,ax
            l,r=other(a),other(b)
            key=ax,i,j
            coarse=float(np.nextafter(sites[i]*sites[j],np.inf))
            def first(typ):
                counts[typ]=counts.get(typ,0)+1
                return not sample or counts[typ]==1
            detail=[]
            if i==15 or j==15:
                p,m=(a,j) if i==15 else (b,i)
                if len(legs(m))==2:
                    o,=set(legs(m))-{p^2}
                    gate=gate2(T[m],p,o)
                    if (p in left)==(o in left):
                        typ='balanced-gate'
                        if first(typ):
                            v,k=big(four(B,order,p,gate),4.4*MASS)
                            detail=[k]
                        else:v=coarse
                    else:
                        typ='bend'
                        v=bend(B,p,other(p),gate)
                elif other(p^2) not in legs(m):
                    typ='root-gate'
                    assert len(legs(m))==3
                    if first(typ):
                        gate=rootgate(T[m],m,p)
                        h,k=big(four(B,order,p,gate),0.)
                        v=sqrt(h*h+5.e-9)+4.4*MASS
                        detail=[k]
                    else:v=coarse
                else:
                    typ='reversed'
                    v=metric_cap(self.metric[i,a,l],self.metric[j,b,r])
            else:
                Y=arrange(T[i],i,left,a)
                Z=arrange(T[j],j,left,b)
                if Y.shape==Z.shape==(q,q,q):
                    typ='cross'
                    if first(typ):
                        def ext(m,p):return (p,)+tuple(j for j in order if j in legs(m) and j!=p)
                        v,k=big(cross(Y,Z,ext(i,a),ext(j,b)),4.4*MASS)
                        detail=[k]
                    else:v=coarse
                else:
                    typ='direct'
                    v=direct(Y,Z)
            self.price(s,key,min(v,coarse),typ,*detail)
        assert counts=={'balanced-gate':8,'root-gate':4,'cross':8},counts
        note('completed sweep',s,counts)

def run(args):
    note('inputs',*[sha(HERE/p) for p in ('gauge.py','checker.py','coeff.npz','W.npy')])
    sw=[0,1] if args.sweep is None else [args.sweep]
    pr=Prices()
    for s in sw:pr.run(s,args.sample)
    save(pr.tab,sw,args.label,args.verify)
    note('PASS',len(sw)*109,'caps','sample uses products for unmeasured pairs' if args.sample else 'complete')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--sweep',type=int,choices=(0,1))
    p.add_argument('--sample',action='store_true')
    p.add_argument('--label',default='caps')
    p.add_argument('--verify')
    run(p.parse_args())
