"""Runtime for the full 011100 K12 charged blocks. See LOCAL.md for limits."""
from project import *
import local_ball, kernel
from kernel import norm,project,norms
from math import sqrt
from collections import defaultdict
sys.path.insert(0,str(P/'ordinary'))
import gauge as og
import gc,math
if not __debug__:raise RuntimeError('enable assertions')

def test_rep(U):
    assert U.dtype==np.int64 and U.shape==(16,12,12,12,12)
    assert np.max(abs(U))<(1<<59)
    t=np.arange(16)
    m=og.WEIGHT
    h=m[:,None,None,None]+m[:,None,None]-m[:,None]-m
    for j in range(16):assert not U[j,h!=2-j.bit_count()].any()
    a=np.zeros_like(U)
    for bit in (1,2,4,8):
        r=t[(t&bit)==0]
        a[r]+=U[r+bit]
    for j in range(4):
        x=np.moveaxis(U,j+1,0)
        y=np.moveaxis(a,j+1,0)
        for p in (1,4,7):
            if j<2:
                y[p+1]-=x[p]
                y[p+2]-=2*x[p+1]
            else:
                y[p]+=2*x[p+1]
                y[p+1]+=x[p+2]
    assert not a.any(),'raising identity'
    flip=np.array([0,3,2,1,6,5,4,9,8,7,10,11])
    phase=np.ones(12,dtype=np.int64)
    phase[[2,5,8]]=-1
    ph=phase[:,None,None,None]*phase[:,None,None]*phase[:,None]*phase
    for p in range(16):
        assert np.array_equal(U[15-p][np.ix_(flip,flip,flip,flip)],(-1)**p.bit_count()*U[p]*ph)
    note('exact magnetic, raising and parity tests passed')

def pos_test(G,t):
    r=len(G)
    assert G.shape==(r,r) and r<=144 and norm(G)<20 and 0<t<10
    V=t*np.eye(r)-G
    L=np.linalg.cholesky(V)
    assert norm(L)<40 and norm(V-L@L.T)<1e-10

def rayleigh(G):
    t=float(np.linalg.eigvalsh(G)[-1])+2.e-12
    pos_test(G,t)
    return t+4e-10

def density(dev):
    # Enclose the field and take its exact state identity from the supplied checker.
    lc=local_ball.setup(og.JS,og.G)
    v,ref=local_ball.make_local(lc,og.A/'input.npy',og.JS,og.G,24)
    assert v.state_sha256==og.STATE and v.digest==og.SOURCE and v.a==og.ALPHA
    assert np.array_equal(np.array(v.s,float),dev.s)
    v.check_canonical()
    c=lc.Cavity(v)
    eta,rad,fr=c.solve()
    c.check_leaf()
    from ball import enclosing_norm_radius as radius
    du=max(float(radius(c.u[j])) for j in range(4))
    dz=max(float(radius(x)) for x in c.z.values())
    dm=max(float(radius(x)) for x in c.msg.values())
    db=max(float(radius(x)) for x in c.b.values())
    note('fields eta, radii u,z,m,b, norm',eta,du,dz,dm,db,fr)
    assert du<3e-9 and dz<1e-9 and dm<1e-9 and db<1e-10
    assert fr<.5 and max(float(x.frob_upper()) for x in c.z.values())<.5
    dev.iu=c.u.m.copy()
    dev.iz=np.stack([[c.z[j,k].m for k in range(4)] for j in range(4)])
    dev.im=np.stack([[c.msg[j,k].m if (j,k) in c.msg else np.zeros(144) for k in range(4)] for j in range(4)])
    dev.ib=np.array([float(c.b[j].m) for j in range(4)])
    assert .19<min(abs(dev.ib))<=max(abs(dev.ib))<.21
    dev.isp,_,H,dev.J=ops(float(og.G))
    dev.iH=H-float(v.h)*np.eye(16)
    assert norm(dev.iH)<6 and np.max(np.abs(dev.iH).sum(1))<4
    dev.terms=[list(lc.link_entries(j)) for j in range(4)]
    for j in range(4):
        assert len(dev.terms[j])==3
        for i,l,a in dev.terms[j]:assert dev.J[j,i,l]==float(a) or abs(dev.J[j,i,l]-float(a))<1e-15
    assert max(c.boundary_allowance()[0])<8
    del c,v
    gc.collect()

class Runtime:
    def __init__(self,cache=96):
        self.U,self.s=og.state()
        test_rep(self.U)
        W=og.load()
        assert norm(W-np.load(og.HERE/'W.npy'))<1.e-11
        self.W=W
        self.wn=[2*sqrt(rayleigh((x.T@x)/4)+1.e-9) for x in W]
        note('gauge',state.digest(og.HERE/'coeff.npz'),'norms',self.wn)
        self.alpha=float(og.ALPHA)
        self.mag=og.WEIGHT
        self.idx={c:np.flatnonzero(og.M==c) for c in range(-2,3)}
        self.sign=(1,1,-1,-1)
        self.e=np.diag(self.s).ravel()
        self.K=self.openket(15).reshape(16,-1)
        self.Knorm=norm(self.K)
        note('all open ket norm',self.Knorm,'minimum s',min(self.s))
        assert min(self.s)>.007 and self.Knorm<4.
        density(self)
        self.T={}
        for m in og.MASKS[:-1]:
            L=legs(m)
            n=len(L)
            X=self.openket(m).transpose([i+1 for i in L]+[0]+[i+1 for i in range(4) if i not in L]).reshape(12**n,-1)
            Y=(self.alpha*(X@X.T)).reshape((12,)*(2*n)).transpose([k for i in range(n) for k in (i,n+i)]).reshape((144,)*n)
            for j in range(n):project(Y,self.e,j)
            assert norm(Y)<1.
            self.T[m]=Y
        # Bounds for the map applied in an attachment. The single-site prices
        # use independent Gram tests in pairwise.py.
        G=self.K@self.K.T
        sq=self.alpha**2*norm(G)**2
        rm=self.alpha**2*norm(self.openket(0))**4+sum(norm(z)**2 for z in self.T.values())
        self.o4=sqrt(sq-rm+1.e-5)
        self.s4=sqrt(sq+1e-5)*.5+.501
        self.d4=max(sqrt(sq+1e-5)*4+1,2.)
        note('raw F and order-four attachment bounds',sqrt(sq),self.o4,self.s4,self.d4)
        assert 0<self.o4<2 and self.s4<8 and self.d4<60
        self.group,self.leaf,self.clear,self.raw=kernel.build(self,cache)
        self.weight={(j,a):W[j][np.ix_(ls,ls)] for j in range(4) for a in self.idx for ls in (self.idx[a*self.sign[j]],)}
        J=np.zeros((12,12))
        for a in (1,4,7):J[a,a+1]=J[a+1,a+2]=1
        R=np.kron(J,np.eye(12))-np.kron(np.eye(12),J.T)
        self.step={(sg,a): (R if sg>0 else -R.T)[np.ix_(self.idx[sg*(a+1)],self.idx[sg*a])] for sg in (-1,1) for a in range(-2,2)}
        self.control()
    def openket(self,m):
        return og.openket(self.U,self.s,m)
    def contact(self,j):
        return self.terms[j]
    def ladder(self,X,D,up):
        Y={}
        for k,T in X.items():
            for i,(j,a) in enumerate(zip(D,k)):
                if a==2*up:continue
                U=self.step[self.sign[j],a-(up<0)]
                z=move(T,U if up>0 else U.T,i)
                h=k[:i]+(a+up,)+k[i+1:]
                if h in Y:Y[h]+=z
                else:Y[h]=z
        return Y
    def scalar(self,X,D):
        # The complement is an ordinary invariant tensor. Its contraction
        # with the adjoint raising map is zero.
        R=self.ladder(X,D,1)
        Z=self.ladder(R,D,-1)
        return {k:Y-Z[k]/3 if k in Z else Y for k,Y in X.items()} | {k:-Y/3 for k,Y in Z.items() if k not in X}
    def apply(self,X,D,skip=None):
        Y={}
        for k,A in X.items():
            for i,(j,a) in enumerate(zip(D,k)):
                if i!=skip:A=move(A,self.weight[j,a],i)
            Y[k]=A
        return Y
    def orient(self,Y,D):
        f=norms(Y)
        if f<1e-17 or len(D)>3:
            return np.full(2,f*1.000001+1e-18)
        out=[]
        known={None:f*1.000001}
        for side in sweeps:
            a=[j in side for j in D]
            j=a.index(sum(a)==1) if 0<sum(a)<len(a) else None
            if j not in known:
                G={}
                for k,T in Y.items():
                    B=matrix(T,j)/f
                    Q0=B@B.T
                    if k[j] in G:G[k[j]]+=Q0
                    else:G[k[j]]=Q0
                known[j]=f*(sqrt(max(rayleigh(A) for A in G.values())+2.e-10)+1.e-9)*1.000001
            out.append(known[j])
        return np.array(out)
    def caps(self,X,f,r,D,skip=None,mark=False,both=False):
        assert all(len(k)==len(D) and sum(k)==0 for k in X)
        w=math.prod(self.wn[j] for i,j in enumerate(D) if i!=skip)
        def one(Z,d):
            return self.orient(self.apply(Z,D,skip),D)+1.00001*(r*w+d*f+1.e-18)
        u=one(X,1.e-8)
        v=u
        if mark and len(D)>=1:
            assert skip is None
            V=self.scalar(X,D)
            v=one(V,2.e-7)
        assert min(u)>0 and np.isfinite(u).all()
        return (u,v) if both else np.minimum(u,v)
    def control(self):
        m=5
        X,f,r=self.leaf(m,0,None)
        assert norms(self.ladder(X,legs(m),1))<1e-10
        assert norms(self.scalar(X,legs(m)))>0
        wrong={k:v.copy() for k,v in X.items()}
        wrong[0,0][0,0]+=.5
        wrong[0,0][0,1]+=.5
        assert norms(self.ladder(wrong,legs(m),1))>.01
        try:pos_test(np.eye(8),.5)
        except np.linalg.LinAlgError:pass
        else:raise AssertionError('invalid Rayleigh test passed')
        note('bad ladder and Rayleigh controls rejected')
