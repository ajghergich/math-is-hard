"""Low-memory exact reverse derivative of the selected short-loop model.

Recompute each open-leg Gram contraction in the adjoint pass. Keep only the
magnetic-zero sector in the exterior response equation. The operator insertions
use Sz and the factor 3 for a spin invariant ket. This model omits other graphs.
"""
from cyclefit import *
from expand import smallretract
from localfit import diagnose
from itertools import combinations
import optimize,resource

def order(L):
    return [0]+[i+1 for i in L]+[i+1 for i in range(4) if i not in L]
def perm(A,L):
    d=A.shape[1]
    return A.transpose(order(L)).reshape(16,d**len(L),-1)
def undo(A,L,X):
    return A.reshape(X.shape).transpose(np.argsort(order(L)))
def pack(A,d):
    q=d*d
    return A.reshape(d,d,d,d).transpose(0,2,1,3).reshape(q,q)
def data(X,L,h):
    V=perm(X,L)
    C=(V@V.swapaxes(1,2)).reshape(16,-1)
    return C.sum(axis=0),SPINS@C
def price(d,s):
    H=np.zeros_like(s.x) if s.dx is None else s.dx
    X=s.x*H
    return H,X.sum(axis=0)+X.sum(axis=1)
def apply(X,E,j):
    V=perm(X,[j])
    return undo(E@V,[j],X)
def lift(X):
    return (H0@X.reshape(16,-1)).reshape(X.shape)
def spinvalue(O,Z):
    return O@Z

def calc(m,y,order_no,rate,tape=True,cap=.04):
    d=m.d;q=d*d
    X=m.tensor(y)
    rho,dr=m.params(y);c=rho[m.channels]
    s=np.sqrt(c);f=c**(-.25);e=np.diag(s).ravel();w=np.outer(f,f).ravel()
    g=m.g
    J=[3*(crossing(g,i%2) if i>=2 else crossing(g,i%2).T) for i in range(4)]
    HX=g*lift(X)
    base=Node(np.sum(X*HX))
    D=range(4)
    O=[data(X,[i],d)[1]*w for i in D]
    msg=[J[i]@O[i^2] for i in D]
    eps=[Node((O[i]*msg[i]).sum()) for i in D]
    E0=base+eps[0]+eps[1]
    fields=np.array([SPINS.T@h for h in msg])
    def dressed(i,dm):
        z=HX.copy()
        for j in D:
            if j not in i:z+=apply(X,((fields[j]+dm[j^2])*w).reshape(16,d,d),j)
        return z
    T={};Z={};A={}
    def canon(i,j):
        return (i,j) if i<j else (j,i)
    def get(T,i,j):
        v=T[canon(i,j)]
        return v if i<j else v.T
    def spin(i,j,a):
        v=Z[canon(i,j)][a]
        return v if i<j else v.T
    def geom(B):return pack(B,d)*w[:,None]*w[None,:]
    # The one-leg insertion has zero magnetic charge. Check the omitted entries.
    charge=np.hstack([np.arange(j,-j-1,-1) for j in m.js])
    active=np.flatnonzero((charge[:,None]==charge[None,:]).ravel())
    t=len(active)
    u=e[active];P=np.eye(t)-np.outer(u,u)
    M=np.zeros((4,t,4,t))
    for L in combinations(D,2):
        b,h=data(X,L,d)
        T[L]=Node(geom(b))
        Z[L]=[Node(geom(rr)) for rr in h]
    nolink=np.zeros((4,q))
    def one(Xw,i):
        return (perm(Xw,[i])@perm(X,[i]).swapaxes(1,2)).sum(axis=0).ravel()*w
    R=np.array([one(dressed([i],nolink),i) for i in D])
    mask=np.ones(q,bool);mask[active]=False
    assert not mask.any() or np.max(abs(R[:,mask]))<5.e-12
    for i in D:
        for j in D:
            if i!=j:
                h=get(T,i,j).x[np.ix_(active,active)]
                M[i,:,j^2,:]=P@h@P
    M=np.eye(4*t)-M.reshape(4*t,4*t)
    dm=np.zeros_like(R)
    dm[:,active]=solve(M,(R[:,active]@P).ravel(),check_finite=False).reshape(4,t)
    # Only the matrix products in the polygons use the small reverse tape.
    def marked(a,b):
        L=canon(a,b)
        if L not in A:
            H=dressed(L,dm)
            V=perm(H,L);U=perm(X,L)
            A[L]=Node(geom((V@U.swapaxes(1,2)).sum(axis=0)))
        return get(A,a,b)
    value=E0
    changes=[];norms=[]
    for idx,seq in enumerate(loopset(order_no)):
        n=len(seq)
        C=[get(T,*p) for p in seq]
        def prod(k,l):
            r=C[k%n]
            for w0 in range(1,l):r=r@C[(k+w0)%n]
            return r
        N=trace(prod(0,n//2),prod(n//2,n//2))
        B=0;Q=0
        for k,(a,b) in enumerate(seq):
            h,j=seq[(k+1)%n]
            B=B+base+sum(eps[p] for p in D if p!=a)
            F=marked(a,b)@C[(k+1)%n]
            for p,r in zip(*np.nonzero(J[b])):
                F=F+J[b][p,r]*(spin(a,b,p)@spin(h,j,r))
            Q=Q+trace(F,prod(k+2,n-2))
        P0=Q*inv(N)+(-1.)*B
        weight=rate if np.isscalar(rate) else rate[idx]
        value=value+weight*P0
        changes.append(float(P0.x));norms.append(float(N.x)-1.)
        if idx==0 and cap>0 and abs(norms[-1])>cap:
            xnorm=N+(-1.-cap if norms[-1]>0 else -1.+cap)
            value=value+3.*(xnorm*xnorm)
    info=dict(tree=float(E0.x),changes=changes,norm=norms,ext=np.linalg.norm(dm),maxrss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    if not tape:return float(value.x),None,info
    value.backward()
    dX=(2*base.dx)*HX
    dw=np.zeros_like(w);de=np.zeros_like(e)
    dF=np.zeros_like(fields)
    F=(fields+dm[np.arange(4)^2,None,:])*w
    F=F.reshape(4,16,d,d)
    def backfield(U,L):
        nonlocal dX
        dX+=g*lift(U)
        for j in D:
            if j in L:continue
            R0=perm(U,[j])
            dF[j]+=(R0@perm(X,[j]).swapaxes(1,2)).reshape(16,-1)
            dX+=undo(F[j].swapaxes(1,2)@R0,[j],X)
    def bilinear(L,G):
        nonlocal dw
        C,z=price(d,G)
        dw+=z/w
        return pack(C*w[:,None]*w[None,:],d)
    def applypair(L):
        nonlocal dX
        U=perm(X,L)
        if L in A:
            R0=bilinear(L,A[L])
            dX+=undo(R0.T@perm(dressed(L,dm),L),L,X)
            backfield(undo(R0@U,L,X),L)
        # All spin insertions are diagonal on the physical index.
        if T[L].dx is not None or any(h.dx is not None for h in Z[L]):
            C=bilinear(L,T[L])
            Zs=np.array([bilinear(L,h) for h in Z[L]])
            R0=(SPINS.T@Zs.reshape(4,-1)).reshape(16,q,q)
            R0+=C
            V=(R0+R0.swapaxes(1,2))@U
            dX+=undo(V,L,X)
    for L in T:applypair(L)
    # The tangent exterior response. Differentiate each fixed-point equation once.
    ddm=(dF.sum(axis=1)*w)[np.arange(4)^2]
    adj=np.zeros_like(R)
    adj[:,active]=solve(M.T,ddm[:,active].ravel(),check_finite=False).reshape(4,t)
    for i in D:
        H=dressed([i],dm)
        r=one(H,i)
        u=adj[i]
        de-=(e@r)*u+(u@e)*r
        z=u-(e@u)*e
        dw+=z*r/w
        mat=(z*w).reshape(d,d)
        dX+=undo(mat.T@perm(H,[i]),[i],X)
        backfield(undo(mat@perm(X,[i]),[i],X),[i])
    # Combine both ends of every spin edge and replay each one-leg Gram.
    dw+=np.sum(dF*F.reshape(4,16,q),axis=(0,1))/w
    dO=np.zeros((4,4,q))
    for i in D:
        depsi=(0. if eps[i].dx is None else float(eps[i].dx))
        dO[i]+=depsi*msg[i]
        dO[i^2]+=J[i].T@(depsi*O[i]+SPINS@(dF[i]*w))
    for i in D:
        dw+=(dO[i]*O[i]).sum(axis=0)/w
        B=(SPINS.T@(dO[i]*w)).reshape(16,d,d)
        dX+=undo((B+B.swapaxes(1,2))@perm(X,[i]),[i],X)
    h=dw.reshape(d,d)
    dq=(-.25*((h+h.T)@f)*c**(-1.25)+.5*np.diag(de.reshape(d,d))/s)@dr[m.channels]
    grad=np.r_[m.mapT@dX.ravel(),dq]
    assert np.isfinite(grad).all()
    return float(value.x),grad,info

def check(m,y,a):
    _,proj=orth(m,y)
    val,d,info=calc(m,y,a.order,a.rate,cap=a.cap)
    h=Work(m,y,a.order,a.rate)
    err=np.max(abs(proj(h.grad-d)))
    print('control',info,'energy error',h.val.x-val,'gradient error',err,'raw diff',np.max(abs(h.grad-d)))
    assert abs(val-h.val.x)<1.e-10 and err<1.e-8
    rng=np.random.default_rng(88498)
    for w0 in (d,rng.normal(size=len(d))):
        u=proj(w0);u/=np.linalg.norm(u)
        eps=1.5e-6
        r=[smallretract(m,y+t*eps*u,tol=7.e-15) for t in (1.,-1.)]
        nums=[calc(m,h0,a.order,a.rate,False,cap=a.cap)[0] for h0 in r]
        der=(nums[0]-nums[1])/(2*eps)
        print('slope',der,'predicted',u@d,'diff',der-u@d)
        assert abs(der-u@d)<5.e-7
    print('reference and two derivatives OK',flush=True)

class Small(General):
    def __init__(self,a):
        super().__init__(tuple(map(int,a.js)),a.g)
        self.a=a
        self.centre=smallretract(self,np.load(a.source),tol=1.e-14)
        assert self.centre is not None
        self.t=monotonic();self.calls=0
    def value(self,y,details=False):
        if details:return General.value(self,y,True)
        a=self.a
        E,d,info=calc(self,y,a.order,a.rate,cap=a.cap)
        dl=y-self.centre
        norm2=dl@dl
        f=a.mu*norm2+a.quartic*norm2**2
        g=2*(a.mu+2*a.quartic*norm2)*dl
        self.calls+=1
        print('eval',self.calls,round(monotonic()-self.t,2),'obj',E+f,'trust',np.sqrt(norm2),'raw',E,'base',info['tree'],'square',info['changes'][0],'norm',info['norm'][0],'peak',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
        return E+f,d+g
def run():
    p=argparse.ArgumentParser()
    p.add_argument('source',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--js',default='01110')
    p.add_argument('--g',type=float,default=.6767)
    p.add_argument('--order',type=int,default=4)
    p.add_argument('--rate',type=float,default=.87)
    p.add_argument('--steps',type=int,default=25)
    p.add_argument('--mu',type=float,default=.48)
    p.add_argument('--quartic',type=float,default=95.)
    p.add_argument('--tr',type=float,default=.006)
    p.add_argument('--cap',type=float,default=.008)
    p.add_argument('--check',action='store_true')
    p.add_argument('--quick',action='store_true')
    p.add_argument('--begin',type=Path)
    p.add_argument('--wall',type=float,default=120.)
    a=p.parse_args()
    print('config',a,flush=True)
    m=Small(a)
    y=m.centre if not a.begin else np.load(a.begin)
    if a.check:check(m,y,a)
    if not a.steps:return
    assert not a.out.exists()
    optimize.retract=smallretract
    z=fit(m,y,it=a.steps,wall=a.wall,tol=1.5e-5,tr=a.tr,echo=10)
    z=smallretract(m,z,tol=1.e-14)
    assert z is not None
    np.save(a.out,z)
    if not a.quick:diagnose(m,z,a.out,partial=True)
    print('saved',a.out,'max constraint',np.max(abs(m.cons(z))),flush=True)
if __name__=='__main__':run()
