"""Fit a row MPS followed by independent vertical memory channels.

The optimizer uses floating point. The pair fixed point includes correlations
between the memories in adjacent columns. No finite-width wrapping is used.
"""
from collections import defaultdict
from functools import lru_cache
import argparse
import time
import numpy as np
from scipy.sparse import coo_matrix
from scipy.optimize import minimize
from causal import cg, physical_basis
from plaquettes import SPINS, G, crossing
from rev import Node, cat, station, kron


class Basis:
    """Spin multiplets, magnetic matrix units and invariant two-cell operators."""
    def __init__(self, js):
        self.js = js
        self.spans = spans = np.r_[0,np.cumsum([2*j+1 for j in js])]
        self.d = d = spans[-1]
        self.sls = [slice(a,b) for a,b in zip(spans,spans[1:])]
        self.C = C = []
        self.pairs = pairs = []
        for k in range(2*max(js)+1):
            c, labels = [],[]
            for u,i in enumerate(js):
                for v,j in enumerate(js):
                    if not abs(i-j)<=k<=i+j:
                        continue
                    q = np.zeros((d,d,2*k+1))
                    q[self.sls[u], self.sls[v]] = (cg(i,j,k)[:,::-1,:] *
                                                   ((-1.)**np.arange(2*j+1))[None,:,None])
                    c.append(q.reshape(d*d,-1))
                    labels.append((u,v))
            C.append(np.stack(c))
            pairs.append(labels)
        self.n = n = [len(z) for z in C]
        self.cuts = cuts = np.r_[0,np.cumsum(n)]
        self.sel = [slice(a,b) for a,b in zip(cuts,cuts[1:])]
        self.index = idx = np.r_[0,np.cumsum(np.array(n)**2)]
        self.M = [slice(a,b) for a,b in zip(idx,idx[1:])]
        self.zero = np.concatenate([c[:,:,k] for k,c in enumerate(C)])
        self.tr = C[0][:,:,0] @ np.eye(d).ravel()
        self.tr2 = np.zeros(idx[-1])
        self.tr2[self.M[0]] = np.outer(self.tr,self.tr).ravel()
        # Embed the magnetic-zero coefficients in a two-site density.
        buf = ([],[],[])
        for k,c in enumerate(C):
            for m in range(-k,k+1):
                L = coo_matrix(c[:,:,k-m].T)
                R = coo_matrix(c[:,:,k+m].T)
                buf[0].append((L.row[:,None]*d*d+R.row).ravel())
                buf[1].append((idx[k]+L.col[:,None]*len(c)+R.col).ravel())
                buf[2].append(((-1.)**m*L.data[:,None]*R.data).ravel())
        r,s,x = map(np.concatenate,buf)
        self.embed = coo_matrix((x,(r,s)),shape=(d**4,idx[-1])).tocsr()

    def trace_basis(self):
        return self.C[0][:,:,0]


PB = physical_basis()
P = Basis([a for a,e,Q in PB])
PSI = np.concatenate([Q for a,e,Q in PB],axis=1)
Z = np.stack([PSI.T@(s[:,None]*PSI) for s in SPINS])
HP = np.diag(np.repeat(np.array([e for a,e,Q in PB]), [2*a+1 for a,e,Q in PB]))
TRIPLETS = [i for i,j in enumerate(P.js) if j==1]


class Gate:
    """Cayley transform in the total-spin multiplicity spaces."""
    def __init__(self,basis,axis,theta,full=True,g=G):
        self.b = b = basis
        self.d = d = b.d
        T = defaultdict(list)
        for u,i in enumerate(P.js):
            for v,j in enumerate(b.js):
                for k in range(abs(i-j),i+j+1):
                    a = np.zeros((16,d,2*k+1))
                    a[P.sls[u],b.sls[v]] = cg(i,j,k)
                    T[k].append((u,v,a.reshape(16*d,-1)))
        # Align physical triplet flavors with the leading entry channels.
        t = np.array([z[0,[P.spans[u]+1 for u in TRIPLETS]] for z in Z])
        c = t.T@crossing(g,axis)@t
        gaps = np.array([PB[u][1]+2 for u in TRIPLETS])*g
        A = c/(gaps[:,None]+gaps[None,:])
        _,_,q = np.linalg.svd(A)
        # Fix singular-vector signs for reproducible starting coordinates.
        q = q * np.sign(q[np.arange(3),np.abs(q).argmax(axis=1)])[:,None]
        self.blocks = []
        ch = [v for v,j in enumerate(b.js) if j==1]
        s0 = [v for v,j in enumerate(b.js) if j==0 and v>0]
        self.offset = {}
        buf = ([],[],[])
        off=0
        n=0
        for k,labels in sorted(T.items()):
            m = len(labels)
            pos = {(u,v):i for i,(u,v,Q) in enumerate(labels)}
            self.offset[k] = (off,m,pos)
            base = np.eye(m)
            if k==1:
                for v,vec in zip(ch,q):
                    e = np.eye(m)[pos[0,v]]
                    f = np.zeros(m)
                    for u,y in zip(TRIPLETS,vec):
                        f[pos[u,0]]=y
                    base += (np.cos(theta)-1)*(np.outer(e,e)+np.outer(f,f))
                    base += np.sin(theta)*(np.outer(f,e)-np.outer(e,f))
            if k==0:
                for v in s0[:1]:
                    u = next(i for i,j in enumerate(P.js) if i>0 and j==0)
                    l,r = pos[0,v],pos[u,0]
                    base[l,l]=base[r,r]=np.cos(theta)
                    base[r,l]=np.sin(theta)
                    base[l,r]=-np.sin(theta)
            pairs = [(a,b1) for a in range(m) for b1 in range(a)
                     if full or labels[b1][0]==0 or labels[a][0]==0]
            pa,pb = [np.array(v,dtype=int) for v in zip(*pairs)] if pairs else ([],[])
            self.blocks.append((k,m,base,slice(n,n+len(pa)),pa,pb,pos))
            n += len(pa)
            # Q_i Q_j^T embeds the entry (i,j) of the reduced unitary.
            Q = np.array([v for u,s,v in labels])
            for l in range(2*k+1):
                X = coo_matrix(Q[:,:,l].T)
                buf[0].append((X.row[:,None]*(16*d)+X.row).ravel())
                buf[1].append((off+X.col[:,None]*m+X.col).ravel())
                buf[2].append((X.data[:,None]*X.data).ravel())
            off += m*m
        rr,cc,vv = map(np.concatenate,buf)
        self.trans = coo_matrix((vv,(rr,cc)),shape=((16*d)**2,off)).tocsr()
        self.n = n
        self.initial = np.zeros(n)
        # First-order amplitude for two neighboring spin-one excitations.
        for k,m,base,sl,pa,pb,pos in self.blocks:
            if k or not len(pa):
                continue
            V = np.zeros((m,m))
            for u,amp in zip(TRIPLETS,A@q.T):
                for v,t in zip(ch,amp):
                    V[pos[u,v],pos[0,0]]=np.sqrt(3)*t/2
            self.initial[sl]=(V-V.T)[pa,pb]

    def __call__(self,x):
        pieces=[]
        aux=[]
        for k,m,base,sl,a,b,pos in self.blocks:
            K=np.zeros((m,m))
            K[a,b]=x.x[sl]
            K[b,a]=-x.x[sl]
            I=np.eye(m)
            R=np.linalg.inv(I-K)
            pieces.append((base@(2*R-I)).ravel())
            aux.append((m,base,sl,a,b,R))
        def pullback(grad):
            z = np.zeros_like(x.x)
            off=0
            for m,base,sl,a,b,R in aux:
                d = grad[off:off+m*m].reshape(m,m)
                L=2*R.T@base.T@d@R.T
                z[sl]=L[a,b]-L[b,a]
                off+=m*m
            return z
        return Node(np.concatenate(pieces),(x,pullback)).const_left(self.trans).shape_to(16*self.d,16*self.d)


def row_data(U,b):
    d = b.d
    M = U.get((slice(None),slice(d))).shape_to(16,d,d)
    K = M.perm(1,2,0).shape_to(d*d,16)
    F = (K@K.T).shape_to(d,d,d,d).perm(0,2,1,3).shape_to(d*d,d*d)
    rho = station(b.trace_basis()@F@b.trace_basis().T,b.tr,b.tr/d)
    R = (b.trace_basis().T@rho.shape_to(-1,1)).shape_to(d,d)
    Y = M.shape_to(-1,d)
    A = (Y@R@Y.T).shape_to(16,d,16,d).perm(0,2,1,3).shape_to(256,d*d)
    W = M.perm(0,2,1).shape_to(-1,d)
    B = (W@W.T).shape_to(16,d,16,d).perm(0,2,1,3).shape_to(256,d*d)
    X = P.zero@A
    Z2 = P.zero@B
    r = (A@np.eye(d).reshape(-1,1)).shape_to(16,16)
    G = X@Z2.T
    cells = [G.get((s,s)) for s in P.sel]
    return r,cells


def pair_map_setup(b):
    """Select a nonzero Clebsch-Gordan component for each reduced channel."""
    out = []
    for ko,no in enumerate(b.n):
        links=[]
        for ki,ni in enumerate(b.n):
            pieces=[]
            for kp,np_ in enumerate(P.n):
                if not abs(ki-kp)<=ko<=ki+kp:
                    continue
                ms = np.arange(-min(ki,kp),min(ki,kp)+1)
                vals = cg(ki,kp,ko)[ki-ms,kp+ms,ko]
                i = np.argmax(abs(vals))
                m,c = ms[i],vals[i]
                L,R = b.C[ki][:,:,ki-m],P.C[kp][:,:,kp+m]
                S = coo_matrix(np.kron(L,R)/c).tocsr()
                pieces.append((kp,(-1.)**(ki+kp-ko),S))
            links.append(pieces)
        out.append(links)
    return out


def pair_map(raw,b,links,pcells):
    rows=[]
    for ko,(no,klinks) in enumerate(zip(b.n,links)):
        row=[]
        F = raw.get(b.sel[ko]).shape_to(no,-1)
        for ki,(ni,pieces) in enumerate(zip(b.n,klinks)):
            M=0.
            for kp,sign,S in pieces:
                a = F.T.const_left(S).T.shape_to(no*ni,-1)
                M = M + sign*((a@pcells[kp])@a.T)
            row.append(M.shape_to(no,ni,no,ni).perm(0,2,1,3).shape_to(no*no,ni*ni))
        rows.append(cat(row,1))
    return cat(rows,0)


def adjoint(U,obs,d):
    z = U.T@(obs@U)
    return z.shape_to(len(obs),16,d,16,d).perm(0,2,4,1,3).shape_to(len(obs),d*d,256)


def density(b,x):
    return x.const_left(b.embed).shape_to(b.d*b.d,b.d*b.d)


class Grid:
    def __init__(self,h=(0,1,1),v=(0,1,1),g=G,theta=1.35):
        self.g = g
        self.h = Basis(h)
        self.v = b = Basis(v)
        self.H = Gate(self.h,0,np.pi/2,False,g)
        self.V = Gate(b,1,theta,True,g)
        self.theta = theta
        self.initial = np.r_[self.H.initial,self.V.initial]
        self.links = pair_map_setup(b)
        d = b.d
        self.obs = np.kron(np.eye(16),b.zero.reshape(-1,d,d))
        self.local = np.kron(np.concatenate((Z,HP[None])),np.eye(d))
        self.J = np.stack([crossing(g,t) for t in (0,1)])
        self.num=0

    def forward(self,x,inspect=False):
        h = self.H(x.get(slice(self.H.n)))
        U = self.V(x.get(slice(self.H.n,None)))
        r,Pc = row_data(h,self.h)
        b = self.v
        d = b.d
        F = adjoint(U,self.obs,d)
        M = pair_map(F,b,self.links,Pc)
        S = station(M,b.tr2,b.tr2/(d*d))
        sigma = density(b,S)
        gamma = density(P,cat([q.flat() for q in Pc]))
        # Trace one memory out of the correlated stationary pair.
        R = (sigma@np.eye(d).reshape(-1,1)).shape_to(d,d)
        Q = adjoint(U,self.local,d)
        cur = Q.get(slice(4)).shape_to(4*d*d,256)
        Ez = (cur@r.shape_to(-1,1)).shape_to(4,d*d)
        onsite = (Q.get(4)@r.shape_to(-1,1)).shape_to(1,-1)@R.shape_to(-1,1)
        X = U@kron(r,R)@U.T
        vertical = Z.reshape(4,256)@X.shape_to(16,d,16,d).perm(0,2,1,3).shape_to(256,d*d)
        iv = vertical@Ez.T
        # Contract the two incoming physical cells and the pair memories.
        Y = (cur@gamma).shape_to(4,d*d,256).perm(0,2,1).shape_to(4,-1)
        Y2 = (cur.shape_to(4,d*d,256).perm(0,2,1)@sigma.T).shape_to(4,-1)
        ih = Y@Y2.T
        e0 = onsite.sum()*self.g
        ex = (ih*self.J[0]).sum()*3.
        ey = (iv*self.J[1]).sum()*3.
        if inspect:
            return locals()
        coeffs = [(ih.x,iv.x)[i]*3. for i in range(2)]
        self.ds = float(onsite.x.item()+sum(np.sum(c*(crossing(1.,i)-crossing(0.,i))) for i,c in enumerate(coeffs)))
        self.parts = tuple(float(v.x) for v in (e0,ex,ey))
        self.cross = self.g+(-1.5-sum(self.parts))/self.ds
        return e0+ex+ey

    def value(self,y):
        self.num+=1
        x = Node(y)
        E = self.forward(x)
        E.backward()
        return float(E.x),x.dx

    def report(self,y,tag):
        E,g=self.value(y)
        print(tag,"n",self.num,"energy/spin %.10f"%(E/4),"cross %.9f"%self.cross,
              "parts",tuple(round(v,7) for v in self.parts),"|g| %.5g"%np.linalg.norm(g),flush=True)

    def fit(self,y,it=100,echo=10,wall=24,save=None):
        start = time.monotonic()
        count=[0]
        record=[y.copy()]
        def cb(z):
            count[0]+=1
            record[0]=z.copy()
            if echo and count[0]%echo==0:
                self.report(z,"it %d %.3fs"%(count[0],time.monotonic()-start))
            if time.monotonic()-start>wall:
                raise StopIteration
        res=minimize(self.value,y,jac=True,method="L-BFGS-B",callback=cb,
                     options={'maxiter':it,'ftol':1.e-13,'gtol':1.e-8,'maxcor':30,'maxls':30})
        self.report(res.x,"last it %d %.3fs"%(res.nit,time.monotonic()-start))
        print(res.message,flush=True)
        if save:
            np.save(save,res.x)
        return res.x

    def check(self,y):
        loc = self.forward(Node(y),True)
        h,U,r,F,M,S,sigma,gamma,R,Q,ih,iv = [loc[a].x for a in
             ['h','U','r','F','M','S','sigma','gamma','R','Q','ih','iv']]
        d = self.v.d
        for v in (h,U):
            np.testing.assert_allclose(v.T@v,np.eye(len(v)),atol=1.e-12)
        for a in (r,R,gamma.reshape(16,16,16,16).transpose(0,2,1,3).reshape(256,256),
                  sigma.reshape(d,d,d,d).transpose(0,2,1,3).reshape(d*d,d*d)):
            np.testing.assert_allclose(a,a.T,atol=1.e-12)
            assert np.linalg.eigvalsh(a)[0]>-1.e-10 and abs(np.trace(a)-1)<1.e-11
        np.testing.assert_allclose(gamma@np.eye(16).ravel(),r.ravel(),atol=1.e-12)
        np.testing.assert_allclose(self.v.tr2@M,self.v.tr2,atol=1.e-12)
        # Full pair update without reducing the magnetic sectors.
        A=U.reshape(16,d,16,d).transpose(1,3,2,0).reshape(-1,16)
        B=(A@A.T).reshape(d,d,16,d,d,16).transpose(0,3,1,4,2,5).reshape(d**4,256)
        C=((B@gamma)@B.T).reshape(d*d,d*d,d*d,d*d).transpose(0,2,1,3).reshape(d**4,d**4)
        res=np.max(abs((C@sigma.ravel()).reshape(d*d,d*d)-sigma))
        assert res<2.e-11,res
        ev=np.sort(abs(np.linalg.eigvals(M)))[-2:]
        print("orthogonality, covariance and density checks passed", "full pair fixed residual",res,
              "invariant spectrum edge",ev,"memory correlation norm",np.linalg.norm(sigma-np.outer(R.ravel(),R.ravel())),flush=True)
        rng = np.random.default_rng(42)
        dy = rng.normal(size=len(y))
        dy/=np.linalg.norm(dy)
        z = 1.e-5
        t = (self.value(y+z*dy)[0]-self.value(y-z*dy)[0])/(2*z)
        a=self.value(y)[1]@dy
        print("gradient",a,"finite difference",t,"difference",abs(t-a),flush=True)
        assert abs(t-a)<1.e-7


def parse_basis(s):
    return tuple(map(int,s))


if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--h',type=parse_basis,default=(0,1,1))
    a.add_argument('--v',type=parse_basis,default=(0,1,1))
    a.add_argument('--theta',type=float,default=1.35)
    a.add_argument('--g',type=float,default=.675)
    a.add_argument('--iters',type=int,default=100)
    a.add_argument('--echo',type=int,default=10)
    a.add_argument('--wall',type=float,default=24)
    a.add_argument('--save')
    a.add_argument('--load')
    a.add_argument('--check',action='store_true')
    a.add_argument('--noise',type=float,default=0)
    a.add_argument('--seed',type=int,default=1)
    p=a.parse_args()
    start=time.monotonic()
    m=Grid(h=p.h,v=p.v,g=p.g,theta=p.theta)
    print('build',round(time.monotonic()-start,3),'params',m.H.n,m.V.n,flush=True)
    y=np.load(p.load) if p.load else m.initial.copy()
    if p.noise:
        y+=p.noise*np.random.default_rng(p.seed).normal(size=len(y))
    m.report(y,"initial")
    if p.check:
        m.check(y)
    if p.iters:
        z=m.fit(y,it=p.iters,echo=p.echo,wall=p.wall,save=p.save)
        if p.check:
            m.check(z)
