"""Fit SU(2)-symmetric, stationary plaquette isometries. Diagnostic floats only."""
import argparse
from functools import lru_cache
import time
import numpy as np
from scipy.sparse import coo_matrix
from scipy.optimize import minimize
from plaquettes import H0, G, SPINS, crossing


@lru_cache(None)
def cg(i, j, k):
    """Couple spin i and j to spin k in descending magnetic order."""
    assert abs(i-j) <= k <= i+j
    z = np.zeros((2*i+1,2*j+1,2*k+1))
    n = i+j-k
    z[0,n,0] = 1.
    for a in range(1,n+1):
        b = n-a
        z[a,b,0] = -z[a-1,b+1,0]*np.sqrt((b+1)*(2*j-b)/(a*(2*i-a+1)))
    z /= np.linalg.norm(z)
    for m in range(2*k):
        for l,s in enumerate((i,j)):
            for a in range(2*s):
                if l == 0:
                    z[a+1,:,m+1] += z[a,:,m]*np.sqrt((a+1)*(2*s-a))
                else:
                    z[:,a+1,m+1] += z[:,a,m]*np.sqrt((a+1)*(2*s-a))
        z[:,:,m+1] /= np.sqrt((m+1)*(2*k-m))
    zz = z.reshape(-1,2*k+1)
    np.testing.assert_allclose(zz.T@zz,np.eye(2*k+1),atol=2.e-13)
    return z


def blocks(mults):
    start = np.r_[0,np.cumsum([2*j+1 for j in mults])]
    d = start[-1]
    reps = []
    for ai,i in enumerate(mults):
        for bi,j in enumerate(mults):
            for k in range(abs(i-j),i+j+1):
                v = np.zeros((d,d,2*k+1))
                v[start[ai]:start[ai+1],start[bi]:start[bi+1],:] = cg(i,j,k)
                reps.append((k,ai,bi,v.reshape(d*d,-1)))
    return reps


def physical_basis():
    # Couple the two opposite corners of the square first.
    pair = np.array([[0,1,0,0],[1/np.sqrt(2),0,1/np.sqrt(2),0],
                     [-1/np.sqrt(2),0,1/np.sqrt(2),0],[0,0,0,1]])
    basis = np.kron(pair,pair).reshape(2,2,2,2,16).transpose(0,2,3,1,4).reshape(16,16)
    p = []
    for k, i, j, v in blocks((0,1)):
        c = basis@v
        en = (k*(k+1)-i*(i+1)-j*(j+1))/2
        np.testing.assert_allclose(H0@c,c*en,atol=1.e-13)
        p.append((k,en,c))
    return sorted(p,key=lambda x:x[1])


class Model:
    def __init__(self,f=1,g=G):
        self.f = f
        self.d = d = 1+3*f
        self.g = g
        self.channels = np.repeat(np.arange(1+f), [1]+[3]*f)
        self.J = np.stack([crossing(g,j) for j in range(2)])
        p = physical_basis()
        self.v = v = blocks([0]+[1]*f)
        self.rows = rows = []
        buf = ([],[],[])
        for a, (i,_,_,vin) in enumerate(v):
            for b,(j,_,_,vout) in enumerate(v):
                for k0,(k,en,phys) in enumerate(p):
                    if abs(j-k)>i or j+k<i:
                        continue
                    # Entries (physical spin, input pair, output pair).
                    arr = np.einsum('pa,ib,oc,acb->pio',phys,vin,vout,cg(k,j,i),
                                    optimize=True) / np.sqrt(2*i+1)
                    idx = np.flatnonzero(abs(arr.ravel())>1e-14).astype('i')
                    buf[0].append(idx)
                    buf[1].append(np.full(len(idx),len(rows),dtype='i'))
                    buf[2].append(arr.ravel()[idx])
                    rows.append((a,b,k0,en))
        A, B, V = map(np.concatenate,buf)
        self.map = coo_matrix((V,(A,B)),shape=(16*d**4,len(rows))).tocsr()
        self.mapT = self.map.T.tocsr()
        self.N = len(rows)
        self.e = np.array([en*g for a,b,k,en in rows])
        self.grid = grid = np.full((len(v),len(v),len(p)),-1,int)
        for l,(a,b,k,en) in enumerate(rows):
            grid[a,b,k] = l
        self.cset = []
        oks = ([],[],[])
        for h,gg in enumerate((grid,grid.swapaxes(0,1))):
            for a,(i,l,r,_) in enumerate(v):
                for b in range(a+1):
                    if v[b][0]!=i or (h and a==b==0):
                        continue
                    x = gg[a].ravel()
                    y = gg[b].ravel()
                    ok = (x>=0) & (y>=0)
                    oks[0].extend(x[ok])
                    oks[1].extend(y[ok])
                    oks[2].extend([len(self.cset)] * int(ok.sum()))
                    self.cset.append((int(a==b)*(2*i+1),l,r))
        self.ia, self.ib, self.ic = [np.array(z) for z in oks]
        self.cc, self.cl, self.cr = np.array(self.cset).T
        self.m = len(self.cc)
        self.num = 0

    def params(self,y):
        q = y[self.N:]
        return np.r_[1.-3*np.sum(q*q),q*q],np.vstack((-6*q,np.diag(2*q)))

    def start(self,seed=1,scale=.163,noise=.025):
        rng = np.random.default_rng(seed)
        y = np.zeros(self.N+self.f)
        y[self.N:] = scale
        r,_ = self.params(y)
        for a,(j,l,k,_) in enumerate(self.v):
            y[self.grid[a,a,0]] = np.sqrt((2*j+1)*r[l]*r[k]) * rng.choice([-1,1])
        y[:self.N] += rng.normal(size=self.N)*noise/np.sqrt(self.N)
        return y

    def cons(self,y):
        r,dr = self.params(y)
        return (np.bincount(self.ic,y[self.ia]*y[self.ib],minlength=self.m)
                -self.cc*r[self.cl]*r[self.cr])

    def jac(self,y):
        r,dr = self.params(y)
        K = self.N+self.f
        ix1, ix2 = self.ic*K+self.ia, self.ic*K+self.ib
        J = (np.bincount(ix1,y[self.ib],minlength=K*self.m)
             +np.bincount(ix2,y[self.ia],minlength=K*self.m)).reshape(self.m,K)
        J[:,self.N:] = -self.cc[:,None]*(dr[self.cl]*r[self.cr,None]+r[self.cl,None]*dr[self.cr])
        return J

    def tensor(self,y):
        return (self.map@y[:self.N]).reshape([16]+[self.d]*4)

    def value(self,y,details=False):
        self.num += 1
        x = y[:self.N]
        r, dr = self.params(y)
        if np.min(r)<1.e-9:
            raise ValueError("invalid probability")
        t = self.tensor(y)
        dt = np.zeros_like(t)
        gw = np.zeros(self.d)
        w = 1./np.sqrt(r[self.channels])
        si = np.outer(w,w)
        energies = []
        for l in range(2):
            u = np.moveaxis(t,1+l,1).reshape(16,self.d,-1)
            v = np.moveaxis(t,3+l,1).reshape(16,self.d,-1)
            # Spin-dressed half-bond moments on west/south and east/north.
            U = (u@u.swapaxes(1,2)).reshape(16,-1)
            V = (v@v.swapaxes(1,2)).reshape(16,-1)
            M,N = SPINS@U, SPINS@V
            GM = 3*(self.J[l].T@N)
            GN = 3*(self.J[l]@M)
            z = (M*GM).sum(axis=0).reshape(self.d,self.d)
            energies.append(np.sum(z*si))
            gw += (z+z.T)@w
            for b,du,h in ((u,GM,1+l),(v,GN,3+l)):
                tmp = 2*(SPINS.T@(du*si.reshape(1,-1))).reshape(16,self.d,self.d)@b
                dt += np.moveaxis(tmp.reshape(t.shape),1,h)
        dx = 2*self.e*x+self.mapT@dt.ravel()
        dq = (-.5*gw*w**3)@dr[self.channels]
        onsite = x@(self.e*x)
        if details:
            return onsite, *energies
        return onsite+sum(energies), np.r_[dx,dq]

    def controls(self,y):
        rng = np.random.default_rng(9327)
        dy = rng.normal(size=len(y))
        dy /= np.linalg.norm(dy)
        z = 1e-6
        ep, em = self.value(y+z*dy)[0],self.value(y-z*dy)[0]
        de = abs((ep-em)/(2*z)-dy@self.value(y)[1])
        dc = np.linalg.norm((self.cons(y+z*dy)-self.cons(y-z*dy))/(2*z)-self.jac(y)@dy)
        assert de < 1.e-7 and dc<1.e-7
        np.testing.assert_allclose((self.mapT@self.map).toarray(),np.eye(self.N),atol=1.e-12)
        y0 = self.start(noise=0.)
        assert np.max(abs(self.cons(y0)))<1.e-12
        np.testing.assert_allclose(self.value(y0,True),[-2*self.g,0.,0.],atol=1.e-12)
        y0[0] *= .95
        assert np.max(abs(self.cons(y0)))>1.e-4
        print("derivative checks",de,dc,"product square passed, altered tensor rejected")

    def report(self,y,tag):
        sub = self.value(y,True)
        ratio = sum(sub)-self.g*sum(self.energy_slope(y))
        slope = sum(self.energy_slope(y))
        res = np.max(abs(self.cons(y)))
        print(tag,"d",self.d,"e/spin %.10f"%(sum(sub)/4),"crossing %.9f"%((-1.5-ratio)/slope),
              "residual %.4g"%res,"q",y[self.N:],"E",tuple(round(x,8) for x in sub),"n",self.num,flush=True)

    def energy_slope(self,y):
        J = self.J
        self.J = np.stack([crossing(1.,l)-crossing(0.,l) for l in range(2)])
        a,b,c = self.value(y,True)
        self.J = J
        return a/self.g,b,c

    def slsqp(self,y,tol=1.e-10,it=300):
        c = {'type':'eq','fun':self.cons,'jac':self.jac}
        res = minimize(self.value,y,jac=True,constraints=[c],method='SLSQP',
                       bounds=[(None,None)]*self.N+[(.01,.37/np.sqrt(self.f))]*self.f,
                       options={'maxiter':it,'ftol':tol})
        self.report(res.x,str(res.message)+" it "+str(res.nit))
        return res.x


if __name__ == '__main__':
    opt = argparse.ArgumentParser()
    opt.add_argument('--flavors',type=int,default=1)
    opt.add_argument('--seed',type=int,default=1)
    opt.add_argument('--repeat',type=int,default=1)
    opt.add_argument('--iters',type=int,default=300)
    opt.add_argument('--save')
    opt.add_argument('--control',action='store_true')
    a = opt.parse_args()
    start = time.monotonic()
    model = Model(a.flavors)
    print("model",model.N,model.m,model.map.nnz,"build",time.monotonic()-start,flush=True)
    if a.control:
        model.controls(model.start())
    for seed in range(a.seed,a.seed+a.repeat):
        y = model.start(seed,noise=.1)
        if a.iters:
            y = model.slsqp(y,it=a.iters)
            if a.save:
                np.save(a.save,y)
        print("elapsed",time.monotonic()-start,flush=True)
