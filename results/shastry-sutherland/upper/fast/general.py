"""One-leg canonical PEPS with arbitrary integer-spin virtual multiplets."""
import argparse
from functools import lru_cache
from itertools import product
import time
import numpy as np
from scipy.sparse import coo_matrix,eye,vstack
from causal import Model,cg,physical_basis
from plaquettes import SPINS,G,crossing
from optimize import fit


@lru_cache(None)
def angular(a,b,c,d):
    res=[]
    for i in range(abs(a-b),a+b+1):
        for j in range(abs(c-d),c+d+1):
            for p,(k,en,Q) in enumerate(physical_basis()):
                if not abs(j-k)<=i<=j+k:
                    continue
                V=np.einsum('pk,abi,cdj,kji->pabcd',Q,cg(a,b,i),cg(c,d,j),
                            cg(k,j,i),optimize=True)/np.sqrt(2*i+1)
                ii=np.stack(np.nonzero(abs(V)>1.e-13))
                z=V[tuple(ii)]
                res.append((i,j,p,en,ii.astype('i'),z))
    return res


class General(Model):
    def __init__(self,js=(0,1,1,1,0),g=G,freeze=False):
        self.js=js
        self.f=f=len(js)-1
        self.g=g
        self.J=np.stack([crossing(g,i) for i in range(2)])
        self.sizes=2*np.array(js)+1
        self.sp=np.r_[0,np.cumsum(self.sizes)]
        self.channels=np.repeat(np.arange(len(js)),self.sizes)
        self.d=d=len(self.channels)
        self.index={}
        self.num=0
        rr=[];vv=[];cc=[];ene=[]
        bases=np.array([d**k for k in range(4,-1,-1)],dtype='i')
        n=0
        for legs in product(range(f+1),repeat=4):
            ofs=sum(int(self.sp[z])*int(b) for z,b in zip(legs,bases[1:]))
            for i,j,p,en,ii,val in angular(*(js[a] for a in legs)):
                self.index[(legs,i,j,p)]=n
                rr.append(ofs+bases@ii)
                cc.append(np.full(len(val),n,dtype='i'))
                vv.append(val)
                ene.append(en*g)
                n+=1
        self.N=n
        self.e=np.array(ene)
        self.map=coo_matrix((np.concatenate(vv),(np.concatenate(rr),np.concatenate(cc))),
                            shape=(16*d**4,n)).tocsr()
        del rr,vv,cc
        self.mapT=self.map.T.tocsr()
        if freeze:
            return
        grid=np.arange(self.map.shape[0]).reshape([16]+[d]*4)
        ops=[eye(self.N,format='csr')]
        inds=[-1]
        for k in range(4):
            W=[self.map[np.take(grid,u,axis=k+1).ravel()] for u in self.sp[:-1]]
            for i,A in enumerate(W):
                for j,B in enumerate(W[:i+1]):
                    if js[i]!=js[j] or i==j==0:
                        continue
                    M=A.T@B
                    M.data[abs(M.data)<1.e-13]=0.
                    M.eliminate_zeros()
                    ops.append((M+M.T)*.5)
                    inds.append(i-1 if i==j else -1)
        self.O=vstack(ops).tocsr()
        self.inds=np.array(inds)
        self.m=len(ops)
        self.C=np.eye(f+1)[self.inds,:-1]

    def params(self,y):
        q=y[self.N:]
        n=self.sizes[1:]
        return np.r_[1.-np.sum(n*q*q),q*q],np.vstack((-2*n*q,np.diag(2*q)))

    def cons(self,y):
        if not hasattr(self,'O'):
            raw=self.tensor(y)
            r=self.params(y)[0][self.channels]
            parts=[np.array([np.sum(raw*raw)-1.])]
            for j in range(1,5):
                M=np.moveaxis(raw,j,0).reshape(self.d,-1)
                parts.append((M@M.T-np.diag(r)).ravel())
            return np.concatenate(parts)
        x,q=y[:self.N],y[self.N:]
        v=(self.O@x).reshape(self.m,self.N)@x-self.C@(q*q)
        v[0]-=1
        return v

    def jac(self,y):
        return np.c_[2*(self.O@y[:self.N]).reshape(self.m,self.N),-2*self.C*y[self.N:]]

    def start(self,scale=1.25,seed=1,noise=.0002):
        p=physical_basis()
        phys=[i for i,(k,e,M) in enumerate(p) if k==1]
        T=np.array([SPINS@(p[0][2][:,0]*p[i][2][:,1]) for i in phys]).T
        e=self.g*np.array([2+p[i][1] for i in phys])
        x=np.zeros(self.N+self.f)
        for axis in range(2):
            c=T.T@self.J[axis]@T
            L,d,R=np.linalg.svd(c/(e[:,None]+e[None,:]))
            for a,t in enumerate([t for t,k in enumerate(self.js) if k==1]):
                w=max(d[a]*scale,.01)
                for k in range(3):
                    legs=[0]*4
                    legs[axis]=t
                    x[self.index[(tuple(legs),1,0,phys[k])]]=np.sqrt(3)*w*R[a,k]
                    legs[axis]=0
                    legs[axis+2]=t
                    x[self.index[(tuple(legs),0,1,phys[k])]]=np.sqrt(3)*w*L[k,a]
                x[self.N+t-1]=w
        for t,j in enumerate(self.js):
            if not t or j==1:
                continue
            w=.012
            pk=next(i for i,(k,e,M) in enumerate(p) if k==j and i>0)
            for a in range(4):
                l=[0]*4; l[a]=t
                key=(tuple(l),j if a<2 else 0,j if a>=2 else 0,pk)
                x[self.index[key]]=w*np.sqrt(2*j+1)
            x[self.N+t-1]=w
        x[0]=np.sqrt(1-np.sum(x[:self.N]**2))
        assert np.max(abs(self.cons(x)))<1.e-12
        x[:self.N]+=np.random.default_rng(seed).normal(size=self.N)*noise/np.sqrt(self.N)
        return x


if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--js',type=lambda s:tuple(map(int,s)),default=(0,1,1,1,0))
    a.add_argument('--iters',type=int,default=80)
    a.add_argument('--save')
    a.add_argument('--load')
    a.add_argument('--g',type=float,default=.675)
    a.add_argument('--wall',type=float,default=18)
    p=a.parse_args()
    tic=time.monotonic()
    m=General(p.js,p.g)
    y=m.start() if not p.load else np.load(p.load)
    print('build',time.monotonic()-tic,m.N,m.m,m.map.nnz,m.O.nnz,flush=True)
    print('Loop-free tree objective only.')
    z=fit(m,y,it=p.iters,tol=2.e-7,echo=15,wall=p.wall)
    if p.save:
        np.save(p.save,z)
