"""Compute only the charge-conserving entries of local double tensors."""
from math import sqrt
from itertools import product
from functools import lru_cache
from fractions import Fraction as F
import numpy as np
from model import emit,levels

def norm(x):return float(np.linalg.norm(x))
def size(x):return sqrt(sum(float(np.vdot(a,a)) for a in x.values()))
def project(x,u,j):
    y=np.moveaxis(x,j,0)
    y-=np.einsum('i,...->i...',u,np.einsum('i,i...->...',u,y))
@lru_cache(None)
def legs(mask):return tuple(i for i in range(4) if mask>>i&1)
sign=(1,1,-1,-1)

class Blocks:
    def __init__(self,env,js):
        self.W=env['W']
        self.m,self.bins,self.flip,self.phase=map(np.asarray,levels(js))
        self.d=d=len(self.m)
        self.a=1.-2.**-24
        assert np.array_equal(self.m,env['m']) and np.array_equal(self.bins,env['B'])
        self.ar=range(-2*max(js),2*max(js)+1)
        self.idx={q:np.flatnonzero(np.subtract.outer(self.m,self.m).ravel()==q) for q in self.ar}
        assert max(map(len,self.idx.values()))<=83
        assert sum(len(x)**2 for x in self.idx.values())<=17011
        self.contact=env['contact']
        s=env['s']
        self.s=np.asarray(s,float)
        self.w=np.sqrt(self.bins)
        self.gauge=self.w/np.sqrt(self.s)
        self.e=np.diag(self.s).ravel()
        rc,iz,_,tau,ih,ib,im=env['single']()
        assert 0<tau<F(1,10**7)
        for r in rc:
            dist=sum((r[a]/tau-(s[a//d]**2/self.bins[a//d].item() if a%(d+1)==0 else F(0)))**2*env['D'][a] for a in range(d*d))
            assert dist<F(1,10**6)
        sd=np.sqrt(np.array(env['D'],float))
        self.iu=sd*np.array(env['u'],float)/float(env['S'])
        self.iz=sd*np.array(iz,float)
        self.im=sd*np.array(im,float)
        self.ib=np.array(ib,float)
        self.isp=np.array([[env['spin'](a,i)*.5 for i in range(16)] for a in range(4)])
        self.iI=eye=np.eye(16)
        self.iH=float(env['g'])*(sum(eye[[env['swap'](q,a,b) for q in range(16)]]
                 for a,b in ((0,1),(2,3),(0,2),(1,3)))*.5-eye)-float(ih)*eye
        assert norm(self.iu)<.499 and max(norm(x) for z in self.iz for x in z)<.5
        assert max(abs(self.ib))<.5 and norm(self.iH)<6 and max(abs(self.iH).sum(1))<3
        self.K=self.openket(15).reshape(16,-1)
        self.T={mask:self.local(mask) for mask in range(15) if mask.bit_count()>=2}
        assert all(size(x)<5 for x in self.T.values())
        self.caps()

    def openket(self,mask):
        X=self.W.astype(float)*2.**-59
        for j in range(4):
            np.moveaxis(X,j+1,-1)[:]*=self.gauge if mask>>j&1 else self.w
        assert norm(X)<7
        return X

    @lru_cache(8)
    def indices(self,sg):
        # The ket and bra have equal magnetic weight. Number each square
        # submatrix, then gather each allowed double-index tuple once.
        n=len(sg)
        d=self.d
        wt=sum(np.ix_(*(s*self.m for s in sg))).ravel()
        groups=[]
        offsets=np.empty(len(wt),np.int32)
        within=offsets.copy()
        total=0
        for z in np.unique(wt):
            ids=np.flatnonzero(wt==z)
            groups.append(ids)
            within[ids]=np.arange(len(ids))
            offsets[ids]=total+len(ids)*within[ids]
            total+=len(ids)**2
        assert total<2**24
        out={}
        for q in product(self.ar,repeat=n):
            if sum(q):continue
            vals=[self.idx[a*b].astype(np.int32) for a,b in zip(sg,q)]
            def flat(ket):
                return sum(v*d**(n-1-i) for i,v in enumerate(np.ix_(*(
                    t//d if ket else t%d for t in vals))))
            i,j=flat(True),flat(False)
            assert np.array_equal(wt[i],wt[j])
            out[q]=offsets[i]+within[j]
        assert sum(k.size for k in out.values())==total
        return groups,total,out

    def raw(self,X,Y,L):
        groups,total,ix=self.indices(tuple(sign[j] for j in L))
        data=np.empty(total)
        t=0
        for ids in groups:
            n=len(ids)
            P=X[:,ids]
            Q=P if X is Y else Y[:,ids]
            data[t:t+n*n].reshape(n,n)[:]=self.a*(P.T@Q)
            t+=n*n
        assert t==total
        return {q:data[where] for q,where in ix.items()}

    def field(self,mask,X):
        d=self.d
        Y=(self.iH@X.reshape(16,-1)).reshape(X.shape)
        for f in legs(15^mask):
            A=self.iu[f^2]+self.isp.T@self.im[f]
            A=A.reshape(16,d,d)/np.sqrt(np.outer(self.s,self.s))
            L=np.moveaxis(X,1+f,1)
            np.moveaxis(Y,1+f,1)[:]+=(A@L.reshape(16,d,-1)).reshape(L.shape)-self.ib[f]*L
        return Y

    def local(self,mask,z=None,k=None):
        L=legs(mask)
        h=len(L)
        X=self.openket(mask)
        if z is None:Y=X
        elif z==-1:Y=self.field(mask,X)
        elif z==-2:Y=(self.iH@X.reshape(16,-1)).reshape(X.shape)
        else:Y=self.isp[z,:,None,None,None,None]*X
        def mat(v):
            return np.moveaxis(v,[i+1 for i in L],range(5-h,5)).reshape(-1,self.d**h)
        P=mat(X)
        ans=self.raw(P,P if Y is X else mat(Y),L)
        for q,V in ans.items():
            for i in range(h):
                if not q[i] and i!=k:project(V,self.e[self.idx[0]],i)
        return ans

    def single_input(self,seq,op,v):
        d=self.d
        F=self.K.reshape((16,)+(d,)*4).transpose([0]+seq).reshape(16,d,d**3)
        J=(op@F.reshape(16,-1)).reshape(F.shape)
        P=np.zeros(d*d)
        P[self.idx[0]]=v
        return self.raw(F.reshape(16*d,-1),(P.reshape(d,d)@J).reshape(16*d,-1),
                        tuple(t-1 for t in seq[1:]))

    def caps(self):
        a=self.a
        gram=self.K@self.K.T
        def sq(op):return a*a*float(np.trace(gram@op@gram@op))
        def upper(t):
            assert -.002<t<2**12
            return sqrt(max(0,t)+.002)
        self.f0=upper(sq(self.iI)-a*a*norm(self.openket(0))**4-sum(size(t)**2 for t in self.T.values()))
        self.fH=upper(sq(self.iH)-sum(size(self.local(mask,-2))**2 for mask in self.T))
        self.fP=max(size(self.T[15^(1<<j)]) for j in range(4))+1.e-5
        self.fZ=max(upper(sq(np.diag(self.isp[z])))+self.fP*(norm(self.iz[j,z])+1e-7)
                    for j in range(4) for z,_,_ in self.contact(j))
        emit('caps',f0=self.f0,fH=self.fH,fP=self.fP,fZ=self.fZ,open_norm=norm(self.K),
             sectors=list(map(len,self.idx.values())),response=norm(self.iu))

    def cap4(self,mark):
        if mark is None:return self.f0
        if mark==-1:return self.fH
        if mark[1]==-3:return self.fP
        if mark[1]==-4:return self.f0*.5
        return self.fZ

    @lru_cache(4)
    def leaf(self,m,j,z):
        L=legs(m)
        leg=L[j]
        zero=self.idx[0]
        def remove(q):return q[:j]+q[j+1:]
        if z is None:Y,r=self.T[m],4.e-10
        elif z==-1:Y,r=self.local(m,-1),4.e-8
        elif z==-3:
            T=self.T.get(m^(1<<leg))
            if T is None:
                assert len(L)==2
                T={(0,):np.zeros(len(zero))}
            Y={q[:j]+(0,)+q[j:]:np.expand_dims(A,j) for q,A in T.items()}
            r=4.e-10
        elif z==-4:
            Y={q:np.expand_dims(np.einsum('i,i...->...',self.iu[leg^2,zero],np.moveaxis(A,j,0)),j)
               for q,A in self.T[m].items() if q[j]==0}
            r=1.e-9
        else:
            assert 0<=z<4
            Y=self.local(m,z,j)
            if len(L)==3:
                for q,A in Y.items():
                    if not q[j]:
                        B=self.T[m^(1<<leg)][remove(q)]
                        A-=np.moveaxis(B[...,None]*self.iz[leg,z,zero],-1,j)
            r=2.e-9
        return Y,1.000001*size(Y),r
