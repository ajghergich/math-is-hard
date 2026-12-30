"""Stream the angular four-wire tensor a single swap-rotation sign at a time."""
from action20 import *
from math import sqrt
from types import SimpleNamespace
SIG=(1,-1)
def spins(a):return a[0]
def parity(a):return a[1]

class Signed:
    def __init__(self,b):
        self.b=b
        self.rot={}
        self.dim={}
        self.coord={}
        self.U={}
        self.sector={}
        self.labels=()
        for j in b.r:
            pairs=b.space.pairs[j]
            T=(-1)**j*b.space.tr[j,0]
            n=len(pairs)
            blocks=[]
            for s in SIG:
                rows=[]
                for i,(x,y) in enumerate(pairs):
                    if x>y:continue
                    v=np.zeros(n,dtype=np.int64)
                    v[i]=1
                    if x==y:
                        if int(T[i,i])!=s:continue
                    else:
                        k=pairs.index((y,x))
                        v[k]=s*int(T[k,i])
                    rows.append(v)
                if not rows:continue
                A=np.stack(rows)
                assert np.array_equal(A@T,s*A)
                blocks.append(A)
                f=np.sum(A*A,axis=1)
                self.rot[j,s]=A/np.sqrt(f[:,None])
                self.dim[j,s]=len(A)
                self.labels+=((j,s),)
            C=np.vstack(blocks)
            assert C.shape==(n,n) and np.array_equal(C@C.T,np.diag((C*C).sum(axis=1)))
        for m,s in product(b.weights,SIG):
            box={}
            n=0
            for x in self.labels:
                j,t=x
                if t!=s or j<abs(m):continue
                box[x]=slice(n,n+self.dim[x])
                n+=self.dim[x]
            self.coord[m,s]=box
            for i in range(4):
                self.U[i,m,s]=(np.vstack([self.rot[x]@b.U[i,m][b.col[m][x[0]]] for x in box])
                               if n else np.zeros((0,len(b.U[i,m]))))
        for s in SIG:
            sector=self.sector[s]=SimpleNamespace(dim=self.dim,r=self.labels,J=b.J,pair={},size={})
            for J in b.J:
                box=sector.pair[J]={}
                n=0
                for x,y in product(self.labels,repeat=2):
                    if x[1]*y[1]!=s or not r.legal(x[0],y[0],J):continue
                    k=self.dim[x]*self.dim[y]
                    box[x,y]=slice(n,n+k)
                    n+=k
                sector.size[J]=n
        for J in b.J:assert sum(self.sector[s].size[J] for s in SIG)==b.size[J]
        if b.d==20:
            assert list(self.sector[1].size.values())==[2118,4758,4852,3063,1377,404,86,9,1]
            assert list(self.sector[-1].size.values())==[2002,4848,4762,3104,1336,414,76,10,0]

    def low(self,T):
        D={}
        for tags,X in T.items():
            for flags in product(SIG,repeat=len(tags)):
                if np.prod(flags)!=1:continue
                key=tuple(zip(tags,flags))
                if any(x not in self.rot for x in key):continue
                Y=X
                for h,x in enumerate(key):Y=r.axis(Y,self.rot[x],h)
                D[key]=Y
        return D

    def slab(self,raw,order,w,rows,alpha):
        b=self.b
        ix=[b.raw[i,m] for i,m in zip(order,w)]
        ix[2]=ix[2][rows]
        X=np.empty(tuple(map(len,ix)))
        step=max(1,450000//int(np.prod(X.shape[1:])))
        for lo in range(0,len(X),step):
            region=slice(lo,lo+step)
            ind=np.ix_(ix[0][region],*ix[1:])
            a=sum((x//b.d)*b.d**(3-i) for i,x in enumerate(ind))
            c=sum((x%b.d)*b.d**(3-i) for i,x in enumerate(ind))
            np.einsum('...i,...i->...',raw.packed[a],raw.packed[c],out=X[region])
        X*=alpha
        return X

    def paired(self,raw,order,m,n,s,alpha,block):
        a,b,c,h=order
        w=(m,-m,n,-n)
        d=len(self.b.raw[c,n])
        Y={t:np.empty((len(self.U[a,m,t]),len(self.U[b,-m,t*s]),d,d)) for t in SIG}
        Y={t:X for t,X in Y.items() if X.size}
        if not Y:return
        for lo in range(0,d,block):
            rows=slice(lo,lo+block)
            X=self.slab(raw,order,w,rows,alpha)
            for t in Y:Y[t][:,:,rows,:]=r.axis(r.axis(X,self.U[a,m,t],0),self.U[b,-m,t*s],1)
            del X
        for t in list(Y):
            X=Y.pop(t)
            for u in SIG:
                tags=t,t*s,u,u*s
                box=tuple(self.coord[i,j] for i,j in zip(w,tags))
                if not all(box):continue
                yield box,r.axis(r.axis(X,self.U[c,n,u],2),self.U[h,-n,u*s],3)
            del X
    def high(self,K,order,s,alpha=1.,block=6,report=False):
        assert s in SIG and 1<=block<=16 and sorted(order)==[0,1,2,3]
        b=self.b
        sec=self.sector[s]
        raw=r.Source(b,K,order)
        H={J:np.zeros((sec.size[J],)*2) for J in b.J if sec.size[J]}
        mass=0.
        count=0
        for m,n in sorted(product(b.weights,repeat=2),key=lambda z:sum(abs(i) for i in z)):
            if (m,n)<(-m,-n):continue
            rep=1+int(bool(m or n))
            for box,X in self.paired(raw,order,m,n,s,alpha,block):
                count+=rep*X.size
                mass+=rep*norm(X)**2
                for a,h,c,k in product(*box):
                    idx=tuple(v[x] for v,x in zip(box,(a,h,c,k)))
                    A=X[idx].reshape(self.dim[a]*self.dim[h],self.dim[c]*self.dim[k])
                    i,j,u,v=a[0],h[0],c[0],k[0]
                    for J in range(max(abs(i-j),abs(u-v)),min(i+j,u+v)+1):
                        f=rep*cg(i,j,J,m,-m)*cg(u,v,J,n,-n)
                        if f:H[J][sec.pair[J][a,h],sec.pair[J][c,k]]+=f*A
                    del A
                del X
            if report and m==n:note('angular signs',s,m,count)
        assert count==sum(sec.size.values())**2,(count,sec.size)
        assert abs(mass-sum(norm(Y)**2 for Y in H.values()))<1.e-9*max(1.,mass)
        if report:note('angular sign complete',s,sec.size,'full mass',r.fullmass(H))
        return H
