"""Separate the half residual and the center norm by all four open charges."""
from pathlib import Path
from math import sqrt
from collections import defaultdict
import sys,inspect
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'g20'))
import stream20 as b
from stream20 import adapt,run,bind,sha,digest,kernel,model,emit,record,split
from run import graph
import run20 as driver

def physical_grams(dev):
    import numpy as np
    n=dev.d
    t=max(dev.ar)//2
    nq=4*t+1
    flat=np.arange(n**4)
    tags=np.zeros(n**4,np.int32)
    for i,sg in enumerate((1,1,-1,-1)):
        tags=tags*nq+sg*dev.m[(flat//(n**(3-i)))%n]+t
    order=np.argsort(tags)
    names,first=np.unique(tags[order],return_index=True)
    assert len(names)==(2*t+1)**4
    X=dev.K[:,order]
    gram=[]
    for j,r in enumerate(first):
        V=X[:,r:(first[j+1] if j+1<len(first) else len(tags))]
        gram.append(V@V.T)
    G=np.array(gram)
    # Each charge tuple is a base-nq number after adding 2*t to all digits.
    pos=np.subtract.outer(names,names).ravel()+(nq**4-1)//2
    perm=np.argsort(pos)
    values,starts=np.unique(pos[perm],return_index=True)
    assert np.array_equal(values,np.arange(nq**4))
    assert np.max(np.diff(np.r_[starts,len(pos)]))<=625
    def get(O):
        Z=(O@G@O).reshape(len(G),-1)@G.reshape(len(G),-1).T
        q=dev.a**2*np.add.reduceat(Z.ravel()[perm],starts)
        return q.reshape((nq,)*4)
    return get

class LocalCaps:
    def __init__(self,dev):
        from blocks import legs,size,norm
        import numpy as np
        assert norm(dev.K)<3.99
        qmax=max(dev.ar)
        grams=physical_grams(dev)
        v=grams(dev.iI)
        h=grams(dev.iH)
        s=[grams(np.diag(a)) for a in dev.isp]
        v[(qmax,)*4]-=dev.a**2*norm(dev.openket(0))**4
        vacuum=[np.zeros_like(v) for _ in range(4)]
        def debit(mask,blocks,A,ordinary):
            for key,B in blocks.items():
                t=[qmax]*4
                for leg,y in zip(legs(mask),key,strict=True):
                    t[leg]+=y
                t=tuple(t)
                u=float(np.vdot(B,B))
                A[t]-=u
                if ordinary and len(key)==3:
                    leg=(15^mask).bit_length()-1
                    vacuum[leg][t]=sqrt(u)+1.e-5
        for m in dev.T:
            debit(m,dev.T[m],v,True)
            debit(m,dev.local(m,-2),h,False)
        def root(X):
            assert np.isfinite(X).all() and X.min()>-.0002
            return np.sqrt(np.maximum(X,0)+.0002)
        self.f={None:root(v),-1:root(h)}
        for j in range(4):
            self.f[j,-3]=vacuum[j]
            self.f[j,-4]=.5*self.f[None]*(vacuum[j]>0)
            for z in range(4):
                self.f[j,z]=root(s[z])+(norm(dev.iz[j,z])+1.e-7)*vacuum[j]
        self.qmax=qmax
        print('charged center maxima',self.f[None].max(),self.f[-1].max(),
              max(self.f[i,j].max() for i in range(4) for j in range(4)),flush=True)

    def order(self,axes,mark):
        assert sorted(axes)==[0,1,2,3]
        k=mark if type(mark)!=tuple else (axes[mark[0]],mark[1])
        return self.f[k].transpose(axes)

def separate(out,L,M,P,R,U,V,dif,n2):
    def rows(parts,*mats):
        offset=0
        for k,A in parts.items():
            end=offset+A.shape[0]*A.shape[1]
            yield k,tuple(W[offset:end].T@W[offset:end] for W in mats)
            offset=end
        assert all(len(w)==offset for w in mats)
    left=list(rows(L,P,dif,U))
    right=list(rows(M,R,V))
    for (e,a,r),(G,D,H) in left:
        for (d,t,q),(J,K) in right:
            key=(e,a,t,d)
            assert r+q==0 and sum(key)==0 and key not in out
            out[key]=tuple(1.00001*sqrt(z) for z in (n2(G,J),n2(D,J),n2(H,K)))

def charge_bound(C,axes,mark,lp,rp,x,y,h0,h1,f):
    X,ex,lx=lp
    Y,ey,ly=rp
    # Left outer seams are E0,E2. The right half has E2,E0.
    Z=defaultdict(list)
    for (e,a,t,d),vals in Y.items():
        Z[-d,-e].append((a,t,vals))
    cap=C.order(axes,mark)
    offset=C.qmax
    first=second=0.
    for (e,a,t,d),(u,r,h) in X.items():
        for j,k,(v,s,g) in Z[e,d]:
            cost=min(f,float(cap[offset-a,offset-t,offset-j,offset-k]))
            first+=cost*(r*v+h*s)
            second+=cost*(s*u+g*r)
    propagation=f*(ex*y+ey*x)
    return 1.0001*(propagation+min(first+f*(lx*y+ly*h0),second+f*(ly*x+lx*h1)))+1.e-55

def source(m):
    s=b.source(m)
    def edit(a,z):
        nonlocal s
        s=adapt.fix(s,a,z)
    edit('        w0=w1=w2=rt=mass=0','        pieces={}\n        w0=w1=w2=rt=mass=0')
    edit('          w2+=n2(U.T@U,V.T@V)','''          w2+=n2(U.T@U,V.T@V)
          separate(pieces,L,M,P,R,U,V,dif,n2)''')
    edit('1.00001*sqrt(w2),mass\n','1.00001*sqrt(w2),mass,(pieces,1.00001*e0,1.00001*5e-11*(rt+x*y))\n')
    edit('L,R,x,u,h0,m0=half0','L,R,x,u,h0,m0,lp=half0')
    edit('N,M,y,v,h1,m1=half0','N,M,y,v,h1,m1,rp=half0')
    edit('        err=1.00001*f*min(u*y+h0*v,v*x+h1*u)+5e-7*m0*m1+1e-17','''        axes0=tuple(inc[c].index(j) for j in Z)
        tight=charge_bound(Caps,axes0,e0,lp,rp,x,y,h0,h1,f)
        coarse=1.00001*f*min(u*y+h0*v,v*x+h1*u)
        err=min(tight,coarse)+5e-7*m0*m1+1e-17''')
    compile(s,'<charged-half>','exec')
    return s

def build(label,ranks):
    _,ch,m=bind(label)
    e={'memory':kernel.memory,'Thin':b.Thin}
    exec(compile(b.local_source(),'<streamed-blocks>','exec'),e)
    dev=e['Blocks'](b.prepare(label),tuple(map(int,m['js'])))
    C=LocalCaps(dev)
    env={'guard_test':record,'split':split,'separate':separate,'charge_bound':charge_bound,'Caps':C}
    exec(compile(source(m),'<charged-half>','exec'),env)
    return env['build'](dev,ranks)

def meta(label):
    m=b.meta(label)
    m['kernel']=digest(source(m['frozen']))
    m['program']['charged.py']=sha(HERE/'charged.py')
    return m

def main():
    env=dict(vars(driver),source=source,meta=meta,build=build)
    exec(compile(inspect.getsource(driver.main),'<charged-worker>','exec'),env)
    env['main']()
if __name__=='__main__':main()
