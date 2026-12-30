"""Approximate high-dimensional strips with matched subtractions.

Keep the source, the isolated square and the single-leg responses uncompressed.
On larger rectangles select a common spin subspace on both sides of a bond.
Subtract all translates of the projected subrectangles before restoring the
full square contribution. No sign or size bound on the omitted terms.
"""
import sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'engine'))
import regions as rg
from regions import np,W,E,S,N,PORT,Z,M,H,SIGN,emit,require,product,charge_groups,score
from center import seam,check_flip
from time import monotonic
import argparse, hashlib

class BothSides:
    """Select complete spin multiplets from both ends of one bond."""
    def __init__(self,v,axis):
        self.v=v
        self.js=v.js;self.m=v.m;self.d=v.d;self.groups=v.groups
        self.q=v.q;self.e=v.e
        self.dm=np.zeros_like(v.dm)
        self.z=np.zeros_like(v.z)
        self.use=[]
        for fake,real in ((E,axis),(W,axis^2)):
            self.dm[fake]=v.dm[real]
            self.z[fake,PORT[fake]]=v.z[real,PORT[real]]
            for nextleg in range(4):
                if nextleg==real:continue
                self.use.append((real,nextleg))
    def block(self,legs,ms):
        assert ms==(0,0)
        arrays=[self.v.block(L,ms) for L in self.use]
        return np.concatenate(arrays,axis=2)

def project(block,U,loc):
    # Each column of U is a proposed double-bond mode.
    a=np.moveaxis(block,loc,-1)
    return np.moveaxis(a@U,-1,loc)

class Reduced:
    def __init__(self,v,rank,strength,alllegs):
        self.v=v;self.d=d=v.d;self.q=d*d
        self.cost=v.cost;self.groups=v.groups
        self.alllegs=alllegs
        self.compact=True
        self.mode=[]
        for axis in (W,S):
            proj=seam(BothSides(v,axis),E,rank,strength)
            if rank<self.q:check_flip(v,[proj])
            for m,I in v.groups.items():
                if m not in proj:proj[m]=np.zeros((len(I),1))
            self.mode.append(proj)
            sizes={int(m):int(np.linalg.matrix_rank(U)) for m,U in proj.items()}
            emit(axis=axis,rank=rank,total=sum(sizes.values()),sectors=sizes)
        self.cache={}
        self.active=None
    def free_sides(self):
        self.cache={}
    def block(self,legs,ms):
        if len(legs)==2:
            x=self.v.block(legs,ms)
            for k,e in enumerate(legs):
                if self.alllegs or e%2==self.active:
                    x=project(x,self.mode[e%2][ms[k]],k+1)
            return x
        require(len(legs)==3 and legs[0]^2==legs[1] and legs[2]%2==self.active,'swept legs')
        if legs not in self.cache:self.cache[legs]=self.build(legs)
        return self.cache[legs][ms]
    def build(self,legs):
        v=self.v;d=self.d
        # First pack the single-ket Gram by total magnetic number. Each
        # operator is unpacked and projected before the next one is formed.
        charges=np.array(0)
        for i in legs:charges=charges[...,None]+SIGN[i]*v.m
        size=d**3
        rows,cols=np.empty((2,size),dtype=np.int32)
        groups=charge_groups(charges.ravel())
        offset=0
        sectors=[]
        for s in groups.values():
            ids=np.arange(len(s),dtype=np.int32)
            rows[s]=offset+ids*len(s);cols[s]=ids
            sectors.append((s,offset))
            offset+=len(s)**2
        assert offset<2**31
        a=v.flat_ket(v.x,legs)
        ext=[e for e in range(4) if e not in legs]
        data={}
        for ms in product(v.groups,repeat=3):
            if sum(SIGN[i]*m for i,m in zip(legs,ms)):continue
            indices=[v.groups[m].astype(np.int32) for m in ms]
            p,q=np.array(0,np.int32),np.array(0,np.int32)
            for z in indices:
                p=d*p[...,None]+z//d
                q=d*q[...,None]+z%d
            take=rows[p]+cols[q]
            proj=[self.mode[i%2][m] if k==2 or self.alllegs else None for k,(i,m) in enumerate(zip(legs,ms))]
            sizes=[U.shape[1] if U is not None else len(z) for z,U in zip(indices,proj)]
            data[ms]=(take,proj,np.empty((7,*sizes)))
        del p,q
        gram=np.empty(offset)
        for i in range(7):
            if i==0:b=a
            elif i<3:b=v.flat_ket(v.source(ext,i-1),legs)
            else:b=(a.reshape(size,16,-1)*Z[i-3,:,None]).reshape(a.shape)
            for z,off in sectors:
                n=len(z)
                np.matmul(b[z],a[z].T,out=gram[off:off+n*n].reshape(n,n))
            for take,proj,out in data.values():
                x=gram[take]
                for axis in (2,1,0):
                    if proj[axis] is not None:x=project(x,proj[axis],axis)
                out[i]=x
                del x
            del b
        return {key:z[-1] for key,z in data.items()}

def stripe(w,p,length):
    up=E if p==N else N
    w.active=up%2
    start=np.zeros((7,1,1));start[0]=1.
    a=rg.extend(w,{0:start},p,up,True,False)
    values=[np.zeros(3)]*2
    for n in range(2,length+1):
        x=rg.extend(w,a,p,up,False,True)
        values.append(rg.normalized(x[0][:3,0,0]))
        if n<length:
            a=rg.extend(w,a,p,up,False,False)
    w.free_sides()
    return np.array(values)

def evaluate(v,rank,metric,length,alllegs,reference=None):
    exact=rg.strips(v,2)[(2,2)]
    z=Reduced(v,rank,metric,alllegs)
    usd=v.tree.copy()+exact[1:]
    fixed=usd.copy()
    for p in (E,N):
        F=stripe(z,p,length)
        delta=F[length]-F[length-1]-F[2]
        if reference is not None and rank>=v.q:
            for n in range(2,length+1):
                key=(n,2) if p==E else (2,n)
                np.testing.assert_allclose(F[n],reference[key],rtol=0.,atol=3.e-11)
        usd+=delta[1:]
        fixed+=F[length,1:]-F[length-1,1:]-exact[1:]
        emit(order=p,k=rank,raw=F[2],unprojected=exact,delta=delta,last=F[-1]-2*F[-2]+F[-3])
    emit(method='matched',rank=rank,metric=metric,both=alllegs,unmatched=score(fixed),**score(usd))
    return score(usd)['crossing']

def run():
    p=argparse.ArgumentParser()
    p.add_argument('source',type=Path)
    p.add_argument('--js',required=True)
    p.add_argument('--length',type=int,default=5)
    p.add_argument('--rank',type=int,nargs='+',default=[48])
    p.add_argument('--metric',type=float,default=.08)
    p.add_argument('--both',action='store_true')
    p.add_argument('--check',action='store_true')
    a=p.parse_args()
    v=rg.load(a.source,a.js)
    emit(sha=hashlib.sha256(a.source.read_bytes()).hexdigest(),js=v.js,canonical=v.canonical,
         residual=v.unprojected,method='tree',**score(v.tree))
    if a.check:
        full=rg.strips(v,a.length)
        v.cache.clear()
        scores=[]
        for flag in (True,False):
            scores.append(evaluate(v,v.q,a.metric,a.length,flag,full))
        require(abs(scores[0]-scores[1])<1.e-11,'control failed')
        emit(control='full against streamed unprojected transfers',ok=True)
    for r in a.rank:evaluate(v,r,a.metric,a.length,a.both)
if __name__=='__main__':run()
