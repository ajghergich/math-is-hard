"""Bound a neighboring pair of four-leg sites in angular coordinates."""
import argparse,sys
from math import sqrt
from functools import lru_cache
from itertools import product
from pathlib import Path
import numpy as np
from angles import check_pair
from sites17 import g,r,c,z,MASS,setup,fbound
import engine17 as e
sys.path.insert(0,str(g.HERE.parent/'portable'))
import pair44 as p44
import dense44 as d4
for name,sha in (('pair44','42aa99fe802e6d52e34e51bce82c3c257c579eb791ed08d853886e53798951b6'),
                 ('dense44','f78540658022709da9178a7add7c3016d903016e198fa1b5e4364ec0bdd93b61'),
                 ('dense34','d3d69596cfa2e08226e3aeaa64efe46d9ac53f5083c16d6654c86427e709158a'),
                 ('checker','624d8090f4053a9bd4148b1fb42cfd151567a0856563247bb7b11e0473fe7c4e'),
                 ('gauge','8c254491ba93d7d4aa3ae61bea63b21c5e52eaf082980e5d0b06c9d0eda5186a')):
    assert g.sha(Path(sys.modules[name].__file__))==sha

def layout(b,F,R):
    n=0
    out={}
    for J,A in F.items():
        for y in b.r:
            assert check_pair(J,y)
            if r.legal(J,y,R):
                w=A.shape[1]*b.dim[y]
                out[J,y]=slice(n,n+w)
                n+=w
    return out,n

def column_bounds(b,F,R):
    sl,n=layout(b,F,R)
    d=np.empty(n)
    for (J,y),s in sl.items():
        A=F[J]
        C=A.T@A
        v=C.diagonal().copy()
        C.flat[::len(C)+1]=0.
        assert g.norm(C)<1.e-6
        d[s]=np.repeat(v+g.norm(C)+1.e-10,b.dim[y])
    assert 0<min(d)<=max(d)<.2
    return d

@lru_cache(None)
def overlap(J,y,K,x,i,R):
    # Order each coupled pair as (companion, shared).
    z=0.
    for m in range(-min(J,y),min(J,y)+1):
        for n in range(-min(K,x),min(K,x)+1):
            if abs(m-n)>i:continue
            z+=r.cg(J,y,R,m,-m)*r.cg(K,x,R,-n,n)*r.cg(x,i,J,n,m-n)*r.cg(y,i,K,m,n-m)
    assert abs(z)<1.0000001
    return (-1)**(i+y+K)*z

def arm(b,F,o,p,J,x,i):
    V=F[J]
    if p==o[1]:return V[b.pair[J][x,i]].reshape(b.dim[x],b.dim[i],-1)
    assert p==o[0]
    A=V[b.pair[J][i,x]].reshape(b.dim[i],b.dim[x],-1)
    return (-1)**(x+i-J)*A.transpose(1,0,2)

def combine(b,L,V,o1,o2,p,R):
    sl,n=layout(b,L,R)
    sc,m=layout(b,V,R)
    assert n==m and n<=4906
    X=np.zeros((n,m))
    for (J,y),row in sl.items():
        for (K,x),col in sc.items():
            for i in b.r:
                if not r.legal(x,i,J) or not r.legal(y,i,K):continue
                f=overlap(J,y,K,x,i,R)
                if not f:continue
                A=arm(b,L,o1,p,J,x,i)
                B=arm(b,V,o2,p^2,K,y,i)
                C=np.einsum('cia,dib->adbc',A,B,optimize=True)
                X[row,col]+=f*C.reshape(row.stop-row.start,-1)
    return X

def factors(b,H,ranks):
    L,V={},{}
    p=0.
    assert r.fullmass(H)<3.
    for J in b.J:
        X=H.pop(J)
        k=ranks[J] if J<len(ranks) else 0
        if k:
            assert 2<=k<=128 and k<len(X)
            v,L[J],V[J]=d4.propose(X,k)
        else:v=fbound(X)**2+1.e-12
        assert 0<v<.02
        p=max(p,v)
        g.note('checked side factors',J,'rank',k,'shift',v)
        del X
    assert L and L.keys()==V.keys()
    for F in (L,V):assert sum(g.norm(A)**2 for A in F.values())<10
    return p,L,V

def price(b,F,order,ax):
    p,L,V=F
    w=ax+2
    a,h=order[:2],order[2:]
    if w not in a:a,h,L,V=h,a,V,L
    best=0.
    for R in range(max(L)+max(b.r)+1):
        _,n=layout(b,L,R)
        if not n:continue
        X=combine(b,L,V,a,h,w,R)
        t=p44.search(X,p,column_bounds(b,L,R),column_bounds(b,V,R))
        assert t>0
        best=max(best,t)
        g.note('four-four Gram',ax,'spin',R,'size',len(X),'bound',t)
        del X
    assert best>0
    return best+6.1*MASS

def rec(meta,t,ranks,V):
    assert len(V)==2 and all(.0001<x<1 for x in V)
    return dict(meta=meta,code=e.dependencies(),four_source=g.sha(Path(__file__)),sweep=t,ranks=list(ranks),prices=[float(x).hex() for x in V])
def run(args):
    root=z.folder(args.label)
    path=lambda t:root/('four-'+str(t)+'.json')
    ranks=tuple(map(int,args.ranks.split(',')))
    assert len(ranks)==4 and all(2<=k<=128 for k in ranks)
    if args.sweep is None:
        meta=z.load(root)[-1]
        tab=e.collect(root,meta,True)
        for t in range(2):
            w=z.read(path(t))
            V=list(map(float.fromhex,w['prices']))
            assert w==rec(meta,t,ranks,V)
            for ax,v in enumerate(V):
                key=(ax,15,15)
                name,pos=c.loc(key)
                tab[name][(t,)+pos]=min(v,c.val(tab,key,t))
            g.note('selected',path(t).name,g.sha(path(t)))
        c.save(tab,root,meta,'caps44')
        g.note('PASS selected all 218 prices with four direct four-four contacts')
        return
    t=args.sweep
    b,_,K,meta=setup(args.label)
    H=r.high(b,K,g.ORD[t],float(g.ALPHA))
    F=factors(b,H,ranks)
    V=[price(b,F,g.ORD[t],ax) for ax in range(2)]
    w=rec(meta,t,ranks,V)
    if not path(t).exists():
        with path(t).open('x') as f:print(e.json.dumps(w,sort_keys=True,indent=2),file=f)
    assert z.read(path(t))==w
    g.note('PASS direct four-four',t,V,path(t).name,g.sha(path(t)))
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('label')
    parser.add_argument('--sweep',type=int,choices=(0,1))
    parser.add_argument('--ranks',default='24,30,16,3')
    run(parser.parse_args())
