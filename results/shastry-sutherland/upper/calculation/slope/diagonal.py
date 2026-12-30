"""Bound the dimer reference, rank-one sum and source norms for a frozen state."""
import sys, json, inspect
from pathlib import Path
from fractions import Fraction as Q
from math import ceil
from itertools import combinations
from time import monotonic
from functools import lru_cache
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'lead'))
import series as s
import numpy as np

def go(name):
    tic=monotonic()
    dim={'j15':15,'g20':20}[name]
    path=R/'ordinary'/('d'+str(dim))/name
    manifest=json.loads((path/'manifest.json').read_text())
    chart=json.loads((R/'allow'/('first-'+name)/'state.json').read_text())
    assert manifest['input_sha256']==s.digest(path/'input.npy')==chart['source_sha256']
    assert manifest['gauge_sha256']==s.digest(path/'W.npy')
    assert manifest['state_sha256']==chart['state_sha256']
    js=tuple(map(int,manifest['js']))
    lc=s.setup(js,Q(0))
    c=s.angular(lc)
    V,ref=s.make_local(lc,path/'input.npy',js,Q(0),24)
    assert V.state_sha256==manifest['state_sha256'] and V.h==0
    assert list(V.s)==list(map(Q,chart['s'])) and V.a==Q(chart['a'])
    K=lc.Cavity(V)
    assert all(list(lc.link_entries(d))[-1]==((0,1,3,2)[d],(0,1,3,2)[d^2],3) for d in range(4))
    assert all([j[2] for j in lc.link_entries(d)]==[0,0,3] for d in range(4))
    eta,rad,U=K.solve()
    boundary=K.boundary_allowance()[1]
    leaf=K.check_leaf()
    lo,hi=lc.scalar_interval(K.base)
    assert Q(lo)<=ref-Q(3,2)<=Q(hi)
    print('reference',lo,hi,'eta rad U boundary leaf',eta,rad,U,boundary,leaf,'time',monotonic()-tic)
    gauge=lc.Ball(np.load(path/'W.npy',allow_pickle=False),1.e-9)
    assert gauge.m.shape==(4,dim**2,dim**2)
    msg=max(v.frob_upper() for v in K.msg.values())
    uc=max((gauge[d]@K.u[d]).frob_upper() for d in range(4))
    bc=max(float(v.absolute_upper()) for v in K.b.values())
    print('message, weighted response, center',msg,uc,bc,flush=True)
    s.memoize(K)
    masks={}
    links={}
    def both(f,d,matrix):
        X=gauge[f]@matrix@gauge[d].T
        return float(X.frob_upper())
    def price(x):return ceil(Q(float(x))*10**8)
    for i,j in combinations(range(4),2):
        masks[(1<<i)+(1<<j)]=price(both(i,j,K.site(i,j)))
    for j in (2,3):
        for i in range(4):
            for k in range(4):
                if i==j or k==j^2:continue
                key='%s,%s,%s'%((1<<i)+(1<<j),(1<<k)+(1<<(j^2)),j-2)
                links[key]=price(both(i,k,K.bond(i,j,k)))
    assert len(links)==18
    print('direct frobenius prices',masks,links,'time',monotonic()-tic,flush=True)
    raw=c.reduced_blocks(K)
    src=inspect.getsource(c.gauge)
    assert src.count('/0.16')==1
    exec(compile(src.replace('/0.16','/0.184'),c.__file__,'exec'),vars(c))
    plan=c.gauge(raw)
    blocks=c.from_gauge(plan)
    seq=np.array([[3,0,1,2]],dtype=int)
    w,d=c.polygon_values(seq,blocks)
    x,y=K.cycle(((3,2),(0,3),(1,0),(2,1)))
    for z in (w[0]-x,d[0]-y):
        assert z.endpoints()[0]<=0<=z.endpoints()[1]
    print('square',lc.scalar_interval(x),lc.scalar_interval(y),'time',monotonic()-tic,flush=True)
    assert w.endpoints()[0][0]>0
    down,up=Q(chart['down']),Q(chart['up'])
    N,D=c.tail(plan,12,40,down)
    q=c.short_cycles(blocks,10,down,up)
    root=K.base+q[2]+D
    total=root+(q[3]+boundary)/Q(10**12)
    print('cell before branching',lc.scalar_interval(total),flush=True)
    print('verified',json.dumps(dict(manifest=manifest,base=price(total.endpoints()[1]),
          response=price(uc),message=price(msg),center=price(bc),site=masks,link=links,
          down=str(down),up=str(up),scale=10**8)),flush=True)
    print('elapsed',monotonic()-tic)

if __name__=='__main__':
    assert __debug__
    go(sys.argv[1])
