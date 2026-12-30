"""Produce independent sweep and side prices, then merge accepted prices."""
import argparse
from collections import Counter
import hashlib
import json
import numpy as np
import contacts15 as d
from sites15 import c,g,r,z,setup,sweep

BASE='base'
SIDES=('side0','side1')
def dependencies():
    names=('angles.py','bounds15.py','gauge15.py','exact15.py','freeze15.py','radial15.py','sites15.py','contacts15.py','engine15.py')
    return hashlib.sha256(''.join(g.sha(g.HERE/name) for name in names).encode()).hexdigest()

def keys(phase,t):
    assert t in (0,1)
    if phase==BASE:return c.expected()
    assert phase in SIDES
    return {k for k,p,m in d.cases(g.ORD[t],SIDES.index(phase))}
def idkey(k):return str(k) if type(k) is int else '.'.join(map(str,k))
def block(meta,phase,t,V):
    assert set(V)==keys(phase,t)
    assert all(.0001<v<1 for v in V.values())
    return dict(meta=meta,phase=phase,sweep=t,code=dependencies(),prices={idkey(k):float(v).hex() for k,v in V.items()})
def part_file(root,phase,t):
    return root/(phase+'-'+str(t)+'.json')
def read(root,meta,phase,t):
    path=part_file(root,phase,t)
    w=z.read(path)
    V={k:float.fromhex(w['prices'][idkey(k)]) for k in keys(phase,t)}
    assert w==block(meta,phase,t,V)
    return V
def claim(V,W):
    assert set(V)==set(W)
    for k in sorted(V,key=str):
        assert 0<V[k]<=W[k]<1,('invalid partial price',k,V[k],W[k])
def store(root,meta,phase,t,V):
    w=block(meta,phase,t,V)
    path=part_file(root,phase,t)
    if not path.exists():
        with path.open('x') as f:print(json.dumps(w,sort_keys=True,indent=2),file=f)
    raw=read(root,meta,phase,t)
    claim(V,raw)
    bad=raw.copy()
    k=next(iter(bad))
    bad[k]=V[k]*.995
    c.wrong(lambda:claim(V,bad))
    del bad[k]
    c.wrong(lambda:claim(V,bad))
    g.note('PASS partial',phase,t,'entries',len(raw),'shape and reduced-price controls',path.name,g.sha(path))
def product(V,k):
    _,i,j=k
    return float(np.nextafter(V[i]*V[j],np.inf))
def baseline(b,T,K,t):
    order=g.ORD[t]
    V,H=sweep(b,K,T,t)
    counts=Counter()
    pairs=[k for k in c.expected() if type(k)==tuple]
    for k in sorted(pairs,key=lambda k:(d.category(k,order),k)):
        kind=d.category(k,order)
        counts[kind]+=1
        u=product(V,k)
        v=u if kind in ('dense','four') else d.pair(b,T,H,order,k)
        assert 0<v<100
        V[k]=min(u,v)
        g.note('base',t,idkey(k),kind,V[k],'direct or default',v)
    assert counts==dict(small=64,balanced=8,root=4,bend=4,cross=8,dense=8,four=2)
    return V
def side(b,T,K,t,i):
    order=g.ORD[t]
    H=r.high(b,K,order,float(g.ALPHA))
    assert r.fullmass(H)<4
    P=d.sidegram(b,H,i,True)
    assert not H
    front=order[2*i:2*i+2]
    g.note('side Gram',t,i,front)
    V={}
    for k,p,m in d.cases(order,i):
        assert k not in V
        Y=d.dense(b,P,front,p,T,m)
        u=d.dense_price(Y)
        del Y
        V[k]=u
        g.note('dense',t,i,idkey(k),u)
    assert len(V)==4
    return V
def collect(root,meta,more):
    tab=c.arrs()
    for t,order in enumerate(g.ORD):
        V=read(root,meta,BASE,t)
        dense={k for k in V if type(k)==tuple and d.category(k,order)=='dense'}
        assert len(dense)==8
        for k in V:
            if type(k)==tuple:
                assert V[k]<=product(V,k)
                if k in dense or k[1:]==(15,15):assert V[k]==product(V,k)
        if more:
            seen=set()
            for phase in SIDES:
                E=read(root,meta,phase,t)
                assert not set(E)&seen
                for k,v in E.items():V[k]=min(v,V[k])
                seen.update(E)
            assert seen==dense
        for k,v in V.items():
            label,pos=c.loc(k)
            tab[label][(t,)+pos]=v
    c.check_arrays(tab,[0,1])
    return tab
def run(args):
    root=z.folder(args.label)
    t,phase=args.sweep,args.phase
    g.note('code',dependencies(),'phase',phase,t)
    if phase in (BASE,*SIDES):
        assert t is not None
        b,T,K,meta=setup(args.label)
        if phase==BASE:V=baseline(b,T,K,t)
        else:V=side(b,T,K,t,SIDES.index(phase))
        store(root,meta,phase,t,V)
    else:
        assert t is None
        meta=z.load(root)[-1]
        more=phase=='caps'
        phases=(BASE,*SIDES) if more else (BASE,)
        tab=collect(root,meta,more)
        for t in range(2):
            for part in phases:g.note('selected partial',part,t,g.sha(part_file(root,part,t)))
        c.save(tab,root,meta,'caps' if more else 'base')
        g.note('PASS selected 22 sites and 196 contacts','with' if more else 'without','direct three-four prices, four-four products')
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('label')
    parser.add_argument('phase',choices=(BASE,*SIDES,'merge','caps'))
    parser.add_argument('--sweep',type=int,choices=(0,1))
    run(parser.parse_args())
