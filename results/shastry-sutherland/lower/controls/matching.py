"""Exact signed sums of the three pairings on each pair of dimers."""
from itertools import combinations
from collections import Counter,defaultdict
from math import gcd
import numpy as np
assert __debug__

def matchings(n=9):
    out=[]
    for a,b in combinations(range(n),2):
        i,j=2*a,2*b
        out.extend([((i,i+1),(j,j+1)),((i,j),(i+1,j+1)),((i,j+1),(i+1,j))])
    return tuple(out)
def action(e,p):
    return tuple(sorted(tuple(sorted((p[i],p[j]))) for i,j in e))
def canonical(e):
    x,y=min(x for pair in e for x in pair)
    return tuple(sorted(tuple(sorted((i-2*(x//2),j-2*(y//2)) for i,j in pair)) for pair in e))
def inventory(p,e,placement):
    return Counter(canonical(action(e,perm)) for perm in p['transform_tables'](placement))
def placements(p):
    return (p['SITES'],tuple(map(p['rotate'],p['SITES'])))
def verify(p,u):
    E=matchings()
    assert len(E)==len(set(E))==108 and len(u)==108
    assert all(type(v) is int and abs(v)<=10**9 for v in u)
    w=dict(zip(E,u))
    assert sum(u)==0
    perm=p['patch_permutations']()
    assert len(perm)==4
    for e,v in w.items():
        assert all(w[action(e,s)]==v for s in perm)
    for box in placements(p):
        totals=Counter()
        for e,v in w.items():
            h=inventory(p,e,box)
            assert sum(h.values())==8
            for key,n in h.items():totals[key]+=v*n
        assert set(totals.values())=={0}
    return w

def directions(p):
    E=matchings()
    perm=p['patch_permutations']()
    groups=sorted(set(tuple(sorted(set(E.index(action(e,s)) for s in perm))) for e in E))
    assert sorted(a for g in groups for a in g)==list(range(108))
    classes=defaultdict(list)
    for g in groups:
        key=lambda j:tuple(tuple(sorted(inventory(p,E[j],x).items())) for x in placements(p))
        assert all(key(j)==key(g[0]) for j in g)
        classes[key(g[0])].append(g)
    result=[]
    for choices in classes.values():
        a=choices[0]
        for b in choices[1:]:
            row=[0]*108
            d=gcd(len(a),len(b))
            for j in a:row[j]=len(b)//d
            for j in b:row[j]=-len(a)//d
            verify(p,row)
            result.append(row)
    return np.array(result,dtype=np.int64)

def apply(kets,e):
    assert kets.dtype==np.int64 and len(set(x for pair in e for x in pair))==4
    dest=kets.copy()
    for a,b in e:
        assert 0<=a<b<18
        mixed=((kets>>a)^(kets>>b))&1
        dest^=mixed*((1<<a)+(1<<b))
    perm=np.searchsorted(kets,dest)
    assert np.array_equal(kets[perm],dest) and np.array_equal(perm[perm],np.arange(len(kets)))
    return perm

def adjust(mat,kets,row,phase,w,vacuum):
    assert kets.ndim==1 and row.shape==phase.shape==vacuum.shape==kets.shape
    assert np.all(kets[1:]>kets[:-1]) and 0<=int(kets[0])<=int(kets[-1])<2**18
    assert mat.dtype==np.int64 and mat.shape==(len(mat),len(mat))
    assert -1<=int(min(row)) and int(max(row))<len(mat)
    used=row>=0
    assert np.all(abs(phase[used].astype(np.int64))==1) and not np.any(phase[~used])
    assert max(np.bincount(row[used]))<=8
    assert all(type(v) is int and abs(v)<=10**9 for v in w.values()) and sum(w.values())==0
    assert max(abs(int(t)) for t in (mat.min(),mat.max()))+8*sum(map(abs,w.values()))<2**53
    res=mat.copy()
    for e,v in w.items():
        if v==0:continue
        perm=apply(kets,e)
        assert np.array_equal(vacuum[perm],vacuum)
        a=np.flatnonzero(used&used[perm])
        b=perm[a]
        np.add.at(res,(row[a],row[b]),-v*phase[a].astype(np.int64)*phase[b])
    assert np.array_equal(res,res.T)
    return res
