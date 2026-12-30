"""Independent list of square-lattice graphs, ordered by the normalized edge key."""
from collections import Counter,defaultdict
from itertools import combinations,product
from hashlib import sha256
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
ARCHIVE=ROOT/'test6785/lead/near-edges.json'
KEYID='a6f93c204c3e6feb4c5888fb3d7428f0e13e89485fa9f04678a936230aef9bfc'
MASK104=6546787484059210869359564549040987653272908168247626974896519517317363573004664567597346461987132351653924484151099910172376775064275661359634457150112
ALL=(1<<513)-1
assert MASK104.bit_count()==104 and MASK104<ALL

def digest(x):
    return sha256(json.dumps(x,separators=(',',':')).encode()).hexdigest()

def vertices(key):
    return {(x+j*(t==2),y+j*(t==3)) for x,y,t in key for j in (0,1)}

def make(key,strict=True):
    assert key==tuple(sorted(set(key)))
    a=defaultdict(dict)
    for x,y,k in key:
        assert type(x)==type(y)==type(k)==int and x>=0 and y>=0 and k in (2,3)
        a[x,y][k]=(x,y,k)
        a[x+(k==2),y+(k==3)][k^2]=(x,y,k)
    assert min(x for x,y in a)==min(y for x,y in a)==0
    pts=sorted(a,key=lambda p:p[::-1])
    assert min(map(len,a.values()))>=2
    seen={pts[0]}
    while True:
        more=set().union(*(vertices(a[p].values()) for p in seen))
        if more==seen:break
        seen=more
    assert seen==set(pts)
    n=len(pts)
    rank=len(key)-n+1
    if strict:assert 8<=n<=11 and rank>=3
    ms=[sum(1<<k for k in a[p]) for p in pts]
    wires=[[a[p][k] for k in sorted(a[p])] for p in pts]
    return n,rank,ms,wires

def keys():
    data=ARCHIVE.read_bytes()
    assert sha256(data).hexdigest()=='30331524b0374ad6400cc7d5e0efc2749836e4027ceecc113d4ac5ea3b140aaa'
    raw=json.loads(data)
    out=sorted(tuple(sorted(map(tuple,row))) for row in raw if len(row)>=len(vertices(row))+2)
    assert len(out)==len(set(out))==513 and digest(out)==KEYID
    for g in out:make(g)
    return out

def rectangle(w,h):
    return tuple(sorted((x,y,t) for x,y,t in product(range(w),range(h),(2,3))
                        if x+(t==2)<w and y+(t==3)<h))

def census():
    """Enumerate occupied subsets in minimal boxes and delete excess edges."""
    seen=set()
    for w in range(2,5):
        for h in range(w,10-w):
            sides=[sum(1<<(w*y+x) for y in range(h)) for x in (0,w-1)]
            low=(1<<w)-1
            sides.extend((low,low<<(w*(h-1))))
            for n in range(max(8,w+h+2),min(w*h,11)+1):
                for pos in combinations(range(w*h),n):
                    bits=sum(1<<j for j in pos)
                    if not all(bits&side for side in sides):continue
                    east=bits&(bits>>1)&~sides[1]
                    north=bits&(bits>>w)
                    excess=east.bit_count()+north.bit_count()-n-2
                    if excess<0:continue
                    opts=[(j%w,j//w,t) for j in pos for t,b in ((2,east),(3,north)) if b>>j&1]
                    for k in range(excess+1):
                        for omit in combinations(opts,k):
                            key=tuple(sorted(set(opts)-set(omit)))
                            degree=Counter((x+j*(t==2),y+j*(t==3)) for x,y,t in key for j in (0,1))
                            if len(degree)!=n or min(degree.values())<2:continue
                            group={next(iter(degree))}
                            for _ in range(n):
                                for x,y,t in key:
                                    edge={(x,y),(x+(t==2),y+(t==3))}
                                    if group&edge:group.update(edge)
                            if len(group)!=n:continue
                            assert key not in seen
                            seen.add(key)
                            if w!=h:
                                swapped=tuple(sorted((y,x,5-t) for x,y,t in key))
                                assert swapped not in seen
                                seen.add(swapped)
    assert sorted(seen)==keys()
    return len(seen),digest(sorted(seen))
