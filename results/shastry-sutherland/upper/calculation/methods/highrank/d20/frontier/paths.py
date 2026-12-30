"""Enumerate open paths with two-valent sites. The direction word includes both outer steps."""
from itertools import product
from functools import lru_cache
shifts=((-1,0),(0,-1),(1,0),(0,1))
def rev(d):
    return tuple(k^2 for k in d[::-1])
def geometry(d):
    sites=[(0,0)]
    for k in d:
        a,b=shifts[k]
        i,j=sites[-1]
        sites.append((i+a,j+b))
    return tuple(sites)
def masks(d):
    return tuple((1<<(i^2))|(1<<j) for i,j in zip(d,d[1:]))
def profile(d,s):
    side=(0,1) if s==0 else (0,3)
    p=d[0]^2 in side
    q=d[-1] in side
    if p==q:return True
    pts=geometry(d)[1:-1]
    h=[x+(1-2*s)*y for x,y in (pts if p else pts[::-1])]
    if h[-1]>=h[0]:return True
    return h[0]-h[-1]==1 and min(h)==h[-1] and max(h)==h[0]
def valid(d):
    t=geometry(d)
    return (d<rev(d) and len(set(t[1:-1]))==len(t)-2
        and t[0] not in t[1:-1] and t[-1] not in t[1:-1]
        and all(i!=j^2 for i,j in zip(d,d[1:]))
        and (profile(d,0) or profile(d,1)))
def words(n):
    return (d for d in product(range(4),repeat=n+1) if valid(d))
def code(d):
    t=0
    for v in d:t=t*4+v
    return t
