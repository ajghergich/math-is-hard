"""Count batched center multiplications and cached retained columns for G20."""
from collections import Counter
from itertools import product
from fractions import Fraction as Q
from math import comb
m=[j-k for j in (0,1,1,1,0,2,1,0) for k in range(2*j+1)]
f=Counter(x-y for x in m for y in m)
assert [f[q] for q in range(-4,5)]==[1,10,41,90,116,90,41,10,1]

def units(p):
    # Cost of u.T @ X @ v for every physical level in apply0.
    z=0
    for q,g in product(f,range(-2,3)):
        a,b,c,d=f[q],f[q-p],f[q-g],f[q-p-g]
        if min(a,b,c,d):
            z+=2*comb(4,g+2)*c*b*(a+d)
    return z

def profile(ranks):
    def columns(q):return min(f[q],ranks[abs(q)])
    rows=sum(columns(q)*sum(f[r]*f[-q-r] for r in f) for q in f)
    cached=2*4*8*rows
    total=representatives=0
    for q,r in product(f,repeat=2):
        assert units(q-r)==units(r-q)
        cost=columns(q)*columns(r)*units(q-r)
        total+=cost
        if (q,r)>=(0,0):representatives+=cost
    assert representatives*2==total+columns(0)**2*units(0)
    return sum(columns(q) for q in f),cached,total,representatives

if __name__=='__main__':
    ref=profile((6,4,2,1,1))[2]
    for ranks in [(6,4,2,1,1),(12,8,3,2,1),(16,11,5,2,1),(18,12,5,2,1),(18,12,6,3,1),(20,14,6,2,1),(24,16,7,2,1)]:
        n,bytes0,cost,rep=profile(ranks)
        print(ranks,'columns',n,'cached bytes',bytes0,'full',cost,'one representative',rep,'ratio',round(rep/ref,5))
        if n==62:
            assert Q(rep,ref)<Q(493,100)
            assert bytes0<103*10**6
