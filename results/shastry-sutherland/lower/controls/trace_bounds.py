"""Verify sector coverage, aggregate rounding for the large run."""
from fractions import Fraction as F
from itertools import product
from math import isqrt
import re,json
assert __debug__
U=10**12
names=list(product((1,-1),repeat=3))

# Each row gives spin, parity, left width, right width and slab count.
# These are the predicted dimensions of the specific published witness.
LAYOUT = (
    (2, 1, 39739, 39727, 25),
    (2, -1, 39704, 39716, 27),
    (1, 1, 35177, 35165, 22),
    (1, -1, 35152, 35164, 23),
    (3, 1, 30749, 30732, 17),
    (3, -1, 30712, 30729, 19),
    (4, 1, 17577, 17571, 10),
    (4, -1, 17557, 17563, 10),
    (0, 1, 14220, 14215, 9),
    (0, -1, 14203, 14208, 10),
    (5, 1, 7527, 7517, 4),
    (5, -1, 7511, 7521, 4),
    (6, 1, 2372, 2371, 1),
    (6, -1, 2366, 2367, 1),
    (7, -1, 523, 527, 1),
    (7, 1, 525, 521, 1),
    (8, 1, 74, 74, 1),
    (8, -1, 73, 73, 1),
    (9, -1, 5, 6, 1),
    (9, 1, 5, 4, 1),
)

def predicted():
    return [tuple(map(str,row)) for row in LAYOUT], [(4,8)]*7+[(8,8)]

def roots(q):
    assert q>0
    grid=1<<106
    n=isqrt(q.numerator*grid**2//q.denominator)
    assert n*n*q.denominator<=q.numerator*grid**2<(n+1)**2*q.denominator
    return F(n,grid),F(n+1,grid)

def verify(s,high=True):
    def one(pattern):
        items=re.findall(pattern,s)
        assert len(items)==1,(pattern,len(items))
        return items[0]
    h,t=map(F,one(r'Square 6523/10000, dimer 1, h (\S+), triplet price (\S+)'))
    assert h==F(3,20) if high else h==F(1,8)
    claim=json.loads(s.splitlines()[-1])
    g=F(6523,10000)/(1-t)
    assert claim=={'interval':[str(g),'1']}
    assert s.count('Normalized cross norm < 1.')==1
    assert s.count('Exact character transfer passed.')==1
    a,d,local=map(int,one(r'Exact units 1e-12, cross norm at most (\d+), effective shift at least (\d+), local reserve at least (\d+)'))
    assert 0<a<U and 0<t<F(d,U)<h and local>0
    if high:
        T=int(one(r'Exact units 1e-12, sum of squared whitening bounds at most (\d+)'))
        assert T>=2*U
        extra=re.findall(r'Local extra on \((-?1), (-?1), (-?1)\) = (\S+)',s)
        assert [tuple(map(int,x[:3])) for x in extra]==names
        trials=[F(x[3]) for x in extra]
        assert all(x*10**6 in (0,6,11,14) for x in trials)
        expected,weights=predicted()
        assert d==149999548358
        ceiling=min(beta+F(m,M*2**21) for beta,(m,M) in zip(trials,weights))
        assert min(trials)<=F(local,U)<=ceiling
    rows=re.findall(r'local block \((-?1), (-?1), (-?1)\), size (\d+), rank (\d+), reserve',s)
    assert [tuple(map(int,x[:3])) for x in rows]==names
    assert sum(int(x[3]) for x in rows)==48620
    assert sum(int(x[4]) for x in rows)==(5564 if high else 4363)
    total=int(one(r'Reflection whitening passed, (\d+) columns on each side'))
    assert total==(295771 if high else 230013)
    parts=re.findall(r'Reflected Schur test at spin and parity \((\d+), (-?1)\), \((\d+), (\d+)\) columns, packed in (\d+) slabs',s)
    assert len(parts)==s.count('Reflected Schur test')==20
    if high:
        assert parts==expected
        assert [tuple(map(int,x[3:])) for x in rows]==list(zip(
            (6194,6066,5996,6124,6031,6159,6089,5961),
            (712,680,679,720,681,711,710,671)))
    assert 'Single-side sector' not in s
    order=[tuple(map(int,z[:2])) for z in parts]
    assert sorted(order)==list(product(range(10),(-1,1)))
    assert all(min(map(int,z[2:]))>0 for z in parts)
    assert all(sum(int(z[j]) for z in parts)==total for j in (2,3))
    mixed=re.findall(r'Mixed Gram \((\d+), (-?1)\) cast allowance at most (\d+) units of 1e-12\.',s)
    assert [tuple(map(int,z[:2])) for z in mixed]==order
    for entry,part in zip(mixed,parts):
        cast=int(entry[2])
        assert 0<=cast<U
        if high and min(map(int,part[2:4]))<=640:assert cast==0
    fields=re.findall(r'Exact units 1e-12 at \((\d+), (-?1)\), radius at most (\d+), reserve at least (\d+)',s)
    assert [tuple(map(int,z[:2])) for z in fields]==order
    limits={}
    for key,entry in zip(order,fields):
        r,b=map(int,entry[2:])
        assert 1<=r<U and 1<=b<U
        # f(x,y)=x+sqrt((1-x)^2-y) decreases in x and y in this range.
        lo=F(r,U)+roots((1-F(r,U))**2-F(b+1,U))[0]
        hi=F(r-1,U)+roots((1-F(r-1,U))**2-F(b,U))[1]+F(1,2**80)
        assert 0<lo<=hi<1
        limits[key]=lo,hi
    lo=max(v[0] for v in limits.values())
    hi=max(v[1] for v in limits.values())
    assert lo<=F(a,U) and F(a-1,U)<hi and hi-lo<F(3,U)
    critical=[key for key,(_,highval) in limits.items() if highval>=lo]
    return g,a,lo*U//1,-((-hi*U)//1),critical
