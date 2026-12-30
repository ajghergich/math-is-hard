"""Derive signed spin orders by counting copies and by counting weights."""
from collections import Counter
from itertools import product

if not __debug__:raise RuntimeError('Enable assertions')
SPINS=tuple(map(int,'01110210'))
SIGNS=(1,-1)
def orders(js):
    q=[m for j in js for m in range(-j,j+1)]
    assert len(q)==20
    W=Counter(x-y for x,y in product(q,repeat=2))
    assert [W[m] for m in range(-4,5)]==[1,10,41,90,116,90,41,10,1]
    d=Counter()
    for x,a in enumerate(js):
        for y,b in enumerate(js):
            if x>y:continue
            for j in range(abs(a-b),a+b+1):
                for s in (SIGNS if x<y else ((-1)**j,)):
                    d[j,s]+=1
    multiplicities=[W[j]-W[j+1] for j in range(5)]
    assert multiplicities==[d[j,1]+d[j,-1] for j in range(5)]
    assert sum((2*j+1)*n for (j,s),n in d.items())==400
    p=Counter()
    for (a,s),(b,t) in product(d,repeat=2):
        for j in range(abs(a-b),a+b+1):p[j,s*t]+=d[a,s]*d[b,t]
    # Derive the signed counts a second way from the trace of the involution.
    z=Counter()
    for m,n in product(W,repeat=2):z[m+n]+=W[m]*W[n]
    L=Counter()
    for a in js:
        for j in range(2*a+1):
            for m in range(-j,j+1):L[m]+=(-1)**j
    trace=Counter()
    for m,n in product(L,repeat=2):trace[m+n]+=L[m]*L[n]
    for j in range(9):
        assert p[j,1]+p[j,-1]==z[j]-z[j+1]
        assert p[j,1]-p[j,-1]==trace[j]-trace[j+1]
    assert sum((2*j+1)*n for (j,s),n in p.items())==400**2
    assert sum(p.values())==sum(n*n for n in W.values())
    return dict(d),{s:[p[j,s] for j in range(9)] for s in SIGNS}
def check(d,ranks,p):
    D,P=orders(SPINS)
    assert d==D and p==P
    assert tuple(ranks)==(20,24,11,3)
    W={}
    for t in SIGNS:
        for R in range(8):
            W[R,t]=sum(k*n for j,k in enumerate(ranks) for s in SIGNS
                       for (y,u),n in d.items() if s*u==t and abs(j-y)<=R<=j+y)
    assert max(W.values())==W[1,1]==W[1,-1]==4626 and min(W.values())>0
    assert all(W[R,1]==W[R,-1] for R in range(8))
    return W
def verify(d,ranks):
    p={1:[2118,4758,4852,3063,1377,404,86,9,1],-1:[2002,4848,4762,3104,1336,414,76,10,0]}
    W=check(d,ranks,p)
    for s in SIGNS:
        bad={t:list(v) for t,v in p.items()}
        bad[s][1]+=1
        bad[-s][1]-=1
        try:check(d,ranks,bad)
        except AssertionError:pass
        else:raise AssertionError('accepted a sign transfer preserving unsigned orders')
    print('PASS exact sector sizes, signed trace identity and rejected exchanged sign counts',p)
    print('overlap orders per sign',[W[R,1] for R in range(8)])
    return W
