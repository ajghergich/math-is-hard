"""Calculate an optional one-sided credit against the unchanged 42-row G20 bill."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from math import isfinite, isqrt
import json
if not __debug__:raise RuntimeError('enable assertions')
H=Path(__file__).resolve().parent
P=H.parents[2]
S=P/'small/higher'
C=S/'atoms'
U=10**6
L=10**12
b=Q(500,499);p=Q(3,250);m=Q(1,500)
STATE='25834bfce345d71c7a6c66c3a3c1cc96cf4e5531ac3529728ae43051ef89e780'
KEYS='a6f93c204c3e6feb4c5888fb3d7428f0e13e89485fa9f04678a936230aef9bfc'
RAW=[(S/'g20/g24.log','562a4f4b6e87a0a65051b128208e9721304700256f080ef1cf3dfb8a6f97d7ef',24),
     (C/'g16.log','2d3eee107bf5374b9ad047f407cbf4e98043d73cdfdfcf4dff39c9a48c3ef930',1),
     (S/'g20/more1.log','c08e4d6b08ff70476c4f5204465fb17bc1d20cdf71e37cb94963705513fa3dbd',13)]
def unique(t):
    assert len(t)==len(dict(t))
    return dict(t)
def decode(t):return json.loads(t,parse_float=Q,object_pairs_hook=unique)
def pinned(path,h):
    t=path.read_bytes()
    assert sha256(t).hexdigest()==h
    return t.decode()
def key(t):return sha256(json.dumps(t,separators=(',',':')).encode()).hexdigest()
def number(t):
    x=float.fromhex(t)
    assert isfinite(x) and x.hex()==t
    return Q(x)
def verts(e):
    return {(u,v) for x,y,d in e for u,v in ((x,y),(x+(d==2),y+(d==3)))}
def test(receipt,keys,paid,count):
    start=receipt[0]
    a=start['meta']
    assert a['keys']==KEYS and a['frozen']['state_sha256']==STATE
    assert a['frozen']['g']=='3389/5000' and Q(start['b'])==b and Q(start['up'])==p
    found={};payload=[]
    for item in receipt:
        if item['event']!='graph':continue
        i=item['i'];n=item['n']
        assert i not in found and qkey(item,keys[i]) and n==len(verts(keys[i]))
        w,r,d,h=map(number,item['dyadic'])
        assert min(r,h)>0 and paid[str(i)]==[str(n*b**(n-1)*(abs(w)+r)),str(b**n*(abs(d)+h))]
        found[i]=(n,d+h)
        payload.append([i,n,item['k'],item['key'],item['method'],item['dyadic']])
    assert len(found)==count and list(found)==start['ids'] and key(payload)==receipt[-1]['digest']
    return found

def qkey(row,edges):
    return row['key']==key(edges) and row['k']==len(edges)-row['n']+1>=3

def rejected(fn,*args):
    try:fn(*args)
    except (AssertionError,KeyError):return
    raise AssertionError('broken control passed')

def data():
    source=decode(pinned(P.parent/'test6785/lead/near-edges.json','30331524b0374ad6400cc7d5e0efc2749836e4027ceecc113d4ac5ea3b140aaa'))
    keys=sorted(sorted(x) for x in source if len(x)>=len(verts(x))+2)
    assert len(keys)==513 and key(keys)==KEYS
    obj=decode(pinned(H/'finite-cuts17.json','25e02d3193697b6accb32da9a5b4863bb9d27729c715d47caf568b0f661a3c94'))
    assert obj['keys_digest']==KEYS and obj['g']=='3389/5000' and Q(obj['b'])==b
    assert len(obj['small'])==513
    ref=decode(pinned(C/'g38.json','e7cadc6a26a4d2f0e0bdde276c6c2e2d5fbbe23c2e769e9cfcd80c6e295d7f87'))
    paid=decode(pinned(H/'direct42.json','b8946c08ebb30889dcba33c56b958b091f095a32b2f2115b8606587dd81de5f6'))
    assert len(ref)==38 and len(paid)==42 and all(paid[i]==v for i,v in ref.items())
    assert set(paid)-set(ref)=={'51','59','73','304'}
    local=pinned(P/'allow/first-g20/local.log','a49ddc504af21f9a1eca5085700447bf33882348f13497ae90af4e39a2a7aab6')
    sq,=[row for row in map(decode,(t for t in local.splitlines() if t.startswith('{'))) if row['stage']=='validated projected square']
    assert 0<Q(sq['ordinary'][0])<Q(21,10000)
    found={}
    for f,h,c in RAW:
        t=pinned(f,h).splitlines()
        assert [v for v in t if v.startswith('exit ')]==['exit 0']
        receipt=[decode(v) for v in t if v.startswith('{"event":')]
        a=test(receipt,keys,paid,c)
        assert not set(found).intersection(a)
        found.update(a)
        # Reversing a nonzero center leaves the absolute payment unchanged.
        # The signed payload digest must detect that change.
        first=next(item for item in receipt if item['event']=='graph')
        x=first['dyadic'];assert number(x[2])!=0
        x[2]=(-float.fromhex(x[2])).hex()
        rejected(test,receipt,keys,paid,c)
    assert set(map(str,found))==set(ref)
    return keys,obj['small'],paid,found

def floor9(v):
    k=v*10**15//1
    return '%d.%09d'%(k//10**9,k%10**9)
def main():
    keys,small,paid,upper=data()
    old=clip=neg=interior=Q(0);ids=[]
    # Use common bounds on the two discount factors in the interior pass.
    lam=1/(b*(1+Q(21,10000)))
    eta=1-Q(21,10000)/(1-m)
    assert 0<lam<1 and 0<eta<1
    gross=Q(0)
    for i,(n,_,fee) in enumerate(small):
        assert 8<=n<=11 and len(verts(keys[i]))==n
        prior=Q(fee,2**66)*b**n
        if str(i) in paid:prior=min(prior,Q(paid[str(i)][1]))
        gross+=prior
        if i not in upper:continue
        size,y=upper[i];assert size==n
        after=min(prior,b**n*max(0,y))
        assert 0<=after<=prior
        old+=prior;clip+=after
        interior+=(prior-after)*lam**n*eta**(2+isqrt(4*n-1))
        if y<0:
            ids.append(i)
            a,c=[max(t)-min(t) for t in zip(*verts(keys[i]))]
            assert 0<a<n and 0<c<n
            neg+=(-y)*(L-a)*(L-c)/(L**2*(1+p)**n)
    assert 0<interior<=old-clip and 0<neg and old<=gross
    print('PASS 38 archived absolute payments and three reversed-center controls')
    print('narrow strictly negative endpoints',len(ids),sorted(ids))
    print('millionths per cell. The following displayed amounts round down.')
    for label,v in [('gross after 42',gross),('38 prior',old),('38 nonnegative',clip),('clipping gain before interior',old-clip),
                    ('clipping gain lower after interior',interior),('additional true placement credit',neg),
                    ('full signed gain before interior',old-clip+neg),('full signed gain lower after interior',interior+neg)]:
        print(label,floor9(v))
if __name__=='__main__':main()
