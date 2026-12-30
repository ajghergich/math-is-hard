"""Directional weighted matching prices for G20 at physical width at least 23."""
from weighted2 import *
from types import SimpleNamespace
from math import prod
B=1<<28
D=1<<58

def oldkeys():
    # Read the same finite set of eligible perimeters as the strip proof.
    a=code[code.index('from hashlib import sha256'):code.index('"""Positive transfer with a projected')]
    h={}
    exec(a.replace('U=np.uint64','U=int'),h)
    return sorted(h['rates'],key=lambda k:(len(k),k))
def main_blocks():
    def decoded(key):
        r=len(key);lo=[m//16 for m in key];hi=[m%16 for m in key]
        assert r in (2,3)
        cases=[lo] if 0 not in lo else [[lo[0],m,lo[2]] for m in (5,7)]
        for row in cases:
            ms=tuple(row+hi[::-1])
            i=ids[2*r,ms]
            assert len(ports[i]) in [1,2]
            yield i
    keys={k:list(decoded(k)) for k in oldkeys()}
    assert len(keys)==83
    assert len({i for g in keys.values() for i in g})==sum(map(len,keys.values()))==92
    return keys
def directional(t):
    out=[]
    for row in rows:
        q={'GROUP':4,'PORT':12,'PAIR':6,'CENTER':0,'J':0}[row[0]]
        if not q:out.append(row)
        else:out.append(row[:-q]+[row[k+t] for k in range(-q,0,2) for v in range(2)])
    return read_table(out)
def degree(m):return bin(m).count('1')
def multiplicity(t,m,n,d):
    # A sweep may use only two of the three edges at a branch.
    for x,y in ((m,d+2),(n,d)):
        if degree(x)!=3:continue
        plus=[e for e in range(4) if x>>e&1 and e in (0,1+2*t)]
        if (y in plus)==(len(plus)==1):return 0
    return 1 if max(degree(m),degree(n))==4 else 2
def side(t,k,keys):
    nm,id0,site,ordt,nor,der,pp,ee,cent,spin=directional(t)
    assert nm==names[:N] and site==singles and list(ee)==list(link)
    valid=set(site.values())|{i for a in keys.values() for i in a}
    marg={e:multiplicity(t,*e) for e in ee}
    assert sum(v==0 for v in marg.values())==26
    valid|={489+j for j,e in enumerate(ee) if marg[e]}
    assert len(valid)==175
    for m in site:
        units=[max(marg[e] for e in marg if (m,d) in ((e[0],e[2]+2),(e[1],e[2]))) for d in range(4) if m>>d&1]
        assert sum(units)<=4
    inc=defaultdict(list)
    w={}
    for i in valid:
        size,ms=nm[i]
        w[i]=max(F(1),F(der[i],nor[i]))
        for p,(j,d,x) in enumerate(pp[i]):
            a=U if size==1 else upper(ordt[site[ms[j^1]]]) if size==2 else 0
            inc[d].append((i,p,ms[j],x,a))
    counts=0
    def inequalities():
        for d in (2,3):
            for i,p,m,x,a in inc[d]:
                for j,q,n,y,b in inc[d-2]:
                    z=nor[i]*nor[j]
                    h=F(cent[d]*z+S*(x[0]*y[1]+x[1]*y[0])+sum(c*x[2+r]*y[2+l] for r,l,c in spin[d]),S*z)
                    if a and b:h=min(h,F(ee[m,n,d-2]*a*b,U*z))
                    yield h,i,p,j,q
    A=defaultdict(F)
    for h,i,p,j,q in inequalities():
        counts+=1
        f=h*w[i]/(w[i]+w[j])
        A[i,p]=max(A[i,p],f)
        A[j,q]=max(A[j,q],h-f)
    assert all(A[i,p]+A[j,q]>=h for h,i,p,j,q in inequalities())
    costs={}
    vals={}
    for i in valid:
        assert ordt[i][0]==ordt[i][1] and nor[i]==ordt[i][0]*(1 if nm[i][0]==2 else S)
        v=F(der[i],nor[i])+sum(A[i,p] for p in range(len(pp[i])))
        vals[i]=v
        assert 0<v<16*k
        costs[i]=F(up(nor[i]*(16*k/(16*k-v))**16),U)
    print('sweep',t,'blocks',len(valid),'contacts',counts,'maximum v',[(s,round(max(float(vals[i]) for i in valid if nm[i][0]==s),3)) for s in (1,2,4,6)])
    ratios={}
    for l,e in enumerate(ee):
        m,n,d=e
        r=min(F(1),costs[489+l]/(costs[site[m]]*costs[site[n]])) if marg[e] else F(1)
        ratios[e]=r**marg[e]
    return costs,ratios
def root(x,n=2):
    u=int(B*float(x)**(1/n))+1
    while F(u,B)**n<x:u+=1
    while F(u-1,B)**n>=x:u-=1
    assert u>0 and F(u-1,B)**n<x<=F(u,B)**n
    return u
def panel(k,tilt=F(999,1000)):
    require_source()
    assert 1000<=k<=10000
    keys=main_blocks()
    a,c=side(0,k,keys)
    b,d=side(1,k,keys)
    W=[0]*16
    W[0]=B
    for m,i in singles.items():
        W[m]=root(a[i]*b[i]*tilt**2)
    H,V=([ [B]*16 for _ in range(16)] for j in range(2))
    for e in link:
        x,y,dr=e
        (H,V)[dr][x][y]=root(c[e]*d[e],8)
    assert all(0<x<=B for h in [H,V] for row in h for x in row)
    def weight(m,p,n):
        assert m&(1<<p) and n&(1<<(p^2))
        x,y=(m,n) if p>=2 else (n,m)
        return F((H,V)[p%2][x][y],B)
    rates={}
    for key,ind in keys.items():
        r=len(key)
        requested=0
        for i in ind:
            t,ms=names[i]
            assert t==2*r
            row,hi=ms[:r],tuple(reversed(ms[r:]))
            q=prod(F(W[m],B) for m in ms)
            for line in (row,hi):
                q*=prod(weight(x,2,y) for x,y in zip(line,line[1:]))
            q*=prod(weight(x,3,y) for x,y in zip(row,hi) if x&8)
            if r==3:q*=prod(F(rates.get(key[j:j+2],B),B) for j in range(2))
            q*=prod(min(weight(ms[j],p,x) for x in singles if x&(1<<(p^2))) for j,p,_ in ports[i])
            requested=max(requested,root(a[i]*b[i]*tilt**(2*t)/q**2))
        if requested<B:rates[key]=requested
    assert set(rates)<=set(keys) and all(0<x<B for x in rates.values())
    pack=[W,H,V,[[list(key),v] for key,v in sorted(rates.items())]]
    print('active prices',k,tilt,'rates',len(rates),sha256(json.dumps(pack,separators=(',',':')).encode()).hexdigest())
    return W,H,V,rates
if __name__=='__main__':
    for k in map(int,sys.argv[1:]):panel(k)
