"""Rebuild prices from physical mask tuples. Compare to the generated transfer tables."""
from invoices import *
from math import isqrt,prod
from collections import defaultdict
import itertools
assert sys.argv[1:]==['X']
# Load the emitters only for the final equality checks.
import sides,extend
SCALE=2**60
U=SCALE**2
GRID=2**28
def rootceil(v):return isqrt(v-1)+1 if v else 0
raw=read(R/'methods/highrank/d20/runs/d20/g20/patched/minimum-fit.json')
meta=read(R/'methods/highrank/d20/runs/d20/g20/patched/minimum-meta.json')
assert meta['state']==bill['state'] and not meta['native'] and len(raw)==1683
spec=[F(str(v))*F('1.00001')+F(1,10**12) for v in meta['special'][:4]]
assert spec==list(map(F,read(R/'g20/row1.json')['special']))
groups,ports,pairs,cent,spin={},{},{},{},defaultdict(dict)
ids={}
for kind,*fields in raw:
    if kind=='GROUP':
        i,n,*rest=fields
        key=(n,*rest[:-4])
        assert i not in ids and key not in groups
        ids[i]=key
        groups[key]=rest[-4:]
        ports[key]={}
    elif kind=='PORT':
        i,j,k,*vals=fields
        assert (j,k) not in ports[ids[i]]
        ports[ids[i]][j,k]=vals
    elif kind=='PAIR':
        m0,m1,d0,*values=fields
        assert (m0,m1,d0) not in pairs
        pairs[m0,m1,d0]=values
    elif kind=='J':
        k0,x,y,c0=fields
        assert (x,y) not in spin[k0]
        spin[k0][x,y]=c0
    else:
        assert kind=='CENTER'
        cent[fields[0]]=fields[1]
bits=lambda m:{i for i in range(4) if m>>i&1}
singles={i for i in range(16) if len(bits(i))>=2}
assert {(1,i) for i in singles}=={i for i in groups if i[0]==1}
assert set(pairs)=={(i,j,d) for i,j,d in itertools.product(singles,singles,(0,1)) if d+2 in bits(i) and d in bits(j)}
for m0 in singles:
    assert set(ports[1,m0])=={(0,e) for e in bits(m0)}

def footprint(tup):
    body=tup[1:]
    w=len(body)//2
    assert w in (2,3)
    loc=[(i,0) for i in range(w)]+[(i,1) for i in reversed(range(w))]
    edges=[]
    outside=set()
    for i,(x,y) in enumerate(loc):
        for d in bits(body[i]):
            dx,dy=[(-1,0),(0,-1),(1,0),(0,1)][d]
            if (x+dx,y+dy) in loc:
                j=loc.index((x+dx,y+dy))
                assert d^2 in bits(body[j])
                if d>=2:edges.append((body[i],body[j],d-2))
            else:outside.add((i,d))
    assert outside==set(ports[tup])
    return edges

def forced(rates):
    out={}
    for key in rates:
        w=len(key)
        for first in itertools.product(*[([m>>4] if m>=16 else [5,7]) for m in key]):
            top=[i%16 for i in key]
            mask=(2*w,*first,*reversed(top))
            assert mask in groups and mask not in out
            assert all(3 in bits(x) for x in (first[0],first[-1]))
            assert all(2 in bits(x) for x in first[:-1]+tuple(top[:-1]))
            assert all((3 in bits(m1))==(k>=16) for m1,k in zip(first,key))
            assert len(ports[mask]) in (1,2)
            out[mask]=(key,footprint(mask))
    assert len(out)==92 and len(rates)==83
    return out

def multi(t,edge):
    minority=[{7:2,11:3,13:0,14:1},{7:0,11:1,13:2,14:3}][t]
    i,j,d=edge
    if minority.get(i)==d+2 or minority.get(j)==d:return 0
    return 1 if 15 in [i,j] else 2

def prices(t,blocks):
    """Return the weighted prices. Use t=2 for the band."""
    band=t==2
    k=1100 if band else 1800
    def cross(a):return a[0]*a[1] if band else a[t]**2
    def upper(a):return rootceil(cross(a)*U)
    normal,whole,der,aff,exempt={},{},{},{},{}
    def basic(key):
        v=groups[key]
        normal[key]=isqrt(cross(v[:2])*U)
        whole[key]=F(rootceil(cross(v[:2])),SCALE)
        der[key]=upper(v[2:])
        aff[key]={port:[upper(a[j:j+2]) for j in range(0,12,2)] for port,a in ports[key].items()}
    for m0 in singles:
        basic((1,m0))
        exempt[1,m0]={0:U}
        if band and len(bits(m0))==2:
            key=(-1,m0)
            whole[key]=spec[0]
            normal[key]=int(U*spec[0])
            der[key]=ceil(U*spec[1])
            aff[key]=aff[1,m0]
            exempt[key]={0:U}
    for key in blocks:
        basic(key)
        exempt[key]=defaultdict(int)
    if not band:
        for m0 in singles:
            loads=defaultdict(int)
            for e in pairs:
                for i,d in [(e[0],e[2]+2),(e[1],e[2])]:
                    if i==m0:loads[d]=max(loads[d],multi(t,e))
            assert sum(loads.values())<=4
    for e,rates in pairs.items():
        a,b,d=e
        if (d!=0 if band else not multi(t,e)):continue
        key=(2,a,b,d)
        ab=[min(groups[1,a][i]*groups[1,b][i],rates[i]*SCALE) for i in range(2)]
        normal[key]=isqrt(cross(ab))
        whole[key]=F(rootceil(cross(ab)),U)
        der[key]=upper(rates[4:])
        aff[key]={}
        exempt[key]={}
        for i,m0,opposite,shared in [(0,a,b,d+2),(1,b,a,d)]:
            other=upper(groups[1,opposite][:2])
            exempt[key][i]=other
            for (_,j),v in aff[1,m0].items():
                if j!=shared:aff[key][i,j]=[(u*other+U-1)//U for u in v]
    assert len(normal)==(158 if band else 175)
    alpha={}
    for key,x in normal.items():
        assert 0<x<=U*whole[key] and der[key]>0
        size=key[0]
        if band:
            body=key[1:-1] if size==2 else key[1:]
            alpha[key]=50 if size==4 and der[key]>15*x else 7 if 15 in body else 2 if size>=2 else 1
        else:alpha[key]=max(F(1),F(der[key],x))
    end=defaultdict(list)
    for key,wires in aff.items():
        for slot,vec in wires.items():
            j,k0=slot
            end[k0].append((key,slot,key[j+1],vec,exempt[key][j]))
    offers=defaultdict(F)
    needed={}
    for dr in (2,3):
        for a0,b0 in itertools.product(end[dr],end[dr-2]):
            ka,pa,ma,x,ra=a0
            kb,pb,mb,y,rb=b0
            den=normal[ka]*normal[kb]
            if ka[0]==kb[0]==-1:
                z=spec[3]*U**2/den
            else:
                c=F(x[0]*y[1]+x[1]*y[0],den)
                c+=sum(F(v*x[2+i]*y[2+j],SCALE*den) for (i,j),v in spin[dr].items())
                z=c+F(cent[dr],SCALE)
                if ra and rb:
                    direct=upper(pairs[ma,mb,dr-2][2:4])
                    z=min(z,F(direct*ra*rb,U*den))
            assert z>0
            needed[ka,pa,kb,pb]=z
            for l,w in [(ka,pa),(kb,pb)]:
                offers[l,w]=max(offers[l,w],z*alpha[l]/(alpha[ka]+alpha[kb]))
    assert len(needed)==(24592 if band else 22671)
    def check(o):
        for (a,p,b,q),z in needed.items():assert o[a,p]+o[b,q]>=z
    check(offers)
    bad(check,defaultdict(F))
    costs={}
    for key,wires in aff.items():
        v=F(der[key],normal[key])+sum(offers[key,w] for w in wires)
        assert 0<v<16*k
        rate=whole[key]*(1-v/(16*k))**-16
        costs[key]=rate if band else up(rate,U)
    print('reconstructed',t,'blocks',len(normal),'port budgets',len(offers),'contact checks',len(needed),'zero rejected')
    return costs
def check_band():
    square={(4,*p) for p in itertools.product(*[[m0 for m0 in singles if z&m0==z] for z in [12,9,3,6]]) if 9<=sum(len(bits(m0)) for m0 in p)<=11}
    assert len(square)==92
    for key in square:assert len(footprint(key))==4
    prices2=prices(2,square)
    unit,pair,faces,special=sides.exact_prices(1100)
    assert unit=={m0:ceil(2**18*prices2[1,m0]) for m0 in singles}
    assert pair=={(i,j):ceil(2**18*prices2[2,i,j,0]) for i,j,d0 in pairs if d0==0}
    assert faces=={ms[1:]:prices2[ms] for ms in square}
    assert special==up(max(prices2[-1,m0] for m0 in singles if len(bits(m0))==2),10**8)
    assert special==F(739729,6250000)
    flip=lambda m0:sum(1<<(i if i%2==0 else i^2) for i in bits(m0))
    def price(x,y):return F(max(pair[x,y],pair[flip(x),flip(y)]),2**18)
    tags=defaultdict(F)
    for _,x,y,n0,z in square:
        for i,j,l,u in [(x,y,z,n0),(flip(z),flip(n0),flip(x),flip(y))]:
            tag=len(bits(i))+len(bits(j))-4,l,u
            if tag[0]>2:continue
            ratio=faces[x,y,n0,z]/(price(i,j)*price(l,u))
            tags[tag]=max(tags[tag],min(F(1),up(ratio,10**5)))
    print('band PASS',len(unit),'singles',len(pair),'pairs',len(faces),'squares',len(tags),'nonisolated tag keys, max',max(tags.values()),'scalar',special)
def check_wide():
    W,H,V,rates=extend.panel(1800)
    blob=json.dumps([W,H,V,[[list(key),v] for key,v in sorted(rates.items())]],separators=(',',':')).encode()
    assert hashlib.sha256(blob).hexdigest()=='e99a25bb3f22a631e4696c46d16e4309a11bd841948e7ba61cd93972dffbafb0'
    blocks=forced(rates)
    Z=[prices(t,blocks) for t in (0,1)]
    def grid(x,y,k):
        assert 0<x<=GRID and F(x-1,GRID)**k<y<=F(x,GRID)**k
    for i in singles:grid(W[i],Z[0][1,i]*Z[1][1,i]*T**2,2)
    E={}
    for e in pairs:
        i,j,d0=e
        prod8=F(1)
        for t in range(2):
            copies=multi(t,e)
            if copies:prod8*=min(F(1),Z[t][2,*e]/Z[t][1,i]/Z[t][1,j])**copies
        k=(H,V)[d0][i][j]
        grid(k,prod8,8)
        E[e]=F(k,GRID)
    req=defaultdict(F)
    for body,(key,edges) in blocks.items():
        base=prod(F(W[i],GRID) for i in body[1:])*prod(E[e] for e in edges)
        for i,k in ports[body]:
            m0=body[i+1]
            base*=min(E[(m0,n0,k-2) if k>=2 else (n0,m0,k)] for n0 in singles if k^2 in bits(n0))
        if len(key)==3:base*=prod(F(rates.get(q,GRID),GRID) for q in [key[:2],key[1:]])
        req[key]=max(req[key],Z[0][body]*Z[1][body]*T**(2*body[0])/base**2)
    for i in req:grid(rates[i],req[i],2)
    assert all(0<rate<GRID for rate in rates.values())
    bad(grid,min(rates.values())-1,req[min(rates,key=rates.get)],2)
    print('wide PASS',len(singles),'sites',len(E),'edges',len(req),'discounts',len(blocks),'mask patterns, lower correction rejected')
check_band()
check_wide()
