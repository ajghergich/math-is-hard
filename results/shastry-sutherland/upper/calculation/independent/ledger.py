"""Rebuild G20 replacements from frozen rows. Run in the push directory."""
import hashlib,json,sys,re,ast
from pathlib import Path
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import ceil, prod, isqrt
from functools import lru_cache
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(200000)
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def uniq(pairs):
    assert len(dict(pairs))==len(pairs)
    return dict(pairs)
def obj(p): return json.loads(Path(p).read_bytes(),object_pairs_hook=uniq)
def lines(p,prefix=''):return [r for r in Path(p).read_text().splitlines() if r.startswith(prefix)]
def records(p):return list(map(json.loads,lines(p,'{')))
def only(seq):
    a,=seq
    return a
U=10**6
L=10**12
def floor(v):return F(v*10**8//1,10**8)
def up(v):return F(ceil(v*10**11),10**11)
def fix(x): return format(float(x),'.12f')
B=F(500,499)
p0=F(3,250); m0=F(1,500); g=F(3389,5000)
state='25834bfce345d71c7a6c66c3a3c1cc96cf4e5531ac3529728ae43051ef89e780'
home=Path('allow/first-g20')
high=Path('methods/highrank/d20')
base=obj('g20/best6.json')
inter=obj('g20/ibest6.json')
prior=obj('g20/dbest6.json')
assert base['state']==inter['state']==prior['state']==state
assert (F(base['b']),F(base['g']),base['L'])==(B,g,L)
assert sha('g20/best6.json')==inter['bill']==prior['bill']
assert sha('g20/ibest6.json')==prior['interior']
assert all(sha(k)==v for k,v in base['inputs'].items())
assert F(prior['D'])==F(7,625)
prior_room=F(inter['total'])
assert F(prior['millionths'])==prior_room
p1,m1=[up(x-F(y)/U) for x,y in zip((p0,m0),base['remaining'])]
r=1/(1-m1)
p,m=[up(t*(r/B)**3) for t in (p1,m1)]
assert p==F(inter['p']) and m==F(inter['m'])
sq=only(x for x in records(home/'local.log') if x['stage']=='validated projected square')
s,S=map(F,sq['ordinary']); d=F(sq['derivative'][1])
h=[1-m+i*s/(1+p)**3 for i in range(5)]
H=[1+p-(4-i)*s*r**3 for i in range(5)]
eta=max(h[j]/h[j+1] for j in (1,2,3))
assert eta==h[3]/h[4]<1 and h[1]*F(999,1000)>1
@lru_cache(None)
def disc(n,w=0):
    diam=max(w,1+isqrt(4*n-1))
    return eta**(1+diam)/(B*h[1])**n
def old(key):return F(base['charges'][key][1])-F(inter['improvement'][key])
print('fixed p m h1 eta',*(fix(x) for x in (p,m,h[1],eta)))
totals={}
def replace(name,amount):
    assert name not in totals and amount>0
    totals[name]=floor(amount)
    print('credit',name,fix(amount))
six=obj(home/'rank2/compact6.json')
eight=obj(home/'extra8/compact8.json')
assert obj(home/'extra8/inherited.json')==six
assert all((x['state_sha256'],F(x['g']),F(x['b']))==(state,g,B) for x in [six,eight])
previous=six['components']
assert set(previous)==set(eight['components']) and len(previous)==11
assert [k for k,v in previous.items() if v!=eight['components'][k]]==['theta8']
for n,ref in [(6,six),(8,eight)]:
    pieces=[l.split() for l in lines('lead/upper20.log','exact-summand '+str(n)+' ')]
    assert len({e[3] for e in pieces})==len(pieces)=={6:82,8:480}[n]
    assert sum(int(e[-1]) for e in pieces)=={6:308,8:76}[n]
    assert [int(e[2]) for e in pieces]==list(range(len(pieces)))
    for i,name in [(4,'ordinary'),(5,'marked')]:
        assert all(F(row[i])>=0 for row in pieces)
        assert sum(F(row[i]) for row in pieces)==F(ref['components']['theta'+str(n)][name])
assert lines('review2/partial-6.txt','exact-summand 6 ')==lines('lead/upper20.log','exact-summand 6 ')
new2=obj('tailgain/new.json')
new2.update(obj('tailgain/dumbbell.json'))
assert new2==obj('tailgain/three.json')['replacements']
new2['theta8']=eight['components']['theta8']
assert F(six['marked'])==sum(F(row['marked']) for row in previous.values())
assert U*F(six['marked'])*(1-disc(6))==F(inter['improvement']['absolute rank two'])
for k in ('bowtieLong','dumbbell','thetaGeneric','theta8'):
    a,b=[F(v[k]['marked']) for v in (previous,new2)]
    print('gross rank two',k,fix(U*a),fix(U*b))
    replace(k,U*(a-b)*disc(6))

def narrow(rows,modern):
    price=defaultdict(F)
    seen=defaultdict(list)
    for tag,n,u,v in rows:
        w=int(tag[5:].split('-')[0])
        assert F(u)>0 and F(v)>0
        if w<=6:
            suffix=tag.split('-')[1]
            start=25 if suffix=='tail' else int(suffix)
            last=200 if start==25 else start
        else:
            a,z,end,stop=map(int,re.fullmatch(r'width(\d+)-(\d+)-end(\d+)-stop(\d+)',tag).groups())
            assert a==w and z=={11:12,13:15}.get(a,a)
            if modern:
                assert end==({7:12,8:12,9:11,10:11,11:10,13:9}[a] if not stop else 9)
            if stop:assert 0<=stop-1-2*end<=5
            start=max(2*a+2,18,2*end)
            last=(stop or 201)-1
        assert start==n and start<=last
        seen[w].extend(range(start,last+1))
        price[w]+=F(v)*disc(start,2*w if w>5 else 0)
    assert set(seen)=={5,6,7,8,9,10,11,13}
    assert all(sorted(seen[w])==list(range(max(18,2*w+2),201)) for w in seen)
    return price
orig=obj('shift/g20-end1/both.json')
start=narrow(orig['items'],False)
assert sum(start.values())==old('narrow')
new=defaultdict(F)
for axis,stems in enumerate([['distinct0','sev','eight-0','g9to15-0'],['distinct1','sevy','eight-1','g9to15-1']]):
    items=[]
    for stem in stems:
        doc=obj('polar/'+stem+'.json')
        trace='polar/'+stem+'.log'
        assert only(lines(trace,'saved ')).split()[1]==sha('polar/'+stem+'.json')
        assert lines(trace)[-2]=='exit 0'
        assert doc['state']==state and axis==doc['axis']
        assert all(orig[k]==doc[k] for k in ('data_sha','special_sha','b','g'))
        items+=doc['items']
    assert len(items)==25
    for w,v in narrow(items,True).items():new[w]+=v
print('narrow old and new',fix(sum(start.values())),fix(sum(new.values())))
for a,b in [(2,6),(7,15)]:
    replace('widths%dto%d'%(a,b),sum(start[w]-new[w] for w in start if a<=w<=b))

band='geometric/band16.log'
def bandrow(t):return only(lines(band,t))[len(t):].split()
tr,err,_,absolute=bandrow('fourth trace and radius ')
rho=F(bandrow('enclosed row norm ')[0])
assert F(tr)+F(err)+F(1,10**8)<rho**4 and F(absolute)<32
_,partial,_,res,_,norm=bandrow('step 13 ')
mass=F(bandrow('nano ')[0])/10**9
assert mass>(F(partial)/10**9+rho*(F(res)+F(norm))**2/(1-rho))*F('1.000009')
cap=F(8533,2500000000000)
assert mass<cap and lines(band,'nano ')==lines('geometric/reband.log','nano ')
C=F(46,125)
assert old('band16..22')==F(base['charges']['band16..22'][1])*disc(34,32)
replace('band16..22',old('band16..22')-U*C*1100*cap*eta**33/h[1]**34)
wide='geometric/w1800.log'
payload=json.JSONDecoder().raw_decode(only(lines(wide,'stage verified sweeps ')).split('sweeps ')[1])[0]
D=2**58
entry,a,b,c,d0,e,f=[F(v,D) for v in payload['fields']]
assert 0<entry<F(915,1000) and min(a,b,c,d0,e,f)>0 and max(a+b+c,d0+e+f)<1
q=max((b+c)/(1-a),(e+f)/(1-d0))
assert q<F('0.027100862')
for l in lines('geometric/rewide.log','replayed '):
    _,mode,width=l.split()[:3]
    assert l.endswith(str(payload['fields']) if mode=='m' else str(tuple(payload[{'t':'terminals','a':'openings'}[mode]][width])))
def table(kind):return {int(i):tuple(F(t,D) for t in row) for i,row in payload[kind].items()}
opening=table('openings')
terminal=table('terminals')
def sumwide(last):
    opt=defaultdict(list)
    for j,(x,y) in terminal.items():
        for n in range(j,last+1,7):
            for w,(u,v) in opening.items():
                if 23<=w+n<=last:opt[w+n].append((u*x+v*y,(u+v)*max(x,y)))
            l,r=b*x+c*y,e*x+f*y
            # Either branch can give the larger continuation. Solve both.
            X,Y=max(l/(1-a),l+a*r/(1-d0)),max(r/(1-d0),r+d0*l/(1-a))
            assert X==l+a*max(X,Y) and Y==r+d0*max(X,Y) and max(X,Y)<=q*max(x,y)
            x,y=X,Y
    assert set(opt)==set(range(23,last+1))
    return sum(min(u for u,v in vals)+(min(v for u,v in vals)*q/(1-q) if w>last-7 else 0) for w,vals in opt.items())
mass=sumwide(92)
assert 0<sumwide(113)<=mass
assert U*C*1800*mass<F('1.791381251')
print('wide entry, contraction, undiscounted',*(fix(x) for x in [entry,q,U*C*1800*mass]))
assert old('width23+')==F(base['charges']['width23+'][1])*disc(41,39)
replace('width23+',old('width23+')-U*C*1800*mass*eta**40/(F(999,1000)*h[1])**41)

# Evaluate marked payments from the three consecutive finite censuses.
def verts(row):
    return {(a,b) for x,y,u in row for a,b in [(x,y),(x+(u==2),y+(u==3))]}
def key(row):return hashlib.sha256(json.dumps(row,separators=(',',':')).encode()).hexdigest()
def weight(V,depth):
    return prod(F(L-max(z)+min(z)-2*depth,L) for z in zip(*V))
small=sorted(sorted(e) for e in obj('../test6785/lead/near-edges.json') if len(e)-len(verts(e))>=2)
assert len(small)==len({key(e) for e in small})==513
raw,mid,late,short=[obj(high/f) for f in ('finite-cuts17.json','cfinal1.json','frontier/full17.json','frontier/short-paths.json')]
assert raw['keys_digest']==mid['keys_digest']==late['keys_digest']==short['keys']==key(small)
assert mid['small']==late['small'] and short['option']=='paths'
assert mid['replacement']['old']==sha(high/'finite-cuts17.json')
assert late['replacement']['old']==sha(high/'cfinal1.json')
assert late['replacement']['chain']==sha(high/'frontier/chain6.jsonl')
assert late['replacement']['mode']=='twirl'
paid={int(i):tuple(map(F,x)) for i,x in obj('small/higher/atoms/direct42.json').items()}
assert len(paid)==42 and {str(k):list(map(str,v)) for k,v in paid.items()}==obj(high/'direct42.json')
y={}
for src in ['small/higher/g20/g24.log','small/higher/atoms/g16.log','small/higher/g20/more1.log']:
    for row in records(src):
        if row.get('event')!='graph':continue
        i=row['i']
        assert i not in y and row['key']==key(small[i])
        n=len(verts(small[i]))
        w,r0,a,h0=[F(float.fromhex(s)) for s in row['dyadic']]
        assert paid[i]==(n*B**(n-1)*(abs(w)+r0),B**n*(abs(a)+h0))
        y[i]=a+h0
assert len(y)==38 and set(paid)-set(y)=={51,59,73,304}
assert len(raw['small'])==len(mid['small'])==len(short['items'])==len(small)
smallfees=[F(0)]*3
neg=F(0)
negkeys=[]
changed=Counter()
for i,G in enumerate(small):
    sites=verts(G);n=len(sites)
    z0,z1,z2=[x[i] for x in (raw['small'],mid['small'],short['items'])]
    assert 8<=n<=11 and all(z[0]==n for z in (z0,z1,z2))
    assert z0[1]==z1[1]>=z2[1]>0 and z0[2]>=z1[2]>=z2[2]>0
    fees=[F(z[2],2**66)*B**n for z in (z0,z1,z2)]
    if i in paid:fees=[min(v,paid[i][1]) for v in fees]
    if i in y:
        fees[1:]=[min(v,B**n*max(0,y[i])) for v in fees[1:]]
        if y[i]<0:
            assert fees[1]==fees[2]==0
            neg-=y[i]*weight(sites,0)/(1+p0)**n
            negkeys.append(i)
    for j,x in enumerate(fees):smallfees[j]+=disc(n)*x
    if fees[1]>fees[2]:changed[n]+=1
assert len(negkeys)==11 and smallfees[0]*U==old('8..11')
print('small before after chains',*(fix(x*U) for x in smallfees),'improving counts',dict(sorted(changed.items())))
print('negative keys',negkeys,'placement gain',fix(U*neg))
medium=[F(0)]*3
assert set(raw['parts'])==set(mid['parts'])==set(late['parts'])==set('234567')
for n,num in enumerate([1927,6616,28942,100716,406185,1441676],12):
    x=[0]*3
    count=0
    for w in '234567':
        aa,bb,cc=[t['parts'][w][n-12] for t in (raw,mid,late)]
        assert aa[0]==bb[0]==cc[0]>=0
        assert aa[1]==bb[1]>=cc[1]>=0 and aa[2]>=bb[2]>=cc[2]>=0
        count+=aa[0]
        x=[a+z[2] for a,z in zip(x,(aa,bb,cc))]
    assert count==num
    cost=[disc(n)*B**n*F(y0,2**66) for y0 in x]
    medium=[a+b for a,b in zip(medium,cost)]
    print('medium',n,num,'return',fix(U*(cost[1]-cost[2])))
assert U*medium[0]==old('12..17')
print('medium before after chains',*(fix(U*x) for x in medium))

# Count translations by anchoring each possible root at the deleted vertex.
quad=frozenset([(0,0),(0,1),(1,0),(1,1)])
branches=sorted([z for z in records(home/'branch-0.log') if z.get('stage')=='certified short branch' and z['index']<4],key=lambda z:z['index'])
shapes=[frozenset(tuple(t) for t in z['sites']) for z in branches]
assert len(set(shapes))==4 and list(map(len,shapes))==[6,6,7,7]
for z,V in zip(branches,shapes):
    wo,wr,mo,mr=map(F,z['raw'])
    assert 0<F(z['w'][0])<=wo-wr and mo+mr<=F(z['d'][1])<0
    assert len(z['geometry'])==len(V)+1
def copies(V,x):
    return {frozenset((i+x[0]-a,j+x[1]-b) for i,j in V) for a,b in V}
def count(x,G):return sum(not bool(Q & G) for Q in copies(quad,x))
def profile(V,skip=frozenset()):
    return [count(x,skip|{v for v in V if v<x}) for x in sorted(V)]
def nested(V):
    result=F(1)
    for x in sorted(V):
        deleted={t for t in V if t<x}
        upper=1+p
        for Q in copies(quad,x):
            retained=0 if Q&deleted else 1/prod(h[k] for k in profile(Q-{x},deleted|{x}))
            assert 0<=retained<=r**3
            upper-=s*(r**3-retained)
        for W,z in zip(shapes,branches):
            unavailable=len(W)-sum(1 for T in copies(W,x) if not T&deleted)
            upper-=unavailable*F(z['w'][0])*r**(len(W)-1)
        assert h[count(x,deleted)]<=upper<=H[count(x,deleted)]
        result*=upper
    return result
assert profile(quad)==[4,2,2,1] and d<0
square=weight(quad,2)*d*(1/prod(H[k] for k in profile(quad))-1/nested(quad))
shorts=F(0)
for V,z in zip(shapes,branches):
    n=len(V)
    oldden=(1+p-F(2*n-2,n)*s*r**3)**n
    shorts+=weight(V,2)*F(z['d'][1])*(1/oldden-1/nested(V))
cyc=only(z for z in records(home/'cycles-explicit16.log') if z.get('perimeter')==6)
assert cyc['count']==2 and F(cyc['energy_upper'])>0
for V in shapes[:2]:
    ks=profile(V)
    assert sorted(ks)==[1,1,2,2,2,4]
    assert all(H[k]<=1+p0-(4-k)*S*B**3 for k in ks)
    frac=prod(1-m0+k*S/(1+p0)**3 for k in ks)/prod(h[k] for k in ks)
    assert 0<frac<1
cyc6=weight(shapes[0],1)*(1-frac)*F(cyc['energy_upper'])
assert weight(shapes[0],1)==weight(shapes[1],1)
finite=smallfees[0]-smallfees[1]+medium[0]-medium[1]+neg
print('finite, square, branches, two six-cycles',*(fix(U*x) for x in (finite,square,shorts,cyc6)))
replace('finite_and_signed',U*(finite+square+shorts+cyc6))
replace('small_paths',U*(smallfees[1]-smallfees[2]))
replace('medium_paths',U*(medium[1]-medium[2]))
# Verify a closed sum rather than relying on an incremental credit for each step.
direct_gain=U*(smallfees[0]+medium[0]-smallfees[2]-medium[2]+neg+square+shorts+cyc6)
assert direct_gain==U*(finite+square+shorts+cyc6+smallfees[1]-smallfees[2]+medium[1]-medium[2])
def checks(row,mass,dd):
    def slack(t):return (t*mass-4*U*(g-t)*(dd+F(3,8)))/(4*g)
    q=g*4*U*(dd+F(3,8))/(mass+4*U*(dd+F(3,8)))
    endpoint=F(1+q*U//1,U)
    assert endpoint==F(row['endpoint']) and 0<endpoint<g
    assert q==F(row['threshold']) and slack(q)==0
    assert slack(endpoint)==F(row['spin_slack'])>0>=slack(endpoint-F(1,U))
    return endpoint,slack(endpoint),slack(endpoint-F(1,U))
for name,num in [('pre6',8),('full8',9),('paths',11)]:
    table=obj('review3/'+name+'.json')
    expected={k:v for k,v in totals.items() if (name=='paths' or not k.endswith('_paths')) and (name!='pre6' or k!='theta8')}
    assert F(table['prior_floor'])==floor(prior_room)
    assert len(expected)==num and expected=={k:F(v) for k,v in table['lower_gains'].items()}
    assert table['state']==state and set(table['cases']['all']['keys'])==set(expected)
    for k,row in table['cases'].items():
        keys=row['keys']
        assert len(keys)==len(set(keys)) and set(keys)<=set(expected)
        m0=floor(prior_room)+sum(expected[h] for h in keys)
        assert m0==F(row['millionths']) and F(row['D'])==F(7,625) and F(row['g'])==g
        print(name,k,fix(m0),*(fix(x) for x in checks(row,m0,F(7,625))))
    if name=='paths':
        alt=table['universal']
        print('universal',*(fix(x) for x in checks(alt,floor(prior_room)+sum(expected.values()),F(1,8))))
        assert F(table['cases']['all']['spin_slack'])>F('0.49206429')
assert len(totals)==11
print('PASS independent marked payments, both dimer bounds and all rational grid comparisons')
