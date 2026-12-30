"""Pinned G20 costs and independent arithmetic for the geometric replacements."""
import ast, hashlib, json, re, sys
from fractions import Fraction as F
from math import factorial
from pathlib import Path
HERE = Path(__file__).resolve().parent
R = HERE.parent
M = 10**6
B = F(500,499)
T = F(999,1000)
C = F(368,1000)
D = 2**58
A = R/'allow/first-g20'
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_text())
def ceil(x):return -((-x)//1)
def up(x,g=10**11):return F(ceil(x*g),g)
def down(x,g=10**8):return F((x*g)//1,g)
def one(seq):
    x,=seq
    return x
def line(lines,tag):
    return one(z[len(tag):] for z in lines if z.startswith(tag))
def log(name):
    lines=(HERE/name).read_text().splitlines()
    assert lines[-2]=='exit 0' and not any('Warning:' in x for x in lines)
    return lines
def bad(f,*a):
    try:f(*a)
    except (AssertionError,KeyError,ValueError):return
    raise AssertionError('negative control accepted')
assert __debug__ and C*sum(F(1,factorial(j)) for j in range(8))>1
bill,ledger=map(read,[R/'g20/best6.json',R/'g20/ibest6.json'])
assert sha(R/'g20/best6.json')==ledger['bill']=='f41ee852609234e2be718aed89cb5aa55cd21074af3da6d49cc1c34f0755d41a'
assert sha(R/'g20/ibest6.json')=='4200690ecb12ff51c005fcc645b0727ae32468e54e4e2464521b0948ecf88b4e'
assert sha(A/'local.log')=='a49ddc504af21f9a1eca5085700447bf33882348f13497ae90af4e39a2a7aab6'
assert bill['L']==10**12 and F(bill['b'])==B and F(bill['g'])==F(3389,5000)
assert bill['state']==ledger['state']=='25834bfce345d71c7a6c66c3a3c1cc96cf4e5531ac3529728ae43051ef89e780'
for tag in ['minimum-fit.json','minimum-meta.json','row1.json','both.json','allowance.json']:
    path=one(k for k in bill['inputs'] if Path(k).name==tag)
    assert sha(R/path)==bill['inputs'][path]
allow=read(A/'allowance.json')
assert allow['state_sha256']==bill['state']
p1,m1=(up(F(allow[key])-F(rem)/M) for key,rem in zip(['q_up','q_down'],bill['remaining']))
r=1/(1-m1)
p,m=[up(x*(r/B)**3) for x in [p1,m1]]
assert [p,m]==[F(ledger[x]) for x in ['p','m']] and 1<r<B
sq=one(json.loads(z) for z in (A/'local.log').read_text().splitlines() if '"validated projected square"' in z)
s,S=map(F,sq['ordinary'])
d=F(sq['derivative'][1])
assert 0<s<=S and d<0 and 4*s*r**3<=p
h=[1-m+i*s/(1+p)**3 for i in range(5)]
H=[1+p-(4-i)*s*r**3 for i in range(5)]
lam=1/(B*h[1])
eta=h[3]/h[4]
assert T*h[1]>1 and 0<lam<1 and 0<eta<1 and all(h[j]<=eta*h[j+1] for j in (1,2,3))
def original(tag,n,t):
    x=F(bill['charges'][tag][1])
    y=x*lam**n*eta**(t+1)
    assert x-y==F(ledger['improvement'][tag])
    return y
def wide_bound(fields,t,o,stop):
    assert all(type(v)==int and 0<v<D for v in fields)
    f,g,j,k,l,a=[F(v,D) for v in fields[1:]]
    q=max((g+j)/(1-f),(l+a)/(1-k))
    assert 0<q<1 and stop>=30
    assert all(type(x)==int and 0<x<=y<D and type(y)==int for x,y in list(t.values())+list(o.values()))
    v={}
    for n,(x,y) in t.items():
        assert 1<=n<=7
        pair=F(x,D),F(y,D)
        while n<=stop:
            assert n not in v
            v[n]=pair
            x,y=pair
            u,w=g*x+j*y,l*x+a*y
            z=max(u/(1-f),w/(1-k))
            pair=u+f*z,w+k*z
            assert max(pair)==z<=q*max(v[n])
            n+=7
    total=F(0)
    for w in range(23,stop+1):
        joins=[(F(x,D),F(y,D),*v[w-i]) for i,(x,y) in o.items() if w-i in v]
        assert joins
        total+=min(x*u+y*z for x,y,u,z in joins)
        if w>stop-7:
            total+=min((x+y)*max(u,z) for x,y,u,z in joins)*q/(1-q)
    return total,q
def wide():
    lines=log('w1800.log')
    for path in [R.parent/'sprint6785-20261229/candidate/run.py',R/'g20/wide.py',R/'g20/band.py',*[HERE/(x+'.py') for x in ['widescan','extend','weighted2','caps']]]:
        assert line(lines,'input '+path.name+' ')==sha(path)
    assert line(lines,'active prices ')=='1800 999/1000 rates 83 e99a25bb3f22a631e4696c46d16e4309a11bd841948e7ba61cd93972dffbafb0'
    doc=json.JSONDecoder().raw_decode(line(lines,'stage verified sweeps '))[0]
    fields=doc['fields']
    assert line(lines,'stage middle (7550, 9300) ').startswith(str(fields)+' entry ')
    t,o=({int(i):tuple(p) for i,p in doc[x].items()} for x in ['terminals','openings'])
    assert set(t)=={6,7} and set(o)=={6,8,9,10,11}
    for i,pair in t.items():
        runs=[x.split(' budget ')[1] for x in lines if x.startswith(f'stage terminal {i} {pair} budget ')]
        assert pair[1]<=int(one(runs).split()[0])
    for i,pair in o.items():assert line(lines,f'stage opening {i} ').startswith(str(pair)+' time ')
    for mode,cols in [('m',[7]),('a',o),('t',t)]:
        for w in cols:
            assert 0<int(line(lines,f'stage arcs {w} {mode} ').split()[0])<130000000
            for b in ([False] if mode=='a' else [False,True]):
                assert sum(z.startswith(f'stage checked {mode} {w} {b} ') for z in lines)==(6 if mode=='t' else 1)
    bad(wide_bound,[D]+fields[1:],t,o,30)
    bad(wide_bound,fields,{6:t[6]},{6:o[6]},30)
    bad(wide_bound,fields[:1]+[D-1]+fields[2:],t,o,30)
    vol,q=wide_bound(fields,t,o,92)
    orig=original('width23+',41,39)
    gross=vol*C*1800*M
    assert gross<=F('1.791381251')
    return orig,gross*(h[1]*T)**-41*eta**40,gross,q
def display(tag,old,new):
    assert old>new
    gain=down(old-new)
    print(tag,'old >= %.8f new <= %.8f save >= %.8f'%(float(down(old)),float(up(new,10**8)),float(gain)))
    return gain
