"""Price disjoint G20 improvements while keeping the original ordinary and boundary bills."""
from pathlib import Path
from fractions import Fraction as F
from math import isqrt
import json,argparse,sys
S=Path(__file__).resolve().parent
R=S.parent
G=R/'g20'
H=R/'methods/highrank/d20'
A=R/'allow/first-g20'
sys.path[:0]=[str(x) for x in (R/'review2',R/'polar',H,R/'geometric')]
from balance import data,one,sha
from endpoint import read
from affine import check_dimer,convert
from interior import rows
import verify_ends
import cfinal_short as cs
import strips
U=10**6
assert __debug__
def floor(x,k=10**8):return F((k*x)//1,k)

def base():
    f=G/'best6.json'
    d=G/'ibest6.json'
    b=data(f)
    i=data(d)
    old=data(G/'dbest6.json')
    g,prev=read(f,d)
    assert prev==F(i['total'])==F(old['millionths'])
    assert old['dimer']==check_dimer(b) and old['state']==b['state']==i['state']==cs.STATE
    assert sha(f)==old['bill']==i['bill'] and sha(d)==old['interior']
    assert convert(g,prev).items()<=old.items() and F(old['endpoint'])==F(677745,U)
    assert F(b['b'])==F(500,499) and g==F(3389,5000)
    for f,h in b['inputs'].items():assert sha(R/f)==h
    s=F(one(t for t in rows(A,'local') if t['stage']=='validated projected square')['ordinary'][0])
    ph,mh=map(F,[i['p'],i['m']])
    lo=[1-mh+j*s/(1+ph)**3 for j in range(5)]
    lam,eta=1/(F(b['b'])*lo[1]),lo[3]/lo[4]
    assert 0<lam<1 and 0<eta<1 and lo==strips.h
    def factor(n,t=0):return lam**n*eta**(1+max(t,1+isqrt(4*n-1)))
    return b,i,g,prev,factor

def rank(b,i,factor,eight):
    src=A/'rank2/compact6.json'
    t=data(src)
    z=data(R/'tailgain/three.json')
    assert sha(src)==b['inputs'][str(src.relative_to(R))]==z['baseline_sha256']
    assert sha(R/'tailgain/three.json')=='7ce2e9f189aa7b9c370bc0c1d3537d4aa6361806fcce6f7c7da876680d5eda85'
    def match(v):
        assert v['state_sha256']==b['state'] and all(F(v[j])==F(b[j]) for j in ['b','g'])
    match(t);match(z)
    old=t['components']
    assert len(old)==11 and U*F(t['marked'])*(1-factor(6))==F(i['improvement']['absolute rank two'])
    assert set(z['replacements'])==set(z['saving'])=={'thetaGeneric','dumbbell','bowtieLong'}
    save={}
    for k in ['ordinary','marked']:
        def delta(key,v,k=k):
            y=F(v[k])
            assert F(old[key][k])>y>0
            return F(old[key][k])-y
        for key,v in z['replacements'].items():assert delta(key,v)==F(z['saving'][key][k])
        assert sum(delta(key,v) for key,v in z['replacements'].items())==F(z['total'][k])
    for key in sorted(z['replacements']):save[key]=U*F(z['saving'][key]['marked'])*factor(6)
    if eight:
        q=data(A/'extra8/compact8.json')
        match(q)
        assert data(A/'extra8/inherited.json')==t
        assert set(q['components'])==set(old) and [k for k in old if old[k]!=q['components'][k]]==['theta8']
        assert (R/'lead/upper20.log').read_text().splitlines()[-2]=='exit 0'
        save['theta8']=U*delta('theta8',q['components']['theta8'],'marked')*factor(6)
    assert 0<sum(save.values())<U*F(t['marked'])*factor(6)
    return save

def short(prev):
    fn=cs.price
    gains=[]
    def collect(prior,delta):
        assert prior==prev
        gains.append(delta*U)
        return fn(prior,delta)
    try:
        cs.price=collect
        cs.main('best6',True)
    finally:cs.price=fn
    assert len(gains)==4 and all(0<x<y for x,y in zip(gains,gains[1:]))
    assert floor(gains[-1],10**9)==F('14.102917441')
    return gains[-1]

def large(b,i):
    a,v,_=strips.band()
    d,w,_,_=strips.wide()
    out={}
    for tag,cost,new in [('band16..22',a,v),('width23+',d,w)]:
        assert cost==F(b['charges'][tag][1])-F(i['improvement'][tag])
        assert cost>new>0
        out[tag]=cost-new
    assert sum(map(floor,out.values()))==strips.check()==F('34.29874780')
    return out

def score(eight):
    b,i,g,prev,factor=base()
    gains=rank(b,i,factor,eight)
    narrow=verify_ends.verify(b,i,factor)
    gains['widths2to6']=sum(narrow[w] for w in (5,6))
    gains['widths7to15']=sum(narrow[w] for w in narrow if w>=7)
    gains.update(large(b,i))
    gains['finite_and_signed']=short(prev)
    # Start with a downward rounding of the available energy margin.
    # Apply the same downward rounding to each disjoint improvement.
    assert all(t>=floor(t)>0 for t in gains.values())
    lower={k:floor(v) for k,v in gains.items()}
    print('Lower gains in millionths per cell',[(k,float(v)) for k,v in lower.items()])
    cases={}
    for name,keys in [('two_ends',['widths2to6','widths7to15']),
                      ('broad_and_two_ends',['widths2to6','widths7to15','band16..22','width23+']),
                      ('three_rank_two',['bowtieLong','dumbbell','thetaGeneric']),
                      ('excluding_lobes',[k for k in lower if k!='dumbbell']),
                      ('excluding_finite',[k for k in lower if k!='finite_and_signed']),
                      ('excluding_large',[k for k in lower if k not in ('band16..22','width23+')]),
                      ('perimeter_six',[k for k in lower if k!='theta8']),
                      ('all',list(lower))]:
        assert len(set(keys))==len(keys)
        total=floor(prev)+sum(lower[k] for k in keys)
        print(name,format(float(total),'.8f'))
        z=convert(g,total)
        assert F(z['spin_slack'])>0
        cases[name]=dict(keys=keys,**z)
    y=cases['all']
    total=F(y['millionths'])
    assert total<=prev+sum(gains.values())
    print('G20 strict bound',float(F(y['endpoint'])),'room µ/cell at 0.6778',float(total))
    print('PASS disjoint interior replacements. Ordinary, boundary and dimer charges held fixed.')
    return dict(state=b['state'],prior=sha(G/'dbest6.json'),prior_floor=str(floor(prev)),
                lower_gains={k:str(v) for k,v in lower.items()},cases=cases)
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--eight',action='store_true')
    a.add_argument('--check',type=Path)
    a.add_argument('--save',type=Path)
    o=a.parse_args()
    value=score(o.eight)
    if o.save:
        with o.save.open('x') as f:json.dump(value,f,indent=2)
        assert data(o.save)==value
    if o.check:assert data(o.check)==value

