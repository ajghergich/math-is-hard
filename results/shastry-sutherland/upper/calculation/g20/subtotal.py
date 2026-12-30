"""Reconcile private provisional component outputs. This makes no proof claim."""
from pathlib import Path
from fractions import Fraction as Q
import json,hashlib,argparse
length=10**12
M=10**6
S='25834bfce345d71c7a6c66c3a3c1cc96cf4e5531ac3529728ae43051ef89e780'
A=Path(__file__).resolve().parent
R=A.parent
L=R/'lead'
ID='e557128a2d258e5954b8eb6843a72dd862df1aa20f910a7ee04f8cc019212fbc'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):return json.loads(Path(p).read_text())
g=Q(3389,5000)
b=Q(500,499)
def base(folder=R/'allow'/'first-g20'):
    old=read(folder/'allowance.json')
    rep=read(folder/'rank2'/'compact6.json')
    assert sha(R/'ordinary'/'d20'/'g20'/'input.npy')==sha(folder/'input.npy')==ID==old['source_sha256']
    assert old['state_sha256']==rep['state_sha256']==S and Q(rep['g'])==Q(old['g'])==g
    assert Q(rep['b'])==b and Q(old['q_up'])==Q(3,250) and Q(old['q_down'])==1-1/b
    assert old['branches']==24 and old['explicit']==list(range(4,20,2)) and old['tail_first']==20
    assert set(rep['components'])=={'bowtie10','bowtie12','bowtieShort4','bowtieShort6','bowtieShort8','bowtieLong','dumbbell','thetaGeneric','theta4','theta6','theta8'}
    debit=[sum(Q(v[k]) for v in rep['components'].values()) for k in ('ordinary','marked')]
    assert debit==[Q(rep['ordinary_both']),Q(rep['marked'])]
    assert sum(Q(v['rational']) for v in old['component_costs'].values())==-Q(old['energy_per_cell']['rational'])
    vals=[]
    for k in ('positive_rooted','negative_rooted','energy_per_cell'):
        x=Q(old[k]['rational'])-debit[int(k=='energy_per_cell')]
        assert x==Q(rep['remaining'][k])
        vals.append(x*M)
    edge=Q(old['boundary_coefficient']['rational'])
    assert edge==Q(rep['boundary']['rational'])
    return vals,edge

def loose(size,c):
    n,x,y=c
    assert n==size and x>=0 and y>=0
    return M*n*b**(n-1)*x/2**66,M*b**n*y/2**66
def add(t):
    xs=list(t)
    return [sum(v[i] for v in xs) for i in (0,1)]
def subtotal(o):
    current,side=base()
    print('conditional room after ranks one and two',*[float(x) for x in current])
    def deduct(name,x,y):
        assert x>=0 and y>=0
        current[0]-=x;current[1]-=x;current[2]-=y
        print(name,'spend',float(x),float(y),'left',*[round(float(z),7) for z in current])
    tab=sha(o.table) if o.table else None
    def fits(z):
        assert z['data_sha']==tab and Q(z['b'])==b
        if 'g' in z:assert Q(z['g'])==g
    if o.finite:
        parts={};small=None
        for path in o.finite:
            z=read(path);fits(z)
            for k,r in z.get('parts',{}).items():
                assert k not in parts
                parts[k]=r
            if z.get('small'):
                assert small is None and len(z['small'])==513
                assert z['keys_digest']=='a6f93c204c3e6feb4c5888fb3d7428f0e13e89485fa9f04678a936230aef9bfc'
                small=z['small']
        if parts:
            assert set(map(int,parts))==set(range(2,8))
            calls=[[sum(x) for x in zip(*pieces)] for pieces in zip(*parts.values())]
            assert [n for n,x,y in calls]==[1927,6616,28942,100716,406185,1441676]
            deduct('12-17',*add(loose(n,(n,x,y)) for n,(_,x,y) in enumerate(calls,12)))
        if small:
            data={int(k):tuple(map(Q,v)) for k,v in read(o.direct).items()} if o.direct else {}
            assert all(0<=k<len(small) and len(v)==2 and min(v)>=0 for k,v in data.items())
            def pay(i,r):
                x,y=loose(r[0],r)
                if i in data:
                    t,u=data[i]
                    x=min(x,t*M);y=min(y,u*M)
                return x,y
            deduct('8-11 with '+str(len(data))+' explicit upper prices',*add(pay(i,r) for i,r in enumerate(small)))
    seen=set()
    for p in o.shortside:
        z=read(p);fits(z)
        for tag,_,x,y in z['items']:
            assert tag not in seen and Q(x)>0 and Q(y)>0
            seen.add(tag)
        deduct('short side '+Path(p).name,*add((Q(x),Q(y)) for _,_,x,y in z['items']))
    if o.band:
        z=read(o.band);fits(z)
        k=Q(read(o.band_price)['cap'])
        x=Q(z['charge'])*M
        deduct('band 16 to '+str(z['width']),x/b,k*x)
    for h in o.extra:
        name,x,y=h.split(',')
        deduct('manual forecast '+name,Q(x),Q(y))
    # Use an additional reserve for finite terms. A final proof requires a
    # bound for each signed placement, including the small direct choices.
    edge=(side+1)*M/length
    deduct('boundary plus temporary reserve',Q(0),edge)
    print('Remaining room on the supplied subset. Missing rows are unpaid. No bound follows from this diagnostic.')
    if min(current)>0:
        eps=current[2]/(4*M)
        limit=g/(1+2*eps)
        print('optimistic crossing with all remaining room unused',float(limit))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--table')
    p.add_argument('--finite',nargs='*')
    p.add_argument('--direct')
    p.add_argument('--shortside',nargs='*',default=[])
    p.add_argument('--band')
    p.add_argument('--band-price')
    p.add_argument('--extra',nargs='*',default=[])
    subtotal(p.parse_args())
