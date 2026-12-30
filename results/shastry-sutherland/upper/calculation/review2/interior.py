"""Reprice interior translates by size, aspect class and signed short branches."""
from fractions import Fraction as F
from pathlib import Path
from math import isqrt
import json,argparse
from balance import sha,data,one,R
U=10**6
def rows(d,n):
    z=(d/(n+'.log')).read_text().splitlines()
    assert z[-1].startswith('Completed ')
    return [json.loads(x) for x in z if x.startswith('{')]
def solve(p,save=None):
    bill=data(p)
    def path(prefix):
        f=one(t for t in bill['inputs'] if Path(t).name.startswith(prefix) and t.endswith('.json'))
        assert sha(R/f)==bill['inputs'][f]
        return R/f
    def first(f):return data(path(f))
    folder=path('allowance').parent
    base=first('allowance')
    compact=first('compact')
    state=bill['state']
    assert state==base['state_sha256']==compact['state_sha256']
    L=bill['L'];b=F(bill['b']);g=F(bill['g'])
    assert F(base['g'])==g==F(compact['g']) and b==F(compact['b'])
    half=first('both')
    finite=first('fin')
    assert L==10**12 and half['data_sha']==finite['data_sha']==sha(path('minimum-fit'))
    R0,R1,E=map(F,bill['remaining'])
    assert R0>0 and R1>0
    p1=F(base['q_up'])-R0/U
    m1=F(base['q_down'])-R1/U
    assert b==1/(1-F(base['q_down']))>1 and 0<p1<F(base['q_up']) and 0<m1<F(base['q_down'])
    # Round upwards to limit the number of digits in all powers.
    up=lambda x:-((-x*10**11)//1)/F(10**11)
    p1,m1=up(p1),up(m1)
    r=1/(1-m1)
    assert 1<=r<=b
    ph,mh=up(p1*(r/b)**3),up(m1*(r/b)**3)
    assert 0<ph<=p1 and 0<mh<=m1
    sq=one(x for x in rows(folder,'local') if x['stage']=='validated projected square')
    s,d=F(sq['ordinary'][0]),F(sq['derivative'][1])
    lo=[1-mh+i*s/(1+ph)**3 for i in range(5)]
    hi=[1+ph-(4-i)*s*r**3 for i in range(5)]
    assert s>0 and d<0 and 4*s*r**3<=ph
    assert min(lo)>0 and all(x<=y for x,y in zip(lo,hi))
    lam=1/(b*lo[1]);eta=lo[3]/lo[4]
    assert 0<lam<1 and 0<eta<1 and all(lo[i]<=eta*lo[i+1] for i in (1,2,3))
    def factor(n,t=0):
        return lam**n*eta**(1+max(t,1+isqrt(4*n-1)))
    cycle=one(x for x in rows(folder,'cycles-explicit16') if x.get('perimeter')==4)
    assert F(cycle['rooted_positive_upper'])>=4*s*b**3
    improvement={'square':U*(F(cycle['energy_upper'])-d/(hi[4]*hi[2]**2*hi[1]))}
    signed=F(0)
    guard=40*b**4*max(map(abs,map(F,sq['derivative'])))
    for idx in range(0,24,6):
        name='branch-'+str(idx)
        group=[x for x in rows(folder,name) if x['stage']=='certified short branch']
        assert [x['index'] for x in group]==list(range(idx,idx+6))
        fee=F(0)
        for x in group:
            n=x['vertices'];l,u=map(F,x['d'])
            assert 6<=n<=8 and l<=u and x['edges']==n+1
            cap=1+ph-(2-F(2,n))*s*r**3
            assert 0<cap<=hi[4]
            fee+=u*(b**n*factor(n) if u>=0 else 1/cap**n)
            guard+=(8*n+8)*b**n*max(abs(l),abs(u))
        signed+=F(base['component_costs'][name]['rational'])-fee
    improvement['signed branches']=U*signed
    c={k:F(w) for k,(v,w) in bill['charges'].items()}
    rank=F(compact['marked'])*U
    improvement['absolute rank two']=rank*(1-factor(6))
    direct=[x for x in bill['inputs'] if x.startswith('small/')]
    direct=data(R/one(direct)) if direct else {}
    def raw(n,a):
        return F(a,2**66)*U*b**n
    for key,series in [
        ('8..11',[(n,min(raw(n,a),F(direct[str(i)][1])*U if str(i) in direct else raw(n,a))) for i,(n,_,a) in enumerate(finite['small'])]),
        ('12..17',[(n,raw(n,a)) for part in finite['parts'].values() for n,(_,_,a) in enumerate(part,12)])]:
        assert sum(x for n,x in series)==c[key]
        improvement[key]=sum(x*(1-factor(n)) for n,x in series)
    narrow=F(0)
    assert sum(F(t[3]) for t in half['items'])==c['narrow']
    for tag,n,_,x in half['items']:
        assert tag.startswith('width')
        w=int(tag[5:].split('-')[0])
        if w<=6:
            entry=tag.split('-')[1]
            assert n==(int(entry) if entry!='tail' else 25)
        else:
            assert n==max(18,2*int(tag.split('-end')[1].split('-')[0]),2*w+2)
        narrow+=F(x)*(1-factor(n,2*w if w>5 else 0))
    improvement['narrow']=narrow
    for key,w in [('band16..22',16),('width23+',23)]:
        improvement[key]=c[key]*(1-factor(w+16+2,w+16))
    guard+=4*(rank+sum(c.values()))/U
    assert guard<1
    total=E+sum(improvement.values())-F(U,L)
    print('reduced p,m',float(ph),float(mh),'boundary extra <=',float(guard),'charged 1/L')
    print('returns per cell in millionths',[(k,round(float(v),7)) for k,v in improvement.items()])
    print('revised conditional energy room in millionths',float(total))
    if total<=0:return
    threshold=g/(1+total/(2*U))
    endpoint=F(1+int(U*threshold),U)
    assert threshold<endpoint<=g
    slack=(endpoint/g*(2*U+total)-2*U)/4
    assert slack>0
    print('sufficient above',float(threshold),'endpoint',str(endpoint),float(endpoint),'spin margin in millionths',float(slack))
    obj=dict(bill=sha(p),state=state,p=str(ph),m=str(mh),improvement={k:str(x) for k,x in improvement.items()},
             total=str(total),threshold=str(threshold),endpoint=str(endpoint),spin_slack=str(slack))
    if save:
        with save.open('x') as f:json.dump(obj,f,indent=2)
        assert data(save)==obj
    return obj
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('file',type=Path)
    ap.add_argument('--save',type=Path)
    o=ap.parse_args()
    assert __debug__
    solve(o.file,o.save)
