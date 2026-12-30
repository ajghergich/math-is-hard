"""Convert a per-cell interior ledger to a square-bond slope comparison."""
from fractions import Fraction as F
from pathlib import Path
import argparse,json
from balance import sha,data
from interior import solve

def read(bill,interior):
    b=data(bill)
    d=data(interior)
    assert solve(bill)==d
    assert b['state']==d['state'] and d['bill']==sha(bill)
    assert b['L']==10**12
    assert min(map(F,b['remaining'][:2]))>0
    paid=F(b['remaining'][2])+sum(map(F,d['improvement'].values()))-F(10**6,b['L'])
    assert paid==F(d['total']) and paid>0
    return F(b['g']),paid
def price(g,millionths):
    c=F(701781,10**6)
    q=g-millionths/(4*10**6*c)
    def gap(t):
        assert 0<=t<=g
        return millionths/4-10**6*c*(g-t)
    t=F(int(q*10**6)+1,10**6)
    assert 0<q<t<=g and gap(q)==0<gap(t)
    assert gap(t-F(1,10**6))<=0 and gap(0)<0
    print('slope',c,'condition t >',float(q),'selected t',t,float(t),'slack in millionths per spin',float(gap(t)))
    return {'g':str(g),'c':str(c),'millionths':str(millionths),'threshold':str(q),'endpoint':str(t),'spin_slack':str(gap(t))}
if __name__=='__main__':
    assert __debug__
    p=argparse.ArgumentParser()
    p.add_argument('bill',type=Path)
    p.add_argument('interior',type=Path)
    p.add_argument('--check',type=Path)
    p.add_argument('--save',type=Path)
    a=p.parse_args()
    g,m=read(a.bill,a.interior)
    out=price(g,m)
    out.update(inputs={v.name:sha(v) for v in (a.bill,a.interior)},state=data(a.bill)['state'])
    if a.save:
        with a.save.open('x') as z:json.dump(out,z,indent=2)
        assert data(a.save)==out
    if a.check:assert data(a.check)==out
