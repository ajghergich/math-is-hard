"""Check the chain of G20 checkpoints and their exact contributions."""
from balance import sha,data
from fractions import Fraction as F
from pathlib import Path
import sys, json
R=Path(__file__).resolve().parents[1]
L=R/'lead'
root=R/'allow/first-g20'
old=root/'rank2'
a=data(root/'allowance.json')
def token(keys):
    return {p.name:sha(p) for p in keys}
def pinned(h,shots):
    assert len(h)==shots and all(sha(old/p)==v for p,v in h.items())
def check(d):
    assert (d['state_sha256'],d['g'],F(d['b']))==(a['state_sha256'],a['g'],1/(1-F(a['q_down'])))
    assert d['boundary']==a['boundary_coefficient']
    parts=d['components']
    assert len(parts)==11
    for key,k in [('marked','marked'),('ordinary_both','ordinary')]:
        assert all(F(v[k])>=0 for v in parts.values())
        assert F(d[key])==sum(F(v[k]) for v in parts.values())
    for k in ('positive_rooted','negative_rooted','energy_per_cell'):
        v=F(d['marked'] if k=='energy_per_cell' else d['ordinary_both'])
        assert F(a[k]['rational'])-v==F(d['remaining'][k])
def summands(n,comp):
    values=[]
    source=Path(__file__).with_name('partial-6.txt') if n==6 else L/'upper20.log'
    with source.open() as f:
        for l in f:
            if l.startswith('exact-summand '+str(n)+' '):
                _,q,i,h,w,d,j=l.split()
                assert int(i)==len(values) and len(h)==64
                assert F(w)>=0 and F(d)>=0 and int(j)>=0
                values.append((h,F(w),F(d),int(j)))
    assert len(set(v[0] for v in values))==len(values)=={6:82,8:480}[n]
    assert sum(v[3] for v in values)=={6:308,8:76}[n]
    for z,k in [(1,'ordinary'),(2,'marked')]:
        assert sum(v[z] for v in values)==F(comp[k])
    print('unique configuration keys',len(values),'explicit placements',sum(v[3] for v in values))
def check_series(last):
    assert last in (4,6,8)
    pin=data(L/'pin4.json')
    partial=data(L/'g20-partial.json')
    assert partial.items()<=pin.items()
    pinned(partial,11)
    pinned(pin,17)
    prior=data(old/'conservative.json')
    check(prior)
    assert all(data(old/(k+'.json'))==x for k,x in prior['components'].items())
    for n in range(4,last+1,2):
        folder=root/'extra8' if n==8 else old
        if n==8:assert data(folder/'inherited.json')==prior
        new=data(folder/('compact'+str(n)+'.json'))
        check(new)
        for k,y in new['components'].items():
            x=prior['components'][k]
            if k=='theta'+str(n):
                if n>4:summands(n,y)
                assert all(0<F(y[j])<F(x[j]) for j in ('ordinary','marked'))
            else:assert x==y
        prior=new
        print('perimeter',n,'final room before higher ranks',float(F(new['remaining']['energy_per_cell'])*10**6))
    print('all changes and subtotals agree')
if __name__=='__main__':
    assert __debug__
    check_series(int(sys.argv[1]))
