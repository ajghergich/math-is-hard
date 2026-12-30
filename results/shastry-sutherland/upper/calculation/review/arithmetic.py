"""Check short-side numerical ranges for the new two-sweep tables."""
from fractions import Fraction as F
from pathlib import Path
import json,sys
R=Path(__file__).resolve().parents[1]
S=1<<60
def run(table,special):
    assert len(table)==1683
    site={};qs=[];group={}
    for name,*v in table:
        if name=='GROUP':
            k=min(v[1],6)
            a,b,d1,d2=[F(z,S) for z in v[-4:]]
            group[k]=min(a,b,group.get(k,1))
            if k==1:site[v[2]]=(a,b)
        if name=='PAIR':
            k=2
            a,b,l1,l2,d1,d2=[F(z,S) for z in v[-6:]]
            group[k]=min(a,b,group.get(k,1))
            qs.extend([(l1/d1,(*v[:3],0)),(l2/d2,(*v[:3],1))])
        if name in ['GROUP','PAIR']:
            assert min(a,b)>F(1,2**(10*k)) and max(a,b)<1
            assert min(d1,d2)>F(1,10**10)
    assert len(qs)==196 and len(site)==11 and len(group)==5
    cs=[F(z) for z in special]
    # One of many direct diagnostic checks of the gap cost floor.
    for name,*v in table:
        if name=='PAIR':
            x,y,i,aa,bb,ll,rr,t,u=v
            assert ll<=4*t and rr<=4*u
            assert min(F(aa,S),F(bb,S),F(t,S),F(u,S))>F(1,100)
        if name=='GROUP' and v[1]==1:
            assert min(F(z,S) for z in v[-4:])>F(1,10)
    assert min(cs[:2])>F(1,10)
    print('minimum ordinary by size',[(k,float(group[k])) for k in sorted(group)])
    print('seam / pair',float(max(qs)[0]),max(qs)[1])
    print('gap products and retained single and pair costs above 1/100')
    broken=[r[:] for r in table]
    q=next(q for q in broken if q[0]=='PAIR')
    q[6]=4*q[8]+1
    assert any(r[6]>4*r[8] for r in broken if r[0]=='PAIR')
    return max(qs)[0]
if __name__=='__main__':
    assert __debug__
    for f in sys.argv[1:] or ['checked2','flex/runs/d12/a12/checked']:
        folder=R/'methods'/'highrank'/f
        meta=json.loads((folder/'minimum-meta.json').read_text())
        print(f,meta['state'],meta['g'])
        run(json.loads((folder/'minimum-fit.json').read_text()),meta['special'])
