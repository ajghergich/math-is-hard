"""Apply the separate upper estimate for the dimer part of G20."""
from endpoint import F,Path,argparse,sha,data,read,json
from fractions import Fraction
from balance import one
R=Path(__file__).resolve().parents[1]
U=10**6
DCAP=F(7,625)
def check_dimer(b):
    path=R/'slope/g20collect.log'
    info=path.read_text().splitlines()
    assert info[-2]=='exit 0'
    terms=json.loads(one(x for x in info if x.startswith('exact costs per cell ')).split('cell ')[1])
    assert set(terms)==set('base band wide finite narrow'.split())
    assert min(map(F,terms.values()))>0
    D=sum(map(F,terms.values()))/4
    assert D<=F(111601,10**7)<DCAP
    for k in ('finite','narrow'):
        z=data(R/('slope/g20'+k+'.json'))
        assert F(z['cell'])==F(terms[k]) and F(z['b'])==F(b['b'])
    expected=data(R/'allow/first-g20/allowance.json')
    assert b['state']==expected['state_sha256']
    assert F(b['g'])==F(expected['g'])==F(3389,5000)
    assert one(x for x in b['inputs'] if x.endswith('minimum-fit.json'))=='methods/highrank/d20/runs/d20/g20/patched/minimum-fit.json'
    return sha(path)
def convert(g,millionths):
    def gap(t):
        assert 0<=t<=g
        y=t/g
        return U*(F(-3,8)-y*(F(-3,8)-millionths/(4*U))-(1-y)*DCAP)
    k=F(3,2)+4*DCAP
    q=g*k/(k+millionths/U)
    t=F(1+int(q*U),U)
    assert 0<q<t<=g and gap(q)==0<gap(t)
    assert gap(t-F(1,U))<=0 and gap(g)==millionths/4
    print('D <=',DCAP,'condition t >',float(q),'selected t',t,float(t),'slack in millionths per spin',float(gap(t)))
    return {'g':str(g),'D':str(DCAP),'millionths':str(millionths),'threshold':str(q),'endpoint':str(t),'spin_slack':str(gap(t))}
if __name__=='__main__':
    assert __debug__
    p=argparse.ArgumentParser()
    p.add_argument('bill',type=Path)
    p.add_argument('interior',type=Path)
    p.add_argument('--check',type=Path)
    p.add_argument('--save',type=Path)
    o=p.parse_args()
    b=data(o.bill)
    a=check_dimer(b)
    res=convert(*read(o.bill,o.interior))
    res.update(bill=sha(o.bill),interior=sha(o.interior),dimer=a,state=b['state'])
    if o.save:
        with o.save.open('x') as f:json.dump(res,f,indent=2)
        assert data(o.save)==res
    if o.check:assert data(o.check)==res
