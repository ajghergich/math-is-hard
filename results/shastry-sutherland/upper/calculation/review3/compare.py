"""Verify the final inequality at each rational point by direct substitution."""
from fractions import Fraction as Rat
from pathlib import Path
from hashlib import sha256
from copy import deepcopy
import json
S=Path(__file__).resolve().parent
R=S.parent
U=10**6
def get(f):
    def unique(x):
        assert len(dict(x))==len(x)
        return dict(x)
    return json.loads(f.read_bytes(),object_pairs_hook=unique)
def rejected(fn,*args):
    try:fn(*args)
    except (AssertionError,KeyError):return
    raise AssertionError('accepted a damaged claim')
def check_item(level,available,row):
    assert len(row['keys'])==len(set(row['keys']))
    m=level+sum(available[k] for k in row['keys'])
    assert m==Rat(row['millionths']) and m>0
    endpoint=Rat(row['endpoint'])
    g=Rat(3389,5000)
    assert g==Rat(row['g']) and Rat(row['D'])==Rat(7,625)
    assert 0<endpoint<=g and U%endpoint.denominator==0
    # Work with energy per physical spin throughout.
    exact=Rat(-3,8)
    dimer=Rat(7,625)
    trial=exact-m/(4*U)
    square=(trial-dimer)/g
    assert square<0
    def slack(t):return U*(exact-(dimer+t*square))
    assert slack(endpoint)==Rat(row['spin_slack'])>0
    assert slack(endpoint-Rat(1,U))<=0
    q=Rat(row['threshold'])
    assert slack(q)==0 and endpoint>q
    return endpoint
def run():
    assert __debug__
    p=R/'g20/dbest6.json'
    a=get(p)
    before=get(S/'pre6.json')
    after=get(S/'full8.json')
    assert before['state']==after['state']==a['state']
    assert before['prior']==after['prior']==sha256(p.read_bytes()).hexdigest()
    assert before['prior_floor']==after['prior_floor']
    credit=Rat(after['prior_floor'])
    assert credit<=Rat(a['millionths'])<credit+Rat(1,10**8)
    assert before['lower_gains'].items()<=after['lower_gains'].items()
    assert set(after['lower_gains'])-set(before['lower_gains'])=={'theta8'}
    assert before['cases']['all']==after['cases']['perimeter_six']
    for r in (before,after):
        lower={k:Rat(v) for k,v in r['lower_gains'].items()}
        assert all(0<f and 10**8%f.denominator==0 for f in lower.values())
        assert set(r['cases']['all']['keys'])==set(lower)
        vals={n:check_item(credit,lower,q) for n,q in r['cases'].items()}
        assert vals['all']==min(vals.values())
        x=r['cases']['all']
        print('PASS exact affine prices',[(k,float(v)) for k,v in vals.items()])
        for key,value in [('D','0'),('g','1'),('keys',x['keys']+[x['keys'][0]]),
                          ('millionths','1'),('threshold','0'),('spin_slack','0'),
                          ('endpoint',str(Rat(x['endpoint'])-Rat(1,U)))]:
            y=deepcopy(x)
            y[key]=value
            rejected(check_item,credit,lower,y)
    assert Rat(after['cases']['all']['endpoint'])<Rat(before['cases']['all']['endpoint'])==Rat(677659,U)
    print('PASS two full ledgers, shared charges and 14 rejection checks')
def ranges():
    from math import ceil,prod,isqrt
    import sys
    sys.path.insert(0,str(R/'geometric'))
    original=sys.argv
    sys.argv=[__file__,'X']
    try:
        import sides
        new_prices=sides.exact_prices(1100)
    finally:sys.argv=original
    u=Rat(1,2**53)
    D=2**18
    n=7*(1+ceil(Rat(8000000*6*877*8*4*5,10000)))
    assert n==4714752007 and n*u/(1-n*u)<Rat('0.0000005235')
    for name,directory,expected in [('j15','checked','0.12153626'),('g20','patched','0.11933029'),('new',None,'0.11835664')]:
        if directory:
            inputs=R/'methods/highrank'/('d'+name[1:])/'runs'/('d'+name[1:])/name/directory
            t,=[prod(x[-4:-2]) for x in get(inputs/'minimum-fit.json') if x[0]=='GROUP' and x[2:4]==[1,10]]
            y=t*Rat(51*D,50*2**60)**2
            vertical=Rat(1+isqrt(ceil(y)-1),D)
            special=Rat(ceil(Rat(get(R/name/'row1.json')['special'][0])*Rat(51,50)*10**8),10**8)
        else:
            costs,_,_,special=new_prices
            vertical=Rat(costs[10],D)
        diff=vertical-special
        assert special==Rat(expected) and diff>Rat('0.08') and 2*special<3*diff
        assert (1+special/diff*u)*(1+u)-1<3*u
        print('Band local guard',name,special,vertical,diff,'PASS')
    print('PASS finite joins under',n,'batched additions')
if __name__=='__main__':
    ranges()
    run()
