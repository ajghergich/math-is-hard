"""Verify complete archived base rows with all five spin sectors included."""
import g20base as base
from g20base import mods,C,A,L,D,sha
from fractions import Fraction as Q
from copy import deepcopy
import json
assert sha((L/'g20base.py').read_bytes())=='0456672bf5be669525e7eedbf84c35d9473bb7da9e1491e438428f3e4a8ba821'
def main():
    base.install(mods)
    import check
    g=Q(3389,5000)
    _,_,_,_,_,_,_,data=check.load(g)
    out=A/'first-g20'
    src=json.loads((out/'state.json').read_text())
    ref=json.loads((L/'exact-g20.json').read_text())
    assert all(src[k]==ref[k] for k in ('source_sha256','state_sha256','g','a','s'))
    data.SOURCE,data.COUPLING,data.DOWN,data.UP=check.digest(out/'input.npy'),str(g),Q(1,500),Q(3,250)
    assert data.SOURCE==src['source_sha256'] and src['g']==str(g) and Q(src['down'])==data.DOWN and Q(src['up'])==data.UP
    assert data.SOURCE==check.digest(L.parent/'dressing/g20b.npy')
    raw={k:check.readback(out/(k+'.log')) for k in data.FILES}
    assert [r['dimension'] for r in data.select(raw['cycles-tail'],'certified quadratic map and simple tail')]==list(base.sizes)
    assert [r['spin'] for r in data.select(raw['cycles-tail'],'certified quadratic map and simple tail')]==list(range(5))
    assert src['state_sha256']=='25834bfce345d71c7a6c66c3a3c1cc96cf4e5531ac3529728ae43051ef89e780'
    print('state',src['state_sha256'])
    for spin in range(5):
        t=deepcopy(raw)
        t['cycles-tail'].remove(data.select(t['cycles-tail'],'certified quadratic map and simple tail')[spin])
        try:data.assemble(t)
        except ValueError as e:assert 'missing or repeated spin' in str(e)
        else:raise AssertionError('spin deletion passed')
    print('rejected deletion of each of the five spin sectors')
    for k in range(0,24,6):
        p=out/('branch-'+str(k)+'.log')
        assert p.read_bytes()==(D/'runs/d20/g20/budgetfirst-g20'/p.name).read_bytes()
    print('verified 24 charged branch receipts')
    def compare(stored,report):
        assert stored==out/'allowance.json' and json.loads(stored.read_text())==json.loads(json.dumps(report,allow_nan=False))
        print('allowance matches',check.digest(stored))
    check.dump=compare
    check.verify(data,out,src['state_sha256'],src['onsite_exact'])
if __name__=='__main__': main()

