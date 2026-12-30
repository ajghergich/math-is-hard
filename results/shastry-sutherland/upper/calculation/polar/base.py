"""Use the original certified end code for either physical axis."""
from pathlib import Path
from types import SimpleNamespace
from fractions import Fraction as F
from hashlib import sha256
import sys,json,argparse
P=Path(__file__).resolve().parent
R=P.parent
sys.path.insert(0,str(R/'shift'))
import endprice as ep
def sha(p):return sha256(p.read_bytes()).hexdigest()
def inputs(axis):
    d=R/'methods/highrank/d20/runs/d20/g20/patched'
    t=d/'minimum-fit.json'
    s=d/'minimum-meta.json'
    a=SimpleNamespace(case='g20',axis=axis,table=str(t),special=str(s))
    assert __debug__ and axis in (0,1)
    records=json.loads((R/'g20/best6.json').read_bytes())
    assert sha(R/'g20/best6.json')=='f41ee852609234e2be718aed89cb5aa55cd21074af3da6d49cc1c34f0755d41a'
    for f in (s,t):assert records['inputs'][str(f.relative_to(R))]==sha(f)
    ep.turns.tests()
    ep.checks()
    h=ep.build(a)
    meta=h.read(a.special)
    assert F(meta['g'])==h.G and meta['native'] is False
    assert meta['coeff']==sha(R/'ordinary/d20/g20/coeff.npz')
    assert meta['state']==records['state']
    print('polar inputs',axis,sha(t),sha(s),sha(Path(__file__)))
    return a,h

