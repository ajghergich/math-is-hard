"""Read the existing prices and check the scalar guards before a full end run."""
from fractions import Fraction as Q
from pathlib import Path
from hashlib import sha256
import json
R=Path(__file__).resolve().parents[1]
q=R/'methods/highrank/d20/runs/d20/g20'
def digest(p):return sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_text())
meta=read(q/'ordinary-manifest.json')
state=read(R/'allow/first-g20/allowance.json')
assert meta['state_sha256']==state['state_sha256']
assert meta['coeff_sha256']==digest(R/'ordinary/d20/g20/coeff.npz')
assert Q(meta['g'])==Q(3389,5000)
def bind(z):
    assert z['state']==meta['state_sha256'] and z['coeff']==meta['coeff_sha256']
    assert z['g']==meta['g']
sp=read(q/'special.json')
bind(sp)
a,d,c=[float(x)*1.00001+1.e-12 for x in sp['special'][:3]]
assert all(Q(t,2**60)<Q(c) for t in sp['centers'])
print('state',meta['state_sha256'],'coefficient file',meta['coeff_sha256'])
print('center and bridge guard',a,d,c)
links={}
for fn in ('low.jsonl','high.jsonl'):
    print(fn,digest(q/fn))
    for line in (q/fn).read_text().splitlines():
        z=json.loads(line)
        bind(z)
        if z['name']!='pair':continue
        key=tuple(z['pair'])
        assert key not in links
        links[key]=[min(x,y) for x,y in zip(z['modified'],z['raw'],strict=True)]
m=[u for u in range(16) if u.bit_count()>=2]
assert set(links)=={(u,v,d) for d in (0,1) for u in m for v in m if u&(4<<d) and v&(1<<d)}
rates=[(Q(z[i],z[i+2]),*k,i) for k,z in links.items() for i in (0,1)]
for x,*_ in rates:assert x<=4
r=max(rates)
print('PASS all',len(rates),'source prices satisfy link <= 4 pair. Largest ratio',r,float(r[0]))
print('Failures of factor 2',sum(x>2 for x,*_ in rates))
