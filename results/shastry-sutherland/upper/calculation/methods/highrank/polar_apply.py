"""Attach verified Frobenius prices to a separate copy of the pair manifest."""
from pathlib import Path
import sys,json,hashlib
h=Path(__file__).resolve().parent
p,a,out=(h/name for name in sys.argv[1:])
assert p.parent==a.parent==out.parent==h and not out.exists()
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
y=json.loads(a.read_text())
assert y['name']=='rotation'
rows=[json.loads(r) for r in p.read_text().splitlines()]
assert len(rows)==99 and len(y['rows']) in (18,44)
z={(r['m'],r['n'],r['a']):r for r in y['rows']}
assert len(z)==len(y['rows'])
seen=0
for d in rows:
    assert all(y[k]==d[k] for k in ('state','g','coeff'))
    if d['name']!='pair':continue
    key=tuple(d['pair'])
    if key not in z:continue
    q=z.pop(key)
    assert sum(x.bit_count() for x in key[:2])>=6
    for tag,k in (('modified','upper'),('shift_modified','shift')):
        new=[x for x in q[k] for _ in range(2)]
        assert min(new)>0 and len(new)==len(d[tag])==4
        seen+=sum(a<b for a,b in zip(new,d[tag]))
        d[tag]=list(map(min,d[tag],new))
    for i,u in enumerate(q['raw']):
        assert u*(1<<60)<d['raw'][2*i]
assert not z
with out.open('x') as f:
    for r in rows:print(json.dumps(r,separators=(',',':')),file=f)
for path in (p,a,out):print(path.name,digest(path))
print('price reductions',seen)
