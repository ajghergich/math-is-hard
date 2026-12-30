"""Attach any verified spin prices to a separate copy of the group manifest."""
from pathlib import Path
import sys,json,hashlib
h=Path(__file__).resolve().parent
src,output,*paths=(h/name for name in sys.argv[1:])
assert src.parent==output.parent==h and not output.exists() and paths
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
rows=[json.loads(r) for r in src.read_text().splitlines()]
assert len(rows)==488
ports={(r['index'],z[0],z[1]):z for r in rows for z in r['ports']}
assert len(ports)==1084
state=rows[0]
assert all(all(d[k]==state[k] for k in ('state','g','coeff')) for d in rows)
seen=set()
cuts=0
for path in paths:
    assert path.parent==h
    y=json.loads(path.read_text())
    assert y['name']=='spin' and all(y[k]==state[k] for k in ('state','g','coeff'))
    for i,j,k,a,w,z in y['rows']:
        key=(i,j,k,a)
        assert key not in seen
        seen.add(key)
        t=ports[i,j,k]
        assert a in ((0,2),(0,1),(1,3),(2,3))[k]
        for s,x in enumerate((w,z)):
            if x is None:continue
            p=5+2*a+s
            assert type(x)==int and x>0 and t[p]!=31<<58
            if x<t[p]:
                t[p]=x
                cuts+=1
    print('input',path.name,digest(path))
assert cuts>0
with output.open('x') as f:
    for r in rows:print(json.dumps(r,separators=(',',':')),file=f)
for path in (src,output):print(path.name,digest(path))
print('exposures',len(seen),'directed spin cuts',cuts)
