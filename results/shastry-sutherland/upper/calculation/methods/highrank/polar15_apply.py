"""Apply all rotated pair prices and charge caps to a private manifest copy."""
from pathlib import Path
h=Path(__file__).resolve().parent
s=(h/'polar_apply.py').read_text()
a="    if d['name']!='pair':continue"
assert s.count(a)==1
s=s.replace(a,"""    if d['name']!='pair':
        assert d['masks']==[15] and len(y['four'])==4
        z0=[t['-2'] for t in y['four'].values()]
        assert all(max(c)-min(c)<1.e-5*(1<<60) for c in zip(*z0))
        d['modified']=[min(p) for p in zip(d['modified'],*z0)]
        touched=0
        for port in d['ports']:
            j=port[1]
            for k,v in y['four'][str(j)].items():
                if k=='-2':continue
                u=5+2*int(k)
                assert port[u]!=31<<58
                port[u:u+2]=list(map(min,port[u:u+2],v))
                touched+=1
        assert touched==8
        continue""")
exec(compile(s,'polar15_apply','exec'))
