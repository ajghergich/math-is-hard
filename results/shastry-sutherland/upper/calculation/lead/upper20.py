"""Resume the exact compact4 checkpoint and save every later positive summand."""
import sys,inspect,json,hashlib
from pathlib import Path
from fractions import Fraction as F
import magnetic
L=Path(__file__).resolve().parent
A=L.parent/'allow'
sha=lambda x:hashlib.sha256(x).hexdigest()
assert __debug__ and magnetic.setup()=='g20'
import supplement as s
raw=inspect.getsource(s.main)
assert raw.count('    dest.mkdir()')==1
src=raw.replace('    dest.mkdir()','    assert dest.is_dir() and not (dest/"compact6.json").exists()')
i=src.index('    R=cs.Primitive.__new__')
j=src.index('    import mag\n    mag.enable()',i)
k=src.index('    if not args.slow:\n        original=lobe.linear_caps',j)
m=src.index('    def price(n,calc):',k)
n=src.index('    for n in (4,6,8):',m)
o=src.index('    if args.compact:',n)
assert "checkpoint('conservative')" in src[n:o]
pre="""    assert args.compact==8
    ref=dest/'compact4.json'
    prior=json.loads(ref.read_text())
    assert (prior['state_sha256'],F(prior['b']),F(prior['g']))==(c.STATE,b,g)
    notes=prior['components'].copy()
    print('previous complete charge',digest(ref))
"""
src=src[:i]+src[j:k].replace("report('local and path caps passed')","report('resumed path caps passed')")+pre+src[m:n]+src[o:]
fix=[
('        fused.pack=lru_cache(maxsize=84)','        fused.pack=lru_cache(maxsize=58)'),
('        fused.T=frob.Triples(C,cache_size=6)','        fused.T=frob.Triples(C,cache_size=2)'),
('        for n in (4,6,8):',"""        for n in (6,8):
            if n==8:
                old=dest/'compact6.json'
                dest=d/'extra8'
                dest.mkdir()
                checkpoint('inherited')
                assert json.loads((dest/'inherited.json').read_text())==json.loads(old.read_text())"""),
('            ow,oe,j=calc(item)',"""            ow,oe,j=calc(item)
            assert ow>=0 and oe>=0 and j>=0
            print('exact-summand',n,i,sha(repr(item).encode()),str(ow),str(oe),int(j),flush=True)"""),
('            if i%24==23:', '            if i%8==7 or i+1==len(configs):'),
]
for a,b in fix:
    assert src.count(a)==1,a
    src=src.replace(a,b)
assert src.count('compact.charge(fused,item,10,26,14)')==1
print('angular restart',sha(raw.encode()),sha(src.encode()))
scope=dict(vars(s),sha=sha)
exec(compile(src,'<upper20>','exec'),scope)
if sys.argv[1]!='--syntax':
    assert sys.argv[1:]==['first-g20','rank2','--compact','8','--direct-lobe','8']
    root=A/'first-g20'
    d=root/'rank2'
    parts=json.loads((L/'pin4.json').read_text())
    assert len(parts)==17 and parts['compact4.json']=='f8f2ea2c14b1131d7296ea86d1d3ce8a3a0e3cb16070175db3366a171579a793'
    assert {p.name:sha(p.read_bytes()) for p in d.iterdir()}==parts
    scope['main']()
    assert all(sha((d/k).read_bytes())==v for k,v in parts.items())
    old=json.loads((d/'compact4.json').read_text())
    for n,folder in [(6,d),(8,root/'extra8')]:
        new=json.loads((folder/('compact'+str(n)+'.json')).read_text())
        for key,x in old['components'].items():
            y=new['components'][key]
            if key!='theta'+str(n):assert x==y
            else:assert all(0<F(y[j])<=F(x[j]) for j in x)
        old=new
    print('passed compact 6 and 8 replacements')
