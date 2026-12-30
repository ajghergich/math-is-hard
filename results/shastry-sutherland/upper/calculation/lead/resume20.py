"""Resume the two-cycle calculation with the complete 5 by 5 spin product.
Retain the four finished junctions and all seven non-theta families.
"""
from pathlib import Path
import inspect,json,sys,hashlib
from g20more import mods,A,R
import magnetic
L=Path(__file__).resolve().parent
sha=lambda x:hashlib.sha256(x).hexdigest()
mods[R/'theta_generic.py'].append(('np.repeat(za[:1],9,axis=0)','np.repeat(za[:1],len(ii),axis=0)'))
assert __debug__ and magnetic.setup()=='g20'
import supplement as s
raw=inspect.getsource(s.main)
assert raw.count('    dest.mkdir()')==1
src=raw.replace('    dest.mkdir()','    assert dest.is_dir() and not (dest/"higher.json").exists()')
i=src.index('    R=cs.Primitive.__new__')
j=src.index('    import mag\n    mag.enable()',i)
k=src.index('    if not args.slow:\n        original=lobe.linear_caps',j)
m=src.index('    residual=gen.generic',k)
assert src[j:k].count("report('local and path caps passed')")==1
insert="""    files=[dest/('junction'+n+'.log') for n in ['012','013','023','123']]
    patch(gen,'assign',"txt[-1].startswith('Light exit 0,')","txt[-1]=="+repr('Completed junction '+c.STATE+' '+str(g)))
    caps=gen.assign(files)
    assert caps[-1].shape==(5,5)
    for name in 'bowtie10 bowtie12 bowtieShort4 bowtieShort6 bowtieShort8 bowtieLong dumbbell'.split():
        notes[name]=json.loads((dest/(name+'.json')).read_text())
        assert set(notes[name])=={'ordinary','marked'} and all(F(x)>=0 for x in notes[name].values())
    report('reused four exact port tables and seven prices')
"""
src=src[:i]+src[j:k].replace("report('local and path caps passed')","report('resumed with verified hashes and fresh path caps')")+insert+src[m:]
assert 'for n in (4,6,8):' in src and '26,14' in src
print('resumption',sha(raw.encode()),sha(src.encode()))
scope=dict(vars(s))
exec(compile(src,'<resume-20>','exec'),scope)
if sys.argv[1]!='--syntax':
    assert sys.argv[1:5]==['first-g20','rank2','--direct-lobe','8'] and sys.argv[5:]==['--compact','6']
    pin=L/'g20-partial.json'
    frozen=json.loads(pin.read_text())
    assert len(frozen)==11
    dest=A/'first-g20/rank2'
    assert {p.name:sha(p.read_bytes()) for p in dest.glob('*')}==frozen
    print('checked earlier results',sha(pin.read_bytes()))
    scope['main']()
    assert all(sha((dest/k).read_bytes())==v for k,v in frozen.items())
