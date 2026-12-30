"""Specialize the archived state to spin two. Read all 24 charged branches."""
from pathlib import Path
import importlib.abc,importlib.util,linecache,sys,hashlib
from itertools import product
import os,runpy
L=Path(__file__).resolve().parent
A=L.parent/'allow'
B=L.parents[1]
C=B/'test6785/repair/lp3-review-delta'
T=B/'test6785/theta'
R=B/'group6785/two'
D=L.parent/'methods/highrank/d20'
sys.path.insert(0,str(A))
def sha(b):return hashlib.sha256(b).hexdigest()
def independent(out,args,start):
    source=D/'runs/d20/g20/branches.jsonl'
    assert sha((out/'input.npy').read_bytes())=='e557128a2d258e5954b8eb6843a72dd862df1aa20f910a7ee04f8cc019212fbc'
    assert len(source.read_text().splitlines())==25
    print('charged branches',sha(source.read_bytes()))
    target=source.parent/('budget'+out.name)
    if start==0:
        print('branch reader',sha((D/'account.py').read_bytes()),flush=True)
        if not target.exists():
            app={}
            raw=(D/'account.py').read_text()
            assert raw.count('zip(rows,graphs,strict=True)')==1 and raw.count('m.bit_count()')==1
            raw=raw.replace('zip(rows,graphs,strict=True)','zip(rows,graphs)').replace('m.bit_count()', "bin(m).count('1')")
            exec(compile(raw,'<branch-reader-py39>','exec'),app)
            app['run'](source,args.down,args.up,target,out/'local.log')
        else:assert args.resume
    file='branch-%d.log'%start
    payload=(target/file).read_bytes()
    key=out/file
    if not key.exists():
        with key.open('xb') as f:f.write(payload)
    assert key.read_bytes()==payload
    import check
    data=check.readback(key)
    item,=[z for z in data if z['stage']=='coverage configuration']
    assert item['local_source']==sha((out/'local.log').read_bytes())
    assert item['charged_source']==sha(source.read_bytes())
    assert (item['q_down'],item['q_up'])==(str(args.down),str(args.up))
    print('linked',key.name,sha(payload),flush=True)

sectors=(0,1,1,1,0,2,1,0)
sizes=tuple(sum(abs(i-j)<=k<=i+j for i,j in product(sectors,repeat=2)) for k in range(5))
assert sizes==(26,49,31,9,1) and sum((1+2*k)*n for k,n in enumerate(sizes))==20**2
assert 7**2>=max(sizes)
radial=('(13,21,9)','(26,49,31,9,1)')
mods={
 C/'allowance.py':[('for r in far]==[0,1,2]','for r in far]==[0,1,2,3,4]')],
 C/'exact_marginals.py':[('for k in (0,1)]','for k in (0,1,2)]')],
 A/'check.py':[('exact_tensor.JS==(0,1,1,1,0)','exact_tensor.JS==(0,1,1,1,0,2,1,0)'),
    ("go('branch-'+str(start),branch,['--start',str(start),'--stop',str(start+6)]+q)",
     "from g20base import independent\n        independent(out,args,start)")],
 A/'memo.py':[('local.Local.value=first','local.Local.value=value'),('local.Cavity.site_raw=second','local.Cavity.site_raw=site'),
              ('assert h<=21','assert h<=49'),('e=F(1,2**40)','e=F(1,2**37)'),('w=5*(','w=7*('),('d=5*(','d=7*(')],
 C/'exact_tensor.py':[('JS = (0, 1, 1, 1, 0)','JS = (0, 1, 1, 1, 0, 2, 1, 0)'),
                      ('STARTS = (0, 1, 4, 7, 10)','STARTS = (0, 1, 4, 7, 10, 11, 16, 19)'),
                      ('(6858,)','(46679,)'),('weights = y[:-4]','weights = y[:-7]'),
                      ('rational_edges(y[-4:])','rational_edges(y[-7:])')],
 C/'certified_cycles.py':[(*radial,2),('for spin in range(3):','for spin in range(5):'),('/0.16','/0.184')],
}
def install(mods):
    sources={}
    for p,changes in mods.items():
        old=p.read_bytes()
        txt=old.decode()
        for spec in changes:
            a,b,*q=spec
            assert txt.count(a)==(q[0] if q else 1),(p.name,a,txt.count(a))
            txt=txt.replace(a,b)
        label='<private-d20-'+p.name+'>'
        linecache.cache[label]=(len(txt),None,txt.splitlines(keepends=True),label)
        code=compile(txt,label,'exec')
        print('specialization',p.relative_to(B),sha(old),sha(txt.encode()),flush=True)
        sources[p.stem]=(p,code)
    class Loader(importlib.abc.Loader):
        def __init__(self,name):self.name=name
        def create_module(self,spec):return None
        def exec_module(self,mod):
            p,code=sources[self.name]
            mod.__file__=str(p)
            print('load edited module',self.name,flush=True)
            exec(code,mod.__dict__)
    class Source(importlib.abc.MetaPathFinder):
        def find_spec(self,fullname,path,target=None):
            if fullname in sources:
                return importlib.util.spec_from_loader(fullname,Loader(fullname),origin=str(sources[fullname][0]))
    sys.meta_path.insert(0,Source())

if __name__=='__main__':
    sys.modules['g20base']=sys.modules[__name__]
    os.chdir(A)
    install(mods)
    if sys.argv[1]=='--syntax':sys.exit(0)
    import check
    check.main()

