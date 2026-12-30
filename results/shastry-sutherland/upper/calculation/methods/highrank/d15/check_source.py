"""Check charge range and injection points without numerical state."""
from build import ROOT,BASE,sha,generate
from pathlib import Path
import ast,re,sys
generate()
f=ROOT.parents[3]/'sprint6785-20261229/candidate/run.py'
assert sha(f)=='8bc7f1c80bfcecf55df01d912b3cf7b36926af406b7e67de7a11ea925d8dcfd8'
src=f.read_text()
core=(ROOT/'kernel.py').read_text()
for d in (12,15,17):
    z=dict(DIM=d,SQUARE=d*d,src=src,re=re)
    exec(core[core.index('def snippet('):core.index('def norms(')],z)
    s=z['source']()
    ast.parse(s)
    for t in ('dev.variation=i_field','range(QMAX+1 if sp else 1)','1.3e-8 if len(mid)==3','2e-9*norms(X)','(2e-9 if v is None',
              'return blocks.leaf(dev,m,j,z)','blocks.crossed(dev,F.reshape'):
        assert s.count(t)==1,(t,s.count(t))
    assert s.count('for g in range(-2,3):')==2
    assert not re.search(r'(?<![\w.-])(11|121|1331|176)(?![\w.])',s)
    print('expanded',d,len(s))
if '--show' in sys.argv:print(s)
