"""Read an already computed comparison, keeping both previous logs intact."""
from pathlib import Path
import sys
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D))
import hybrid as h
assert Path(h.__file__).resolve()==D/'hybrid.py'
file=D/'oriented-j15/minimum-fit.json'
assert h.digest(file)=='1a7cf75b2bc61d6341eb0ebe0dfe748ae6f798dc999b7e81b75ac9fc6a25a2d2'
raw,coarse,_=h.inputs()
better=h.read(file)
assert len(coarse)==len(better)==1683
changed=0
for r,s in zip(coarse,better):
    if r[0] in ('GROUP','PORT'):
        k=4 if r[0]=='GROUP' else 12
        assert r[:-k]==s[:-k]
        assert all(x>=y for x,y in zip(r[-k:],s[-k:]))
        changed+=sum(x>y for x,y in zip(r[-k:],s[-k:]))
    else:assert r==s
assert changed==731
e=h.c.environment()
cases=[(n,m,tr) for t in (11,14) for w in range(2,(t-2)//2+1) for n,m in e['fin_graphs'](w,t) for tr in range(1+(w!=m.shape[1]))]
ref=h.read(h.J/'fin1.json')
paid=h.read(h.PUSH/'small/higher/j-pay125.json')
for label,rows in [('oriented',better),('oriented + pilot',h.splice(raw,better,(),'')),
                   ('oriented with OR',h.splice(raw,better,h.HARD,'OR')),
                   ('oriented + OR + lead12',h.splice(raw,h.splice(raw,better,h.HARD,'OR'),h.LEAD+h.SECOND,'ORDS'))]:
    h.evaluate(rows,e,cases,ref,paid,14,label)
