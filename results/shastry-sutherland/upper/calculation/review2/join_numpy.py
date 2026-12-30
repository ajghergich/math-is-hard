"""Repeat the final four-arm check. Only the proposed Cholesky factor changes."""
from pathlib import Path
import numpy as np,sys,hashlib,inspect
from types import SimpleNamespace
here=Path(__file__).resolve()
d=here.parents[1]/'ordinary/d20'
sys.path.insert(0,str(d))
import join20 as j
assert __debug__ and sys.argv[1:]==['proofcopy3']
print('join wrapper',hashlib.sha256(here.read_bytes()).hexdigest())
def chol(a,lower,check_finite):
    assert lower and not check_finite
    return np.linalg.cholesky(a)
j.f.p44.d4.cholesky=chol
check=j.f.p44.capcheck
src=inspect.getsource(check)
assert src.count('    assert norm(A)<1.e-8')==1
ns=dict(check.__globals__)
exec(src.replace('    assert norm(A)<1.e-8',"    print('Cholesky residual',n,norm(A))\n    assert norm(A)<1.e-8"),ns)
j.f.p44.capcheck=ns['capcheck']
j.run(SimpleNamespace(label='proofcopy3',log=[],products=False))

