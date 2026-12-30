"""Use the earlier low-rank columns only as proposals in a fresh Gram check."""
from pathlib import Path
import numpy as np,sys,hashlib,inspect
from types import SimpleNamespace
here=Path(__file__).resolve()
d=here.parents[1]/'ordinary/d20'
sys.path.insert(0,str(d))
import worker20 as w
assert __debug__ and len(sys.argv)==5
lab,phase,flag,n=sys.argv[1:]
assert flag=='--sweep' and n in ('0','1') and phase in w.PART and lab.startswith('proofcopy')
t=int(n)
data=d/'g20'/(phase+'-'+n+'.npz')
check=w.f.d4.factor_check
print('replay wrapper',hashlib.sha256(here.read_bytes()).hexdigest())
print('proposal source',data,hashlib.sha256(data.read_bytes()).hexdigest())
def chol(a,lower,check_finite):
    assert lower and not check_finite
    return np.linalg.cholesky(a)
w.f.d4.cholesky=chol
# Print each residual. Keep the acceptance test unchanged.
src=inspect.getsource(check)
assert src.count('    assert norm(A)<5.e-10')==1
ns=dict(check.__globals__)
exec(src.replace('    assert norm(A)<5.e-10',"    print('Gram residual',X.shape,U.shape,norm(A))\n    assert norm(A)<5.e-10"),ns)
recheck=ns['factor_check']
todo=set(range(4))
def proposal(X,k):
    j=w.f.RANKS.index(k)
    todo.remove(j)
    with np.load(data,allow_pickle=False) as a:
        p=float(a['shifts'][j])
        U=a['factor_0_'+str(j)]
        V=a['factor_1_'+str(j)]
    assert U.shape==(X.shape[0],k) and V.shape==(X.shape[1],k)
    recheck(X,U,p)
    recheck(X.T,V,p)
    return p,U,V
w.f.d4.propose=proposal
w.run(SimpleNamespace(label=lab,phase=phase,sweep=t,block=6))
assert not todo
