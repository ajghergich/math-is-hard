"""Use the same group arithmetic, with bounded independent leading-row tiles."""
from pathlib import Path
import sys,inspect,ast,re
from build20 import ROOT,sha,generate
def streamed(s):
    text="""        D=(U@B.reshape(n,-1)).reshape(l,m*t,u)
        F=D.transpose(0,2,1)@C.transpose(1,0,2).reshape(m*t,v)"""
    replacement="""        lhs=B.reshape(n,-1)
        rhs=C.transpose(1,0,2).reshape(m*t,v)
        F=np.empty((l,u,v))
        stride=max(1,8388608//(m*t*u))
        for begin in range(0,l,stride):
          end=min(l,begin+stride)
          W0=U[begin:end]@lhs
          assert W0.size<=8388608
          F[begin:end]=W0.reshape(end-begin,m*t,u).transpose(0,2,1)@rhs
          del W0
        del lhs,rhs"""
    assert s.count(text)==1
    s=s.replace(text,replacement)
    old='            r+=abs(float(c))*(y+1e-13*norms(Y))'
    assert s.count(old)==1
    s=s.replace(old,old+'\n            del Y')
    compile(s,'kernel#row_tiles','exec')
    return s

def static():
    generate()
    for d in (17,20):
        path=ROOT.parents[3]/'sprint6785-20261229/candidate/run.py'
        assert sha(path)=='8bc7f1c80bfcecf55df01d912b3cf7b36926af406b7e67de7a11ea925d8dcfd8'
        z=dict(DIM=d,SQUARE=d*d,src=path.read_text(),re=re)
        core=(ROOT/'kernel.py').read_text()
        exec(core[core.index('def snippet('):core.index('def norms(')],z)
        print('compiled tiled group',d,len(streamed(z['source']())))
if __name__=='__main__':
    if sys.argv[1:]==['--static']:
        static()
        raise SystemExit(0)
    generate()
    import binding
    sys.path.insert(0,str(ROOT))
    import kernel
    assert Path(kernel.__file__).resolve()==ROOT/'kernel.py'
    exec(compile(streamed(kernel.source()),'kernel#row_tiles','exec'),vars(kernel))
    del sys.argv[1:3]
    import groups
    assert Path(groups.__file__).resolve()==ROOT/'groups.py'
    assert groups.og is binding.og and groups.HERE==binding.HERE and groups.kernel is kernel
    s=inspect.getsource(groups)
    exec(compile(s[s.index("if __name__=='__main__':"):],'groups#cli','exec'),dict(vars(groups),__name__='__main__'))
