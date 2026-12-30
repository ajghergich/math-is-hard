"""Split retained factors into disjoint sets of at most 12 columns."""
from pathlib import Path
import inspect
from functools import lru_cache
import run,kernel
from run import adapt,sha,digest,chart,SPECS

def split(A,B):
    assert A.keys()==B.keys()
    chunks=[{},{}]
    for q,U in A.items():
        n=next(iter(U.values())).shape[-1]
        assert 1<=n<=36 and all(t.shape[-1]==n for t in (*U.values(),*B[q].values()))
        for j in range(0,n,12):
            for C,Z in zip(chunks,(U,B[q]),strict=True):
                C[q,j]={k:v[...,j:j+12] for k,v in Z.items()}
    return tuple(chunks)

def source(m):
    s=kernel.source(m)
    s=adapt.fix(s,'      def calc0(h):','''      from boost import split
      def calc0(h):''')
    s=adapt.fix(s,'        for q in L:\n          for r in N:', '''        L,R=split(L,R)
        N,M=split(N,M)
        for q in L:
          for r in N:''')
    s=adapt.fix(s,'apply0(F,G,q-r,','apply0(F,G,q[0]-r[0],',2)
    compile(s,'<striped-grid>','exec')
    return s

def make(m,dev,ranks):
    h={}
    exec(compile(source(m),'<striped-grid>','exec'),h)
    return h['build'](dev,ranks)

def limits(label,ranks):
    n=2*max(map(int,SPECS[label][1]))+1
    assert len(ranks)==n and ranks==sorted(ranks,reverse=True)
    assert all(type(x)==int and 1<=x<=36 for x in ranks)
    return 2*n-1

def meta(label):
    r=run.meta(label)
    r['program']['boost.py']=sha(Path(__file__))
    r['kernel']=digest(source(r['frozen']))
    return r

def main():
    s=adapt.fix(inspect.getsource(run.main),'group=kernel.make(','group=make(')
    s=adapt.fix(s,'print(exact_source(m)+kernel.source(m))','print(exact_source(m)+source(m))')
    ctx=dict(vars(run),meta=meta,make=make,limits=limits,source=source)
    exec(compile(s,'<striped-run>','exec'),ctx)
    ctx['main']()

if __name__=='__main__':main()
