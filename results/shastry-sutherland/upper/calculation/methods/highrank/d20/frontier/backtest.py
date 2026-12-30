"""Replay all path prices without high-valence arrays. Compare selected centers by appending sites."""
import ports,price,sys,hashlib,json,resource
from price import F,g
from paths import geometry,masks,words
from functools import lru_cache
np=g.np
def transform(record,w):
    X,f,r,L=record
    xy=geometry(w)
    sides=[g.key(xy[1],w[0]^2),g.key(xy[-2],w[-1])]
    assert L==sides or L==sides[::-1]
    if L==sides:return {p:A for (p,q),A in X.items()}
    return {q:A.T for (p,q),A in X.items()}
def worker(w):
    ms=masks(w)
    net=g.network(geometry(w)[1:-1],ms)
    return dev.group([list(L) for m,L,d in net],ms,True)
@lru_cache(128)
def single(w,h):
    assert len(w)==2
    return transform(worker(w)(h),w)
@lru_cache(64)
def edge(w):
    assert len(w)==3
    return transform(worker(w)(-2),w)
def product(A,B):
    if A is None:return B
    assert set(A)==set(B)
    return {p:a@B[p] for p,a in A.items()}
def plus(A,B):
    assert set(A)==set(B)
    return {p:a+B[p] for p,a in A.items()}
def verify(w):
    a,b=None,single(w[:2],None)
    y=single(w[:2],-1)
    for j in range(2,len(w)):
        U=single(w[j-1:j+1],None)
        R=single(w[j-1:j+1],-1)
        t=plus(product(y,U),product(b,R))
        y=plus(t,product(a,edge(w[j-2:j+1])))
        a,b=b,product(b,U)
    run=worker(w)
    for z,h in [(b,None),(y,-1)]:
        ref=transform(run(h),w)
        assert max(g.norm(A-ref[p]) for p,A in z.items())<1.e-11
        assert max(g.norm(A+ref[p]) for p,A in z.items())>1.e-9
    assert max(g.norm(A-t[p]) for p,A in y.items())>1.e-9
if __name__=='__main__':
    assert sys.argv[1:]==['20','g20']
    dev=price.dev=ports.runtime()
    data=[]
    tests=0
    for k in range(3,7):
        for j,w in enumerate(words(k)):
            if j%11==0:verify(w);tests+=1
            data.append(json.dumps(price.check(w,j%100==0),separators=(',',':'))+'\n')
        g.note('replayed',k,len(data),'independent centers',tests)
    out=''.join(data).encode()
    assert len(data)==1664 and out==(F/'chain6.jsonl').read_bytes()
    assert resource.getrusage(resource.RUSAGE_SELF).ru_maxrss<1150000000
    g.note('PASS bitwise replay, sign and missing last edge controls',tests,hashlib.sha256(out).hexdigest())
