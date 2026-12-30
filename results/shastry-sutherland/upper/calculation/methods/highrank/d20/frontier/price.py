"""Measure every admissible two-valent path with the original G20 charged kernel."""
from pathlib import Path
import sys,resource,json,hashlib
F=Path(__file__).resolve().parent
H=F.parent
sys.path.insert(0,str(H))
assert (H/'runs/d20/g20/ordinary-manifest.json').exists()
assert sys.argv[1:3]==['20','g20']
import binding
sys.path.insert(0,str(H))
import groups as g
from paths import masks,geometry,profile,rev,words,valid
def check(d,ctl=False):
    ms=masks(d)
    assert all(x.bit_count()==2 for x in ms)
    pts=geometry(d)[1:-1]
    inc=g.network(pts,ms)
    wires=[list(L) for m,L,h in inc]
    ext={g.key(pts[0],d[0]^2):d[0]^2,g.key(pts[-1],d[-1]):d[-1]}
    assert len(ext)==2
    run=dev.group(wires,ms,True)
    X,f,r,L=run(None)
    assert len(L)==2 and set(L)==set(ext)
    D=[ext[q] for q in L]
    Y,h,t,M=run(-1)
    assert M==L and 0<h<3 and 0<f<3
    raw,twirl=dev.caps(Y,h,t,D,mark=True,both=True)
    row=[list(d),*g.prices(dev.caps(X,f,r,D)),*g.prices(raw),*g.prices(twirl)]
    if ctl:
        rv=check(rev(d))
        for x,y in zip(row[1:],rv[1:]):
            assert abs(x-y)<(1<<60)*max(1e-9,r+t)*20,(d,x,y)
    return row
if __name__=='__main__':
    n=int(sys.argv[3]);assert 3<=n<=7
    out=F/sys.argv[4]
    assert out.parent==F and not out.exists()
    dev=g.Runtime(8)
    assert g.og.STATE=='25834bfce345d71c7a6c66c3a3c1cc96cf4e5531ac3529728ae43051ef89e780'
    assert g.og.G==g.Q(3389,5000)
    g.crosscheck(dev)
    dev.clear()
    with out.open('x') as fp:
        for k in range(3,n+1):
            count=0
            for d in words(k):
                a=check(d,count%100==0)
                assert min(a[1:])>0
                print(json.dumps(a,separators=(',',':')),file=fp,flush=True)
                count+=1
                if count%200==0:g.note('progress',k,count)
                assert resource.getrusage(resource.RUSAGE_SELF).ru_maxrss<1350000000
            g.note('validated',k,count)
    g.note('sha',hashlib.sha256(out.read_bytes()).hexdigest())
