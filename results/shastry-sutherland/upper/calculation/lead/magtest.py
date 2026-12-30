"""Compare the sector calculation with the previous dense reference."""
import sys, os, json
from fractions import Fraction as F
from time import monotonic
from pathlib import Path
tic=monotonic()
label=sys.argv[1]
if label=='j15':
    from dimension15 import A,B,C,R,T,Source
    sys.meta_path.insert(0,Source())
    os.chdir(A)
else:
    import magnetic
    assert magnetic.setup()==label
    A=Path.cwd()
    R=A.parents[1]/'group6785/two'
import supplement
from check import load
d=A/('first-'+label)
rec=json.loads((d/'state.json').read_text())
g=F(rec['g'])
ex,gram,lc,ctx,br,cy,bi,al=load(g)
ex.LP3_HASH,ex.LP3_STATE=rec['source_sha256'],d/'state.json'
sys.path.insert(0,str(R))
import common as c
c.SOURCE,c.DIGEST,c.STATE,c.A=d/'input.npy',ex.LP3_HASH,rec['state_sha256'],1/(1-F(rec['down']))
C=c.pin_model()
assert C.V.a==F(rec['a']) and C.V.h==F(rec['onsite_exact']) and c.G==g
c.pin_model=lambda:C
import mag
import frobenius as f
import theta_generic as gen
import theta_compact as comp
import numpy as np
legs=(0,1,3)
T=f.Triples(C,1)
def close(name,x,y):
    err=mag.bounded_norm(x.m-y.m)
    assert err<=x.r+y.r and y.r<F(1,10**5)
    assert mag.bounded_norm(x.m-y.m-np.eye(1).item()/10000)>x.r+y.r
    print(name,'residual',float(err),'direct',float(x.r),'sector',float(y.r),'seconds',monotonic()-tic)
if label=='j15':
    for role in (None,1,'local'):
        p=T.unsorted(legs,role)
        q=mag.raw(T,legs,role)
        close(str(role),p,q.dense())
        if role=='local':
            B=gen.cap_transform(C)[1]
            for i in range(3):p=p.axis(B,i,F(1));q=q.axis(B,i,F(1))
            close('rotated',p,q.dense())
        del p,q
    rest=legs[:2];V=C.V
    v=V.value(rest)
    src=f.World.from_ball(v.reshape(lc.P,lc.P,1)*V.edge.reshape(1,1,lc.P))
    close('free leg',src,mag.pair(v,V.edge,2).dense())
    del src
    base=f.adjacent(T,legs,2,0)
    T.clear()
mag.enable()
T=f.Triples(C,2)
if label=='j15':
    close('adjacent',base,f.adjacent(T,legs,2,0).dense())
else:
    gen.local(legs)
    m=comp.Compact(C,None)
    for kind in (None,'local','adjacent','field','vacant',2):
        p=m.vertex(legs,True,kind,2,0)
        print('angular',kind,len(p.sectors),float(p.error),float(p.size),monotonic()-tic)
print('PASS',label,monotonic()-tic)
