"""Bind a single marked run to the ordinary checker and the exact input chart."""
from pathlib import Path
import sys,re,inspect,json,os,tempfile
from fractions import Fraction
import numpy as np
sys.path.insert(1,str(Path(__file__).resolve().parents[1]))
import math
from project import P,note,state
import local_ball

if not __debug__:raise RuntimeError('enable assertions')
DIM=int(sys.argv[1])
assert DIM in (12,15,17)
SQUARE=DIM**2
PROVIDER=P/'ordinary'/('portable' if DIM==12 else 'd%d'%DIM)
LABEL=sys.argv[2]
assert re.fullmatch('[A-Za-z0-9][A-Za-z0-9_-]*',LABEL)
sys.path.insert(0,str(PROVIDER))
import adapter
assert Path(adapter.__file__).resolve()==PROVIDER/'adapter.py'
og=adapter.bind(LABEL)
assert og.A==og.HERE==PROVIDER/LABEL
assert og.D==DIM and og.q==SQUARE
JS={12:(0,1,1,1,0,0),15:(0,1,1,1,0,1,0),17:(0,1,1,1,0,2,0)}[DIM]
assert og.JS==JS and og.ALPHA==Fraction(16777215,16777216)
assert tuple(og.MASKS)==tuple(m for m in range(16) if m.bit_count()>=2)
assert 0<og.G<1
QMAX=2*max(JS)
MAG=np.array([j-k for j in JS for k in range(2*j+1)],dtype=np.int64)
STARTS=[sum(2*j+1 for j in JS[:i]) for i in range(len(JS))]
FLIP=np.array([p+2*j-k for j,p in zip(JS,STARTS) for k in range(2*j+1)],dtype=np.int64)
PHASE=np.array([(-1)**k for j in JS for k in range(2*j+1)],dtype=np.int64)
assert np.array_equal(og.WEIGHT,MAG) and np.array_equal(og.M,np.subtract.outer(MAG,MAG).ravel())
assert np.bincount(og.M+QMAX).tolist()=={12:[9,36,54,36,9],15:[16,56,81,56,16],17:[1,8,30,64,83,64,30,8,1]}[DIM]
def rotation(d):
    assert d==DIM
    a=np.eye(d)
    for j,p in zip(JS,STARTS):
        n=2*j
        for t in range(n+1):
            for u in range(n+1):
                v=sum((-1)**(t-k)*math.comb(t,k)*math.comb(n-t,u-k)
                      for k in range(max(0,u-(n-t)),min(t,u)+1))
                a[p+u,p+t]=v*math.sqrt(math.comb(n,t)/math.comb(n,u))*2**(-j)
    assert np.linalg.norm(a@a.T-np.eye(d))<1.e-14
    return np.kron(a,a)

chart=json.loads((og.A/'state.json').read_text())
src=inspect.getsource(local_ball.make_local)
assert src.count('es.raw(source,js)')==1
env=dict(vars(local_ball),CHART=chart)
exec(compile(src.replace('es.raw(source,js)','es.raw(source,js,CHART)'),'make_local#chart','exec'),env)
def chart_local(lc,source,js,g,bits):
    v,ref=env['make_local'](lc,source,js,g,bits)
    # Both bond centers are negative because each has magnitude <.22 and
    # their exact sum is below -.35. Runtime also checks their magnitudes.
    total=ref-Fraction(3,2)-v.h
    assert total<Fraction(-35,100)
    note('exact bond-center sum',float(total))
    return v,ref
assert chart['state_sha256']==og.STATE and chart['source_sha256']==og.SOURCE and Fraction(chart['g'])==og.G
HERE=Path(__file__).resolve().parent/'runs'/('d%d'%DIM)/LABEL
HERE.mkdir(parents=True,exist_ok=True)
manifest=og.A/'manifest.json'
copy=HERE/'ordinary-manifest.json'
if not copy.exists():
    with tempfile.NamedTemporaryFile('wb',dir=HERE,delete=False) as f:
        f.write(manifest.read_bytes())
    try:
        try:os.link(f.name,copy)
        except FileExistsError:pass
    finally:os.unlink(f.name)
assert copy.read_bytes()==manifest.read_bytes()
note('frozen run',DIM,LABEL,og.STATE,og.G,state.digest(manifest),HERE)
