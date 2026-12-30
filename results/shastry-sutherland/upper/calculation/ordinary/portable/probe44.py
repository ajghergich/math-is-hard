"""Estimate the sensitivity of the strip screen to the four exceptional entries."""
from pathlib import Path
import hashlib,sys,runpy
import numpy as np
from math import log

O=Path(__file__).resolve().parent.parent
R=O.parent
h=runpy.run_path(str(R/'lead'/'majorant.py'))
seed=np.load(h['study']/'lead'/'tie5lp3.npz')['u']
def run(path,z):
    with np.load(path,allow_pickle=False) as raw:
        fixed={k:raw[k] for k in ['one','horizontal','vertical']}
    print('diagnostic only',path,hashlib.sha256(path.read_bytes()).hexdigest(),'z',z)
    print('exact numerical product centers',fixed['one'][:,15]**2)
    print('provided pairs',fixed['horizontal'][:,15,15],fixed['vertical'][:,15,15])
    roots=[]
    for factor in (1.,.80,.65,.55,.48):
        for key in ('horizontal','vertical'):
            fixed[key][:,15,15]=fixed['one'][:,15]**2*factor
        T=h['data'](fixed)
        assert abs(T[1][15,15]-factor**.25)<2.e-12
        a=h['Choice'](5,T)
        u=a.gauges(seed.copy())
        def measure(x):
            F,G,Q,ok,_,_=a.analyze(u,x,False,eps=1.e-9,limit=180,final=True)
            assert ok and np.all(Q>0)
            return float(Q.max())
        v=measure(z)
        if not roots:
            v0=v
            slope=(log(v)-log(measure(z-.001)))/.001
            assert slope>0
        dz=log(v0/v)/slope
        print('factor',factor,'root',v,'effective dz',dz,'first order z at root one',z-log(v)/slope)
        roots.append(v)
    assert all(x>=y-1.e-7 for x,y in zip(roots,roots[1:]))
if __name__=='__main__':
    args=sys.argv[1:]
    assert len(args)>0 and len(args)%2==0
    for path,z in zip(args[::2],args[1::2]):run(Path(path),float(z))
