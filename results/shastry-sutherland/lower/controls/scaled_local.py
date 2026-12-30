"""Test the price (t+alpha)/c using the local comparison for cK."""
from pathlib import Path
from fractions import Fraction as F
import json,sys,runpy
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from local_occupation import evaluate,digest,Done
assert __debug__
def rounded(a,y,den,r):
    # a is the original K numerator and y includes the subtracted charge.
    assert a.shape==y.shape and a.dtype==y.dtype==np.int64
    assert type(r) is int and 2<=r<=2**24
    assert type(den) is int and 0<den<2**53
    assert max(abs(int(t)) for t in (a.min(),a.max(),y.min(),y.max()))<2**53
    z=y+np.floor_divide(a,r)
    assert max(abs(int(t)) for t in (z.min(),z.max()))<2**53
    return z,F(1,den)

def local(p,block,bits,h,cushion,vac,steps,r):
    # Keep the existing orbit, trial charge, sign, residual and range checks.
    def center(y,den,size,overlap,vac_den,z,shift):
        new,loss=rounded(block.matrix,y,den,r)
        a,b=p['local_center'](new,den,size,overlap,vac_den,z,shift)
        return a,b+loss
    inner=dict(p,local_center=center)
    return evaluate(inner,block,bits,h,cushion,vac,steps)

def check():
    t=F(238,32853)
    b=F(6523,10000)
    v=np.array([[-2**50-1,-1,0],[1,2**50+1,137]],dtype=np.int64)
    x=np.array([[144,-33,4],[17,59,-1]],dtype=np.int64)
    y=v-543*x
    for r in (2,13,127,1024,6000,2**24):
        d=330301440000
        w,loss=rounded(v,y,d,r)
        assert loss==F(1,d)
        for a,q,z in zip(v.flat,y.flat,w.flat):
            delta=(F(int(q))+F(int(a),r)-int(z))/d
            assert 0<=delta<loss
        c=1+F(1,r)
        alpha=F(27,10**6)
        g=b/(1-(t+alpha)/c)
        assert g*(c-t-alpha)==b*c
        assert (g>F(32853,50000))==(alpha>t/r)
        assert g!=b/(1-t-alpha)
    print('signed integer floor and lattice scale checked on six denominators')
    for tag,a,q,d,r in [('cast overflow',v*6,y*6,1,2),('negative ratio',v,y,1,-1),('zero denominator',v,y,0,2)]:
        try:rounded(a,q,d,r)
        except AssertionError:print('rejected',tag)
        else:raise AssertionError(tag)

def run(folder,r,steps):
    assert type(r) is int and 2<=r<=2**24 and steps
    src=folder/'run.py'
    assert digest(folder/'witness.npz') in src.read_text()
    print('files',[(z,digest(folder/z)) for z in ('run.py','witness.npz','claim.json')],flush=True)
    p=runpy.run_path(str(src))['certified_lower_bound'].__globals__
    g=F(json.loads((folder/'claim.json').read_text())['interval'][0])
    assert g==F(32853,50000)
    c=1+F(1,r)
    print('multiple of K',c,flush=True)
    def compare(sites,blocks,h,delta,*,bits,local_cushion,**kwargs):
        assert len(sites)==18 and tuple(sites)==tuple(p['SITES'])
        assert tuple(sites)==tuple(x for d in p['STAR'] for x in p['endpoints'](d))
        assert g*(1-delta/2)==F(6523,10000)
        assert h==F(p['PATCH_PARAMETERS']['h']) and bits==p['PATCH_PARAMETERS']['bits']
        vac=p['dimer_signs'](p['kets'](18,9),18)
        seen=[]
        bounds=[]
        for block in blocks:
            seen.append(block.key)
            bounds.append(local(p,block,bits,h,local_cushion,vac,steps,r))
        assert tuple(seen)==tuple(p['SECTORS']) and len(set(seen))==8
        charge=min(bounds)
        price=(delta/2+charge)/c
        new=F(6523,10000)/(1-price)
        assert g<new<1
        print('local occupation price',charge,'direct endpoint',new,'floor ppb',new*10**9//1,flush=True)
        raise Done
    p['certify_pair']=compare
    try:
        with np.errstate(all='ignore'):p['certified_lower_bound']()
    except Done:print('local comparison only. Require the matching whole primary calculation.')
    else:raise ValueError('missing local comparison')
if __name__=='__main__':
    if sys.argv[1:]==['--check']:check()
    else:run(Path(sys.argv[1]),int(sys.argv[2]),list(map(int,sys.argv[3:])))
