"""Test a fresh cK local bound after wallpaper-null dimer and four-spin adjustments."""
from pathlib import Path
from dataclasses import replace
from collections import Counter
from fractions import Fraction as F
import runpy,sys,json
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from scaled_local import local,Done,digest
assert __debug__

from site_local import geometry,subtract
from matching import verify,adjust,apply,matchings,directions

def controls(folder):
    p=runpy.run_path(str(folder/'run.py'))['certified_lower_bound'].__globals__
    dirs=directions(p)
    assert dirs.shape==(20,108)
    print('verified each of 20 proposed integer directions over 108 matchings')
    E=matchings()
    u=list(map(int,dirs[0]))
    bad=[1,-1]+[0]*106
    wrong=[int(e in [0,3,6,9])-int(e in [1,4,7,10]) for e in range(108)]
    for reason,trial in [('length',u[:-1]),('asymmetry',bad),('placement',wrong),('total',u[:-1]+[u[-1]+1]),('range',[v*10**10 for v in u])]:
        try:verify(p,trial)
        except AssertionError:print('rejected',reason)
        else:raise AssertionError(reason)
    for n in (2,3,4):
        # Full ket enumeration. Rebuild each matching by permuting a list of bits.
        bits=p['kets'](2*n,n)
        vac=p['dimer_signs'](bits,2*n)
        ix=np.arange(len(bits))
        raw=matchings(n)
        values=list(range(1,len(raw)))
        values.append(-sum(values))
        w=dict(zip(raw,values))
        op=np.zeros((len(bits),len(bits)),dtype=np.int64)
        for e,v in w.items():
            for j,x in enumerate(bits):
                s=list(format(int(x),'0%db'%(2*n))[::-1])
                for a,b in e:s[a],s[b]=s[b],s[a]
                i=list(bits).index(int(''.join(s[::-1]),2))
                op[i,j]+=v
        assert not np.any(op@vac)
        for width in (1,2,3,4):
            row=ix//width
            sign=(-1)**(ix//3)
            if width>1:
                row[1::width]=-1
                sign[1::width]=0
            U=np.zeros((len(bits),max(row)+1),dtype=np.int64)
            U[ix,row]=sign
            A=13*np.eye(U.shape[1],dtype=np.int64)
            assert np.array_equal(adjust(A,bits,row,sign,w,vac),A-U.T@op@U)
        print('independent signed basis agreement on',n,'dimers, 4 maps')
    try:adjust(A,bits,row,sign,w,ix)
    except AssertionError:print('rejected wrong vacuum')
    else:raise AssertionError('damaged vacuum')

def run(folder,r,offset,weights,steps):
    assert 2<=r<=2**24 and steps and all(0<k<=100000 for k in steps)
    src=folder/'run.py'
    assert digest(folder/'witness.npz') in src.read_text()
    print('files',[(z,digest(folder/z)) for z in ('run.py','witness.npz','claim.json')],flush=True)
    p=runpy.run_path(str(src))['certified_lower_bound'].__globals__
    g=F(json.loads((folder/'claim.json').read_text())['interval'][0])
    assert g==F(32853,50000)
    geometry(p,offset)
    w=verify(p,weights)
    c=1+F(1,r)
    print('multiple of K',c,flush=True)
    print('null site offsets',','.join(map(str,offset)),flush=True)
    print('matching weights',','.join(map(str,weights)),flush=True)
    print('108 invariant coefficients, zero signed inventory on both placements',flush=True)
    print('four copies per dimer class at every position on both placements, stabilizer invariant',flush=True)
    def compare(sites,blocks,h,delta,*,bits,local_cushion,**kwargs):
        assert tuple(sites)==tuple(p['SITES']) and g*(1-delta/2)==F(6523,10000)
        assert h==F(p['PATCH_PARAMETERS']['h']) and bits==p['PATCH_PARAMETERS']['bits']
        assert local_cushion==F(1,2**21)
        local_cushion=F(1,2**25)
        print('additional local cushion',local_cushion,flush=True)
        states=p['kets'](18,9)
        vac=p['dimer_signs'](states,18)
        seen=[]
        bounds=[]
        for block in blocks:
            assert block.denominator==330301440000
            seen.append(block.key)
            site=subtract(block.matrix,states,block.row,block.phase,offset)
            modified=replace(block,matrix=adjust(site,states,block.row,block.phase,w,vac))
            del site
            bounds.append(local(p,modified,bits,h,local_cushion,vac,steps,r))
            del modified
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
    if sys.argv[1]=='--check':controls(Path(sys.argv[2]))
    else:run(Path(sys.argv[1]),int(sys.argv[2]),list(map(int,sys.argv[3].split(','))),list(map(int,sys.argv[4].split(','))),list(map(int,sys.argv[5:])))
