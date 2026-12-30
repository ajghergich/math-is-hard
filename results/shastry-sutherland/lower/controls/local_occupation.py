"""Repeat the eight local comparisons with an exact additional triplet charge.

Use only after the complete primary run. This alternative replaces the uniform
local bonus. It does not change its input packet or replay the Schur test.
"""
import argparse,hashlib,json,runpy,sys
from pathlib import Path
from fractions import Fraction as F
import numpy as np
assert __debug__

def twice_count(kets,row,phase,m):
    # Each physical dimer has projector (I+Swap)/2. Restrict to signed orbits.
    assert 1<=m<=9 and kets.dtype==np.int64 and len(kets)<=48620
    assert kets.shape==row.shape==phase.shape and np.all(kets[1:]>kets[:-1])
    assert int(kets[0])>=0 and int(kets[-1])<1<<(2*m)
    used=row>=0
    assert np.all(abs(phase[used].astype(np.int64))==1) and not np.any(phase[~used])
    size=np.bincount(row[used])
    assert len(size)>0 and np.min(size)>0 and np.max(size)<=8
    out=np.diag(m*size).astype(np.int64)
    for k in range(0,2*m,2):
        mixed=((kets>>k)^(kets>>(k+1)))&1
        other=kets^(mixed*(3<<k))
        perm=np.searchsorted(kets,other)
        assert np.array_equal(kets[perm],other) and np.array_equal(perm[perm],np.arange(len(kets)))
        keep=used&used[perm]
        a=np.flatnonzero(keep)
        b=perm[a]
        np.add.at(out,(row[a],row[b]),phase[a].astype(np.int64)*phase[b])
    assert np.max(abs(out))<=16*m and np.array_equal(out,out.T)
    return out

def controls():
    import itertools
    # Compare with the Pauli formula in the full space on up to four dimers.
    I=np.eye(2,dtype=np.int64)
    X=np.array([[0,1],[1,0]],dtype=np.int64)
    Z=np.diag([1,-1]).astype(np.int64)
    local=3*np.eye(4,dtype=np.int64)+np.kron(X,X)+np.kron(Z,Z)-np.kron(X@Z,X@Z)
    assert not np.any(local%2)
    for m in range(1,5):
        full=sum(np.kron(np.eye(4**(m-i-1),dtype=np.int64),np.kron(local//2,np.eye(4**i,dtype=np.int64))) for i in range(m))
        states=np.array([k for k in range(4**m) if k.bit_count()==m],dtype=np.int64)
        block=full[np.ix_(states,states)]
        n=len(states)
        rng=np.random.default_rng(2300+m)
        for r in (1,2,3,5):
            row=np.arange(n)//r
            phase=rng.choice([-1,1],n)
            if r>1:
                row[1::r]=-1
                phase[1::r]=0
            u=np.zeros((n,1+max(row)),dtype=np.int64)
            u[np.arange(n),row]=phase
            computed=twice_count(states,row,phase,m)
            assert np.array_equal(computed,u.T@block@u)
        print('Pauli and swap congruences agree on',m,'dimers and four orbit maps')
    try:twice_count(states[:-1],np.arange(n-1),np.ones(n-1,dtype=int),m)
    except (AssertionError,IndexError):print('incomplete sector rejected')
    else:
        # The missing highest word can be fixed under all the dimer swaps.
        # Remove a specifically chosen endpoint of a nontrivial swap instead.
        i=next(i for i,q in enumerate(states) if int(q)&3==1)
        try:twice_count(np.delete(states,i),np.arange(n-1),np.ones(n-1,dtype=int),m)
        except (AssertionError,IndexError):print('non-closed sector rejected')
        else:raise AssertionError('missing swap accepted')
    try:twice_count(states,np.arange(n),np.full(n,2,dtype=int),m)
    except AssertionError:print('bad signed orbit rejected')
    else:raise AssertionError('bad sign accepted')

def evaluate(p,block,bits,h,cushion,vacuum,steps):
    row,phase=block.row,block.phase
    n=len(block.matrix)
    keep,size=p['check_basis'](row,phase,n,len(vacuum))
    overlap,coords=p['orbit_vacuum'](row,phase,size,vacuum)
    den=block.denominator
    mat=block.matrix
    assert mat.dtype==np.int64 and mat.shape==(n,n) and np.array_equal(mat,mat.T)
    assert type(den) is int and 0<den<2**53
    num=p['magnitude'](mat)
    q=block.amplitudes
    assert q.dtype==np.int64 and len(q)==n and p['magnitude'](q)*int(size.max())<2**53
    z=np.ldexp((q*size[:,None]).astype(np.float64),-bits)
    x=twice_count(p['kets'](18,9),row,phase,9)
    assert int(np.sum(abs(coords)))<=512 and not np.any(x@coords)
    vden=int(np.count_nonzero(vacuum))
    assert vden==512
    for ppb in steps:
        assert 0<ppb<=100000
        k=(ppb*den+18*10**9-1)//(18*10**9)
        assert num+144*k<2**53
        y=mat-k*x
        assert p['magnitude'](y)*int(np.sum(abs(coords)))<2**62 and not np.any(y@coords)
        center,rad=p['local_center'](y,den,size,overlap,vden,z,h+cushion)
        del y
        try:
            reserve=p['prove_positive'](center,rad,cushion*int(size.min()))
        except ValueError as exc:
            print('trial failed',block.key,ppb,str(exc),flush=True)
            del center
            continue
        assert reserve>0
        amount=F(18*k,den)
        assert amount>=F(ppb,10**9)
        floor=(reserve*10**12)//int(size.max())
        assert floor>=0
        print('accepted',block.key,'ppb',ppb,'k',k,'den',den,'extra ppt',floor,flush=True)
        return amount+F(floor,10**12)
    raise ValueError('no successful occupation comparison for '+str(block.key))

class Done(Exception):pass

def digest(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def run(folder,steps):
    assert steps and all(0<k<=100000 for k in steps)
    print('files',[(z,digest(folder/z)) for z in ('run.py','witness.npz','claim.json')],flush=True)
    src=folder/'run.py'
    assert digest(folder/'witness.npz') in src.read_text()
    p=runpy.run_path(str(src))['certified_lower_bound'].__globals__
    endpoint=F(json.loads((folder/'claim.json').read_text())['interval'][0])
    def local(sites,blocks,h,delta,*,bits,local_cushion,**kwargs):
        assert len(sites)==18 and tuple(sites)==tuple(p['SITES'])
        assert tuple(sites)==tuple(x for d in p['STAR'] for x in p['endpoints'](d))
        assert endpoint*(1-delta/2)==F(6523,10000)
        assert h==F(p['PATCH_PARAMETERS']['h']) and bits==p['PATCH_PARAMETERS']['bits']
        vac=p['dimer_signs'](p['kets'](18,9),18)
        seen=[]
        bounds=[]
        for block in blocks:
            seen.append(block.key)
            bounds.append(evaluate(p,block,bits,h,local_cushion,vac,steps))
        assert tuple(seen)==tuple(p['SECTORS']) and len(set(seen))==8
        charge=min(bounds)
        new=F(6523,10000)/(1-delta/2-charge)
        assert endpoint<new<1
        print('local occupation price',charge,'direct endpoint',new,'floor ppb',new*10**9//1,flush=True)
        raise Done
    p['certify_pair']=local
    try:
        with np.errstate(all='ignore'):p['certified_lower_bound']()
    except Done:print('local comparison only. Require the matching whole primary calculation.')
    else:raise ValueError('missing local comparison')
if __name__=='__main__':
    if sys.argv[1:]==['--check']:controls()
    else:run(Path(sys.argv[1]),list(map(int,sys.argv[2:])))
