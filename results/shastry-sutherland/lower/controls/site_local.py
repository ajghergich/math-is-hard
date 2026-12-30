"""Test a fresh cK local bound after a wallpaper-null dimer adjustment."""
from pathlib import Path
from dataclasses import replace
from collections import Counter
from fractions import Fraction as F
import runpy,sys,json
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from scaled_local import local,Done,digest
assert __debug__

def geometry(p,offset):
    assert len(offset)==9 and all(type(j) is int and abs(j)<=10**9 for j in offset)
    assert sum(offset)==0
    seq=p['SITES']
    assert len(seq)==18 and seq==tuple(x for d in p['STAR'] for x in p['endpoints'](d))
    perms=p['patch_permutations']()
    assert len(perms)==4
    for a in perms:
        for j in range(9):
            x,y=a[2*j:2*j+2]
            assert x//2==y//2 and offset[j]==offset[x//2]
    edge=lambda x:p['coordinate_word'](x,2)
    want=Counter({edge(p['endpoints'](v)):4 for v in p['CELL_DIMERS']})
    assert len(want)==2
    for placement in (seq,tuple(map(p['rotate'],seq))):
        for j in range(9):
            got=Counter(edge(pair) for pair in p['transform_tables'](placement[2*j:2*j+2]))
            assert got==want

def subtract(mat,kets,row,phase,offset):
    # sum(offset)=0 removes the identity terms of the nine doubled projectors.
    assert sum(offset)==0 and 0<len(offset)<=9
    assert all(type(j) is int and abs(j)<=10**9 for j in offset)
    assert mat.dtype==kets.dtype==np.int64 and mat.shape==(len(mat),len(mat))
    assert row.shape==phase.shape==kets.shape and np.all(kets[1:]>kets[:-1])
    assert 0<=int(min(kets))<=int(max(kets))<4**len(offset)
    assert -1<=int(min(row)) and int(max(row))<len(mat)
    used=row>=0
    assert np.all(abs(phase[used].astype(np.int64))==1) and not np.any(phase[~used])
    assert max(np.bincount(row[used]))<=8
    assert max(abs(int(q)) for q in (mat.min(),mat.max()))+8*sum(map(abs,offset))<2**53
    out=mat.copy()
    for j,d in enumerate(offset):
        v=((kets>>(2*j))^(kets>>(2*j+1)))&1
        dest=kets^((3*v)<<(2*j))
        perm=np.searchsorted(kets,dest)
        assert np.array_equal(kets[perm],dest) and np.array_equal(perm[perm],np.arange(len(kets)))
        i=np.flatnonzero(used&used[perm])
        z=perm[i]
        np.add.at(out,(row[i],row[z]),-d*phase[i].astype(np.int64)*phase[z])
    assert np.array_equal(out,out.T)
    return out

def controls(folder):
    p=runpy.run_path(str(folder/'run.py'))['certified_lower_bound'].__globals__
    geometry(p,[-8]+[1]*8)
    for name,o in [('unbalanced',[-7]+[1]*8),('wrong symmetry',[0,1,-1]+[0]*6),('range',[-8*10**9]+[10**9]*8)]:
        try:geometry(p,o)
        except AssertionError:print('rejected',name)
        else:raise AssertionError(name)
    local2=np.array([[2,0,0,0],[0,1,1,0],[0,1,1,0],[0,0,0,2]],dtype=np.int64)
    for m in range(2,5):
        w=[-sum(range(1,m))]+list(range(1,m))
        a=sum(v*np.kron(np.eye(4**(m-j-1),dtype=np.int64),np.kron(local2,np.eye(4**j,dtype=np.int64))) for j,v in enumerate(w))
        bits=p['kets'](2*m,m)
        ix=np.arange(len(bits))
        for width in range(1,5):
            row=ix//width
            phase=(-1)**(ix//3)
            if width>1:
                row[1::width]=-1
                phase[1::width]=0
            u=np.zeros((len(bits),max(row)+1),dtype=np.int64)
            u[ix,row]=phase
            source=np.eye(u.shape[1],dtype=np.int64)*13
            b=subtract(source,bits,row,phase,w)
            assert np.array_equal(b,source-u.T@a[np.ix_(bits,bits)]@u)
        print('independent signed projector check on',m,'dimers and four signed orbit maps')
    print('four images per class at each of the 18 positions, both patches, and geometry checks passed')

def run(folder,r,offset,steps):
    assert 2<=r<=2**24 and steps and all(0<k<=100000 for k in steps)
    src=folder/'run.py'
    assert digest(folder/'witness.npz') in src.read_text()
    print('files',[(z,digest(folder/z)) for z in ('run.py','witness.npz','claim.json')],flush=True)
    p=runpy.run_path(str(src))['certified_lower_bound'].__globals__
    g=F(json.loads((folder/'claim.json').read_text())['interval'][0])
    assert g==F(32853,50000)
    geometry(p,offset)
    c=1+F(1,r)
    print('multiple of K',c,flush=True)
    print('null site offsets',','.join(map(str,offset)),flush=True)
    print('four copies per dimer class at every position on both placements, stabilizer invariant',flush=True)
    def compare(sites,blocks,h,delta,*,bits,local_cushion,**kwargs):
        assert tuple(sites)==tuple(p['SITES']) and g*(1-delta/2)==F(6523,10000)
        assert h==F(p['PATCH_PARAMETERS']['h']) and bits==p['PATCH_PARAMETERS']['bits']
        states=p['kets'](18,9)
        vac=p['dimer_signs'](states,18)
        seen=[]
        bounds=[]
        for block in blocks:
            assert block.denominator==330301440000
            seen.append(block.key)
            modified=replace(block,matrix=subtract(block.matrix,states,block.row,block.phase,offset))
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
    else:run(Path(sys.argv[1]),int(sys.argv[2]),list(map(int,sys.argv[3].split(','))),list(map(int,sys.argv[4:])))
