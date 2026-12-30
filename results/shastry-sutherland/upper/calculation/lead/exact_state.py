"""Construct a rational repaired state for any tested integer spin list.

The reference is the zeroth-order term on the tree. It is not the energy
on the square lattice. The actual comparison also needs all connected loops.
"""
from fractions import Fraction as F
from itertools import product
from math import comb,isqrt
from pathlib import Path
from time import monotonic
import hashlib,json,sys,argparse
import numpy as np
LEAD=Path(__file__).resolve().parent
SRC=LEAD.parents[1]/'test6785/repair/lp3-review-delta'
sys.path.insert(0,str(SRC))
import exact_tensor as T
import log_context
def check_inputs():
    expected={line.split()[1]:line.split()[0] for line in (SRC/'SHA256SUMS').read_text().splitlines()}
    for name in ('exact_tensor.py','log_context.py','lp3-state.json'):
        assert digest(SRC/name)==expected[name]
    T.check_geometry()
def digest(f):
    return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def exact_chart(q,sizes):
    g=1+np.sqrt(1-np.dot(np.array(sizes[1:]),q*q))
    t=[F.from_float(float(x/g)) for x in q]
    u=sum(s*x*x for s,x in zip(sizes[1:],t))
    a=[(1-u)/(1+u)]+[2*x/(1+u) for x in t]
    return tuple(x for x,n in zip(a,sizes) for _ in range(n))
def raw(path,js,chart=None):
    sha=digest(path)
    y=np.load(path,allow_pickle=False)
    dims=[2*j+1 for j in js]
    d=sum(dims);b=T.BITS;r=len(js)-1
    off=np.cumsum([0]+dims[:-1]).tolist()
    assert y.dtype==np.float64 and y.ndim==1 and np.all(np.isfinite(y))
    assert js[0]==0 and all(j in (0,1,2) for j in js) and r>0
    if sha==T.LP3_HASH:
        chart=json.loads(T.LP3_STATE.read_text())
    if chart is not None:
        assert chart['source_sha256']==sha
        s=tuple(map(F,chart['s']))
    else:
        s=exact_chart(y[-r:],dims)
    assert len(s)==d and min(s)>0 and sum(v*v for v in s)==1
    for p,n in zip(off,dims):assert len(set(s[p:p+n]))==1
    Z=np.zeros((16,)+(d,)*4,dtype=np.int64)
    pos=norm=energy=nround=0
    for legs in product(range(len(js)),repeat=4):
        loc=tuple(slice(off[i],off[i]+dims[i]) for i in legs)
        block=Z[(slice(None),*loc)]
        limit=0
        for A,h,v in T.templates(*(js[i] for i in legs)):
            k=T.nearest_radical(y[pos],h)
            pos+=1
            limit+=abs(k)*int(np.max(abs(A)))
            assert limit<2**62
            block+=k*A
            norm+=k*k*h;energy+=k*k*h*v;nround+=h
    assert pos==len(y)-r
    return Z,s,F(norm,1<<(2*b)),F(energy,1<<(2*b)),F(nround,1<<(2*b+2)),sha

def gram(Z,js,norm,a,s,verbose=True):
    # Compute every physical diagonal slice with unbounded Python integers.
    # Rows at different magnetic levels have disjoint support, checked below.
    # The products of opposite messages remove all their binomial square roots.
    b=T.BITS;d=len(s)
    labels=[j-k for j in js for k in range(2*j+1)]
    sizes=[2*j+1 for j in js]
    bins=[comb(2*j,k) for j in js for k in range(2*j+1)]
    w=np.array(bins,dtype=np.int64)
    weights=(w[:,None,None]*w[None,:,None]*w[None,None,:]).ravel()
    groups=[np.where(np.array(labels)==m)[0] for m in sorted(set(labels))]
    normi=norm*(1<<(2*b));assert normi.denominator==1
    zops=np.array([[1-2*((p>>(3-j))&1) for p in range(16)] for j in range(4)],dtype=object)
    messages=[];margins=[];grams=[]
    for leg in range(4):
        X=Z.swapaxes(leg+1,1).reshape(16,d,-1)
        # The binomial products are independent of the order of the three legs.
        phys=np.zeros((16,d,d),dtype=object)
        for p in range(16):
            seen=np.zeros(len(weights),dtype=bool)
            for idx in groups:
                part=X[p,idx]
                mask=np.any(part,axis=0)
                assert not np.any(seen & mask)
                seen|=mask
                if mask.any():
                    B=part[:,mask].astype(object)
                    phys[p][np.ix_(idx,idx)]=(B*weights[mask].astype(object))@B.T
        g=phys.sum(axis=0)
        assert sum(g[i,i]*bins[i] for i in range(d))==int(normi)
        messages.append((zops@phys.reshape(16,-1)).reshape(4,d,d))
        # Compare every entry to the independent multiplicity decomposition.
        starts=np.cumsum([0]+sizes[:-1]).tolist()
        test=np.zeros((d,d),dtype=object)
        for u,x in enumerate(starts):
            for v,y in enumerate(starts):
                if js[u]!=js[v]:continue
                for k in range(sizes[u]):
                    assert g[x+k,y+k]*bins[x+k]==g[x,y]
                    test[x+k,y+k]=g[x,y]
        assert np.array_equal(test,g*np.array(bins,dtype=object)[:,None])
        R=[[F(i==j)*s[i]**2-a*F(test[i,j],1<<(2*b)) for j in range(d)] for i in range(d)]
        assert sum(R[i][i] for i in range(d))==1-a*norm>0
        # Strict Gershgorin positivity after a positive diagonal congruence.
        margin=min(R[i][i]/s[i]**2-sum(abs(R[i][j])/(s[i]*s[j]) for j in range(d) if i!=j)
                   for i in range(d))
        assert margin>0
        margins.append(margin)
        grams.append(R)
        if verbose:print('exact gram',leg,'lower relative',float(margin),flush=True)
    C=[F(0),F(0)]
    pair=[]
    for axis in range(2):
        for c0,(p,q) in enumerate(T.CROSS[axis]):
            x=messages[axis+2][p]*messages[axis][q]
            v=sum(F(x[i,j]*bins[i]*bins[j],1<<(4*b+2))/(s[i]*s[j]) for i in range(d) for j in range(d) if x[i,j])
            pair.append(3*a*a*v)
            C[int(c0<2)]+=pair[-1]
    return margins,C,pair,grams

def run(path,js,g,out=None,bits=24,compare=None):
    tic=monotonic()
    check_inputs()
    tags=tuple(map(int,js))
    a=1-F(1,1<<bits)
    raw0=raw(path,tags)
    Z,s,norm,H0,rounding,sha=raw0
    sid=log_context.state_id(Z,s,a)
    print('state',sid,'source',sha,'seconds',monotonic()-tic,flush=True)
    margins,(D,S),edges,Rs=gram(Z,tags,norm,a,s)
    S+=a*H0
    assert S<0
    x=(-F(3,2)-D)/S
    ref=D+g*S+F(3,2)
    result=dict(js=js,source_sha256=sha,state_sha256=sid,a=str(a),s=[str(t) for t in s],bits=T.BITS,
                norm=str(norm),tau=str(1-a*norm),H0=str(H0),rounding_square=str(rounding),
                scaled_residual_margins=list(map(str,margins)),edges=list(map(str,edges)),
                tree_dimer=str(D),tree_square=str(S),tree_crossing=str(x),g=str(g),tree_plus_three_halves=str(ref))
    if compare:
        old=json.loads((compare/'allowance.json').read_text())
        assert old['state_sha256']==sid and F(old['g'])==g
        l=[json.loads(t) for t in (compare/'local.log').read_text().splitlines() if t.startswith('{')]
        lo,hi=next(r['tree_energy_plus_3_over_2'] for r in l if 'tree_energy_plus_3_over_2' in r)
        assert F(lo)<ref<F(hi)
        assert not F(lo)<=ref-edges[0]*g<=F(hi)
        print('control same exact chart and tree enclosure, dropped bond rejected',flush=True)
    if out:
        with out.open('x') as z:json.dump(result,z,indent=2)
    print('tree only',js,'g',g,'cross',float(x),'D',float(D/4),'S',float(S/4),'cell excess',float(ref),
          'seconds',monotonic()-tic,flush=True)
    return result

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('source',type=Path)
    p.add_argument('--js',default='01110')
    p.add_argument('--g',type=F,default=F(677,1000))
    p.add_argument('--bits',type=int,default=24)
    p.add_argument('--out',type=Path)
    p.add_argument('--compare',type=Path)
    args=p.parse_args()
    run(args.source,args.js,args.g,args.out,args.bits,args.compare)
