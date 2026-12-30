"""Signed 24 branch values with direct charged contractions, up to translation only."""
from pathlib import Path
import sys
root=Path(__file__).resolve().parent
sys.path.insert(1,str(root.parent))
import binding
sys.path.insert(0,str(root))
from binding import DIM,LABEL,HERE
from groups import *
from collections import Counter
from fractions import Fraction as F
import blocks,hashlib
if not __debug__:raise RuntimeError('enable assertions')
assert Path(kernel.__file__).resolve()==root/'kernel.py' and Path(runtime.__file__).resolve()==root/'runtime.py' if 'runtime' in globals() else Path(kernel.__file__).resolve()==root/'kernel.py'

def independent(dev):
    manifest=json.loads((og.A/'manifest.json').read_text())
    chart=json.loads((og.A/'state.json').read_text())
    s=list(map(F,chart['s']))
    assert sum(a*a for a in s)==1 and np.array_equal(dev.s,np.array(s,float))
    assert chart['state_sha256']==manifest['state_sha256']==og.STATE and F(chart['g'])==og.G
    h=hashlib.sha256(np.ascontiguousarray(dev.U,dtype='<i8').tobytes())
    h.update(json.dumps([str(og.ALPHA),[str(x) for x in s]],separators=(',',':')).encode('ascii'))
    assert h.hexdigest()==og.STATE
    for key,name in [('chart','state.json'),('input','input.npy'),('gauge','W.npy'),('coeff','coeff.npz')]:
        assert manifest[key+'_sha256']==state.digest(og.A/name)
    w=np.load(og.A/'W.npy',allow_pickle=False)
    assert w.shape==(4,DIM**2,DIM**2) and norm(dev.W-w)<1.e-11
    assert not w[:,og.M[:,None]!=og.M[None,:]].any()
    assert max(norm(w[i].T@w[i+2]-np.eye(DIM**2)) for i in (0,1))<5e-11
    note('state, chart, charge, reciprocal checks',h.hexdigest(),manifest['gauge_sha256'])
    # Check a trivalent raw source against the dense form on A12. No dense d^6 on larger states.
    for m in ((5,7,13) if DIM==12 else (5,)):
        D=legs(m)
        for z in (None,-1,0):
            X=dev.raw(m,np.eye(16) if z is None else None if z==-1 else np.diag(dev.isp[z]))
            for j in range(len(D)):
                if z!=0 or j:project(X,dev.e,j)
            if z==0 and len(D)==3:
                T=dev.raw(m^(1<<D[0]),np.eye(16))
                for j in range(len(D)-1):project(T,dev.e,j)
                X-=np.multiply.outer(dev.iz[D[0],0],T)
            M,f,r=dev.leaf(m,0,z)
            g=max(norm(X[np.ix_(*(dev.idx[a*dev.sign[i]] for i,a in zip(D,k)))]-Y) for k,Y in M.items())
            assert g<1.e-11 and abs(norm(X)-norms(M))<1.e-11
            note('dense sector comparison',m,z,g)
    if DIM==12:
        assert LABEL=='a12' and h.hexdigest()=='c640cc314430d061fdb89d775e2c450f80f5a904d556425ab672f15ef5c1fd91'
        assert manifest['gauge_sha256']=='6e706d8eb075ddd86748578c4425d028d0cf96fa5e670c953f7cbd97e469228b'
def graphs():
    out=[]
    for w in (2,3):
        for n,batch in env['fin_graphs'](w,8,True):
            for tr in range(1+(w!=batch.shape[1])):
                for v in batch:
                    if tr:v=((v.T&5)<<1)|((v.T&10)>>1)
                    loc={(int(x),int(y)):int(v[y,x]) for y,x in zip(*np.nonzero(v))}
                    pts=sorted(loc)
                    ms=[loc[p] for p in pts]
                    edges=tuple(sorted((p,near(p,k)) for p in pts for k in legs(loc[p]) if k>=2))
                    assert len(edges)==n+1 and len(loc)==n
                    assert min(x for x,y in pts)==min(y for x,y in pts)==0
                    assert all(near(p,d) in loc and loc[near(p,d)]&(1<<(d^2)) for p in pts for d in legs(loc[p]))
                    core=[p for p,m in loc.items() if m.bit_count()>2]
                    if len(core)==1:
                        assert loc[core[0]]==15
                        kind='bowtie'
                    else:
                        h,k=sorted(core)
                        assert (h,k) in edges
                        reach={h}
                        for _ in pts:
                            reach|={b for a,b in edges if a in reach and (a,b)!=(h,k)}|{a for a,b in edges if b in reach and (a,b)!=(h,k)}
                        kind='theta' if k in reach else 'dumbbell'
                    out.append((len(edges),edges,pts,ms,kind))
    assert len(out)==len(set(r[1] for r in out))==24
    assert Counter(r[-1] for r in out)==dict(bowtie=2,theta=14,dumbbell=8)
    return sorted(out)
def interval(t):
    X,f,r,L=t
    assert not L and len(X)==1 and r>0
    a=F(float(X[()]))
    b=F(float(r))
    lo=math.nextafter(float(a-b),-math.inf)
    hi=math.nextafter(float(a+b),math.inf)
    assert F(lo)<=a-b<a+b<=F(hi)
    return [lo,hi],float(a),float(b)
def control(rows):
    base=P/'allow'/'first-a12'
    old=[]
    for k in (0,6,12,18):
        records=[json.loads(l) for l in (base/f'branch-{k}.log').read_text().splitlines() if l.startswith('{')]
        meta,=[r for r in records if r['stage']=='coverage configuration']
        assert meta['state_sha256']==og.STATE and F(meta['coupling'])==og.G
        old.extend(r for r in records if r['stage']=='certified short branch')
    assert len(old)==24
    for h in ('w','d'):
        peak=0.
        for a,b in zip(old,rows,strict=True):
            for key in ('index','kind','edges','vertices'):assert a[key]==b[key]
            x,y=a[h];u,v=b[h]
            assert max(x,u)<=min(y,v),(h,b['index'],x,y,u,v)
            peak=max(peak,abs((x+y-u-v)*.5))
        note('A12 legacy overlap',h,len(rows),'peak absolute midpoint gap',peak)
    # Reversing the weight of the first short theta must break agreement.
    assert -rows[0]['w'][0]<old[0]['w'][0]
    note('reversed theta rejected')
def main(path):
    dest=HERE/path
    assert dest.parent==HERE and dest.suffix=='.jsonl' and not dest.exists()
    dev=Runtime(48)
    crosscheck(dev)
    independent(dev)
    rows=[]
    with dest.open('x') as f:
        def emit(row):print(json.dumps(row,separators=(',',':'),allow_nan=False),file=f,flush=True)
        emit(dict(stage='branch input',state_sha256=og.STATE,source_sha256=og.SOURCE,
            manifest=state.digest(og.A/'manifest.json'),g=str(og.G),a=str(og.ALPHA),square=dev.check_square))
        for i,(e,edges,pts,ms,kind) in enumerate(graphs()):
            inc=[list(t) for _,t,_ in network(pts,ms)]
            assert set(Counter(q for l in inc for q in l).values())=={2}
            run=dev.group(inc,ms,True)
            w,x,a=interval(run(None))
            d,y,b=interval(run(-1))
            row=dict(stage='certified short branch',index=i,kind=kind,edges=e,vertices=len(pts),
                w=w,d=d,raw=[x,a,y,b],geometry=edges,sites=pts,masks=ms)
            rows.append(row)
            if DIM!=12:emit(row)
            note('short branch',i,kind,x,a,y,b)
        if DIM==12:
            control(rows)
            for row in rows:emit(row)
    note('signed envelopes',len(rows),'summed radii',sum(r['raw'][1] for r in rows),sum(r['raw'][3] for r in rows))
    note('complete',dest.name,state.digest(dest))
if __name__=='__main__':main(sys.argv[3])
