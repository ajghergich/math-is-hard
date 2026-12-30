"""Pair exact transposed sectors. Bound only the chosen numerical representative."""
from collections import defaultdict
import inspect,math
from pathlib import Path
import numpy as np
import fast
from fast import c,b,kernel,adapt,digest,sha,record,LocalCaps,separate,bind,choose,GIDS

def charge_prices(C,axes,mark,lp,rp,f):
    # Entries are the full and residual scalar majorants for each q,r.
    X,_,_=lp
    Y,_,_=rp
    Z=defaultdict(list)
    for (e,a,t,d),vals in Y.items():
        Z[-d,-e].append((a,t,vals))
    cap=C.order(axes,mark)
    off=C.qmax
    prices=defaultdict(lambda:[0.,0.])
    for (e,a,t,d),(u,r,h) in X.items():
        for j,k,(v,s,g) in Z[e,d]:
            q=-e-a
            p=d-j
            assert q==t+d and p==k-e
            w=min(f,float(cap[off-a,off-t,off-j,off-k]))
            assert w>=0
            z=prices[q,p]
            z[0]+=w*u*v
            z[1]+=w*min(r*v+h*s,s*u+g*r)
    return dict(prices)

def representatives(prices):
    assert prices and all(math.isfinite(t) and t>=0 for z in prices.values() for t in z)
    assert {(-q,-r) for q,r in prices}==prices.keys()
    active={}
    fee=0.
    for q,r in sorted(prices):
        if (q,r)<(0,0):continue
        pair=((q,r),(-q,-r))
        mult=1 if (q,r)==(0,0) else 2
        i=min(pair,key=lambda x:prices[x][1])
        cost=min(prices[j][0] for j in pair)
        # Charge the full upper bound for a block if it costs at most
        # 1.04 times the residual. Otherwise evaluate just one orientation.
        if cost>1.04*prices[i][1]:
            active[i]=mult
            cost=prices[i][1]
        fee+=mult*cost
    return fee,active

def estimate(C,axes,mark,lp,rp,x,y,h0,h1,f):
    price,active=representatives(charge_prices(C,axes,mark,lp,rp,f))
    _,ex,lx=lp
    _,ey,ly=rp
    # Any tuple has multiplicity at most two. Charge both telescope
    # directions for half-formation roundoff because each tuple can choose.
    fixed=2*f*(ex*y+ey*x+lx*(y+h1)+ly*(x+h0))
    return 1.0001*(fixed+price)+1.e-54,active

def combine(batch):
    p,weight,*_=batch[0]
    assert all((a,b)==(p,weight) for a,b,*_ in batch)
    counts=[]
    for a,b,F,G in batch:
        n=len(next(iter(F.values())))
        assert 1<=n<=64 and all(len(z)==n for z in (*F.values(),*G.values()))
        counts.append(n)
    assert sum(counts)<=64
    if len(batch)==1:return batch[0]
    def dense(t):
        out={}
        pos=0
        for row,n in zip(batch,counts,strict=True):
            for key,v in row[t].items():
                if key not in out:
                    out[key]=np.zeros((sum(counts),*v.shape[1:]),dtype=v.dtype)
                assert out[key].shape[1:]==v.shape[1:]
                out[key][pos:pos+n]=v
            pos+=n
        return out
    return p,weight,dense(2),dense(3)

def fused(spokes,J,L,R,N,M,x,y,active,stats):
    grouped=defaultdict(list)
    for (q,r),w in active.items():
        assert w==(1 if q==r==0 else 2) and (w==1 or (-q,-r) not in active)
        for p,A,B,C,D in fast.jobs({q:L[q]},{q:R[q]},{r:N[r]},{r:M[r]},{q:x[q]},{r:y[r]}):
            assert p==q-r
            n=next(iter(A.values())).shape[-1]*next(iter(C.values())).shape[-1]
            grouped[p,w].append((n,A,B,C,D))
    for (p,w),rows in grouped.items():
        batch=[]
        used=0
        for n,A,B,C,D in sorted(rows,key=lambda row:-row[0]):
            if used and used+n>64:
                stats[5]+=1
                yield combine(batch)
                batch=[]
                used=0
            F=spokes(A,D,J,(0,3))
            G=spokes(B,C,J,(1,2))
            if not F or not G:continue
            assert n==len(next(iter(F.values())))
            stats[4]+=n
            used+=n
            batch.append((p,w,F,G))
        if batch:
            stats[5]+=1
            yield combine(batch)

def source(m):
    s=fast.source(m)
    def edit(a,z):
        nonlocal s
        s=adapt.fix(s,a,z)
    start=s.index('        tight=charge_bound(')
    end=s.index('            val+=apply0(',start)
    s=s[:start]+'''        tight,active=estimate(Caps,axes0,e0,lp,rp,x,y,h0,h1,f)
        val=0.
        Xcut,Ycut,total,skip,fee=plan(lcurve,rcurve,f,.5*tight)
        stats[0]+=total
        stats[1]+=skip
        stats[2]+=tight
        stats[3]+=2*fee
        for pair_diff,weight,F,G in fused(spokes,J,L,R,N,M,Xcut,Ycut,active,stats):
'''+s[end:]
    edit('val+=apply0(F,G,pair_diff,op)','val+=weight*apply0(F,G,pair_diff,op)')
    edit('val-=apply0(F,G,pair_diff,iI)','val-=weight*apply0(F,G,pair_diff,iI)')
    edit('err=1.00001*(min(tight,coarse)+fee)+5e-7*m0*m1+1e-17',
         'err=1.00001*(tight+2*fee)+1.01e-6*m0*m1+3e-17')
    edit('stats=[0,0,0.,0.]','stats=[0,0,0.,0.,0,0]')
    edit('retained total / skipped / coarse cost / skipped cost',
         'retained total / skipped trailing / sector fee / skipped fee / evaluated / packets')
    compile(s,'<transposed-fused>','exec')
    return s

def meta(label):
    z=fast.meta(label)
    z['program']['fused.py']=sha(Path(__file__))
    z['kernel']=digest(source(z['frozen']))
    return z

def build(label,ranks):
    _,_,m=bind(label)
    e={'memory':kernel.memory,'Thin':b.Thin}
    exec(compile(b.local_source(),'<streamed-blocks>','exec'),e)
    dev=e['Blocks'](b.prepare(label),tuple(map(int,m['js'])))
    env=dict(guard_test=record,separate=separate,estimate=estimate,Caps=LocalCaps(dev),
             tails=fast.tails,curve=fast.curve,plan=fast.plan,fused=fused)
    exec(compile(source(m),'<transposed-fused>','exec'),env)
    return env['build'](dev,ranks)

if __name__=='__main__':
    s=adapt.fix(inspect.getsource(c.driver.main),'if i in (3,39):','if i in GIDS:')
    s=adapt.fix(s,'    group=build(label,ranks)','''    for i in ids:
        if i in GIDS:
            center,ring=choose(keys[i])
            print('grid partition',i,center,ring,flush=True)
    group=build(label,ranks)''')
    env=dict(vars(c.driver),meta=meta,build=build,source=source,GIDS=GIDS,choose=choose)
    exec(compile(s,'<transposed-worker>','exec'),env)
    env['main']()
