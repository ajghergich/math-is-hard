"""Conditional simple-polygon bills for a larger invariant state.

Validate the dimension-dependent spin decompositions and replay the original
positive-map, polygon-counting, deletion and signed energy calculations.
No branching polymers or tail of branching polymers are included here.
"""
from local_ball import *
from functools import lru_cache
import inspect,resource
from itertools import product

def angular(lc):
    import certified_cycles as c
    mf={r.split()[1]:r.split()[0] for r in (es.SRC/'SHA256SUMS').read_text().splitlines()}
    assert digest(es.SRC/'certified_cycles.py')==mf['certified_cycles.py']
    assert c.D==T.D and c.JS==T.JS and c.P==T.D**2
    sizes=tuple(sum(abs(a-b)<=k<=a+b for a,b in product(c.JS,repeat=2)) for k in range(2*max(c.JS)+1))
    assert sum((2*k+1)*n for k,n in enumerate(sizes))==T.D**2 and min(sizes)
    c.IDENTITY={k:c.Ball(np.eye(n)) for k,n in enumerate(sizes)}
    # Keep all generic arithmetic and angular factors from the fixed archive.
    # Only the old dimension assertion and the upper limit on spin change.
    for fn,a,b in [(c.spin_basis,'(13,21,9)[spin]',repr(sizes)+'[spin]'),
                   (c.reduced_blocks,'range(3)','range('+str(len(sizes))+')')]:
        t=inspect.getsource(fn)
        assert t.count(a)==1
        exec(compile(t.replace(a,b),str(es.SRC/'certified_cycles.py'),'exec'),vars(c))
    print('angular multiplicities',sizes,'sum',T.D**2,flush=True)
    return c

def memoize(cav):
    a,b=cav.site,cav.bond
    # Swap the two external indices to reuse a site or a reversed bond.
    @lru_cache(None)
    def site(i,j):
        return a(i,j) if i<j else site(j,i).T
    @lru_cache(None)
    def bond(i,j,k):
        return b(i,j,k) if j<2 else bond(k,j^2,i).T
    cav.site=site
    cav.bond=bond

def evaluate(o):
    t=monotonic()
    js=tuple(map(int,o.js))
    lc=setup(js,o.g)
    c=angular(lc)
    assert 0<o.down<1 and 0<o.up<1 and o.cut in c.EXPECTED and o.cut<o.limit<=80 and o.limit%2==0
    assert o.out is None or not o.out.exists()
    v,ref=make_local(lc,o.source,js,o.g,24)
    print('closure',v.check_canonical(),monotonic()-t,flush=True)
    K=lc.Cavity(v)
    eta,rad,U=K.solve()
    tile=K.boundary_allowance()[1]
    lo,hi=lc.scalar_interval(K.base+1.5)
    assert F(lo)<=ref<=F(hi)
    lc.summary(stage='local',tree=lc.scalar_interval(K.base+1.5),exact_reference=str(ref),
               left_residual=eta,radius=rad,leaf=K.check_leaf(),boundary=tile,elapsed=monotonic()-t)
    memoize(K)
    N,I=K.cycle(((3,2),(0,3),(1,0),(2,1)))
    lc.summary(stage='full square',ordinary=lc.scalar_interval(N),derivative=lc.scalar_interval(I),
               elapsed=monotonic()-t)
    assert N.endpoints()[0]>0 and I.endpoints()[1]<0
    raw=c.reduced_blocks(K)
    c.independent_square(K,raw)
    print('angular reconstruction passed',monotonic()-t,'peak',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
    if o.control:
        c.expect_bad=lc.expect_bad
        c.expect_bad(lambda:c.gauge(raw,broken=True),'quadratic transfer failed PSD')
        print('damaged quadratic witness rejected',flush=True)
    plans=c.gauge(raw)
    blocks=c.from_gauge(plans)
    c.independent_square(K,blocks)
    if o.out:
        pack=dict(js=o.js,g=str(o.g),state=v.state_sha256,source_sha=v.digest,tree=str(ref),boundary=tile)
        for k,(M,D,rate,margin) in enumerate(plans):
            for name,x in (('M',M),('A',lc.Ball.stack([D[t] for t in c.TRIPLES]))):
                for f in ('m','r'):pack[str(k)+name+f]=getattr(x,f)
            pack[str(k)+'rate']=str(rate);pack[str(k)+'margin']=margin
        with o.out.open('xb') as fout:np.savez_compressed(fout,**pack)
        print('blocks',digest(o.out),flush=True)
    calc(c,lc,plans,ref,tile,o,t)

def calc(c,lc,plans,ref,tile,o,t):
    blocks=c.from_gauge(plans)
    if o.control:
        lc.expect_bad(lambda:c.tail(plans,o.cut+2,6,o.down,True),'square count wrong')
        print('omitted square rejected',flush=True)
    print('begin tail',o.cut,o.limit,monotonic()-t,flush=True)
    N,D=c.tail(plans,o.cut+2,o.limit,o.down)
    q=c.short_cycles(blocks,o.cut,o.down,o.up)
    room=[o.up-q[0]-N,o.down-q[1]-N,-lc.Ball.fraction(ref)-q[2]-D]
    lc.summary(stage='unspent before all branching',down=str(o.down),up=str(o.up),
               positive=float(room[0].endpoints()[0]),negative=float(room[1].endpoints()[0]),
               energy=float(room[2].endpoints()[0]),radius=float(q[4].endpoints()[1]),
               boundary=float((q[3]+tile).endpoints()[1]),elapsed=monotonic()-t)

def main():
    p=argparse.ArgumentParser()
    p.add_argument('source',type=Path)
    p.add_argument('--js',required=True)
    p.add_argument('--g',type=F,required=True)
    p.add_argument('--cut',type=int,default=12);p.add_argument('--limit',type=int,default=54)
    p.add_argument('--down',type=F,default=F(1,125));p.add_argument('--up',type=F,default=F(3,100))
    p.add_argument('--control',action='store_true')
    p.add_argument('--out',type=Path)
    evaluate(p.parse_args())
if __name__=='__main__':main()
