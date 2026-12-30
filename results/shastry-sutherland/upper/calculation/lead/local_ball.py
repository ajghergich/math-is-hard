"""Enclose the ordinary and centered square for a larger repaired tensor.

Use the archived binary64 arithmetic assumptions. This is one signed
component. Neither the ratio for removing its four cells nor any other
component is included in the raw square increment.
"""
import exact_state as es
from exact_state import T,log_context,check_inputs,F,Path,np,digest,json,comb,sys,argparse,monotonic
from itertools import combinations

def setup(js,g):
    check_inputs()
    mf={r.split()[1]:r.split()[0] for r in (es.SRC/'SHA256SUMS').read_text().splitlines()}
    for name in ('local_checker.py','ball.py'):assert digest(es.SRC/name)==mf[name]
    T.JS=js
    T.SIZES=tuple(2*j+1 for j in js)
    T.STARTS=tuple(np.cumsum([0]+list(T.SIZES[:-1])).tolist())
    T.D=sum(T.SIZES)
    T.BINS=np.array([comb(2*j,k) for j in js for k in range(2*j+1)])
    T.SHAPE=(16,)+(T.D,)*4
    log_context.G=T.G=g
    T.check_geometry()
    import local_checker as lc
    assert lc.D==T.D and lc.G==g and lc.P==T.D**2
    assert all(len(list(lc.link_entries(e)))==3 for e in range(4))
    for e in range(4):
        assert [c for i,j,c in lc.link_entries(e)]==[3*g,3*g,3]
    return lc

def make_local(lc,source,js,g,bits):
    Z,s,norm,h0,rounding,sha=es.raw(source,js)
    a=1-F(1,1<<bits)
    margins,(D,S),edges,Rs=es.gram(Z,js,norm,a,s,False)
    tau=1-a*norm
    assert tau>0 and min(margins)>0
    ref=D+g*(S+a*h0)+F(3,2)
    v=lc.Local.__new__(lc.Local)
    v.a=a
    v.s=s
    v.digest=sha
    v.state_sha256=log_context.state_id(Z,s,a)
    v.raw_norm=norm
    v.raw_internal=h0
    v.h=g*a*h0
    v.tau=tau
    Ball=lc.Ball
    v.edge=lc.diagonals(Ball.fractions(s)).reshape(-1)
    v.ee=lc.outer(v.edge,v.edge)
    v.Q=Ball(np.eye(lc.P))-v.ee
    v.gauge=Ball.fractions(s).sqrt().reciprocal()
    v.w=lc.outer(v.gauge,v.gauge).reshape(-1)
    v.ket=Ball.dyadics(Z,T.BITS)
    w=Ball(T.BINS).sqrt()
    for i in range(4):
        v.ket=v.ket*w.reshape((1,)*(i+1)+(T.D,)+(1,)*(3-i))
    v.rb=lc.diagonals(Ball.fractions([x*x for x in s]))
    v.residuals=[Ball.fractions([x/tau for row in R for x in row]).reshape(T.D,T.D) for R in Rs]
    v.cache={}
    v.gauged={}
    # Store each unordered pair once. Reversing the leg order is just the
    # transpose on double indices. No field is present when using this rule.
    val=v.value
    def value(legs=(),operator=None,fields=None):
        if len(legs)==2 and legs[0]>legs[1] and not fields:
            return val(legs[::-1],operator).T
        return val(legs,operator,fields)
    v.value=value
    lc.summary(stage='source',source=sha,identifier=v.state_sha256,js=js,a=str(a),g=str(g),
               d=T.D,tau=float(tau),margins=list(map(float,margins)),tree=float(ref))
    return v,ref

def run(o):
    tic=monotonic()
    js=tuple(map(int,o.js))
    lc=setup(js,o.g)
    v,ref=make_local(lc,o.source,js,o.g,o.bits)
    log_context.context('local-large',v,raw_square=True)
    meas=lc.scalar_interval
    canonical=v.check_canonical()
    print('closures',canonical,'elapsed',monotonic()-tic,flush=True)
    cav=lc.Cavity(v)
    lo,hi=meas(cav.base+1.5)
    assert F(lo)<=ref<=F(hi)
    print('tree interval matches exact arithmetic',lo,hi,'elapsed',monotonic()-tic,flush=True)
    eta,rad,U=cav.solve()
    b,bound=cav.boundary_allowance()
    leaf=cav.check_leaf()
    lc.summary(stage='response',eta=eta,radius=rad,frob=U,boundary=bound,leaf=leaf,elapsed=monotonic()-tic)
    w,m=cav.cycle(((3,2),(0,3),(1,0),(2,1)))
    ww,mm=meas(w),meas(m)
    assert 0<ww[0]<=ww[1]<.05 and -1<mm[0]<=mm[1]<0
    raw=meas(lc.Ball.fraction(ref)+m)
    single=meas(lc.Ball.fraction(ref)+m/(1+w))
    lc.summary(stage='isolated',ordinary=ww,derivative=mm,tree_plus_raw=raw,
               tree_plus_one_normalized_square=single,elapsed=monotonic()-tic)
    if o.control:
        other=[json.loads(s) for s in o.control.read_text().splitlines() if s.startswith('{')]
        assert any(x.get('state_sha256')==v.state_sha256 and F(x['coupling'])==o.g for x in other)
        def overlap(a,b):return a[0]<=b[1] and b[0]<=a[1]
        row=next(x for x in other if x.get('stage')=='validated projected square')
        assert overlap(row['ordinary'],ww) and overlap(row['derivative'],mm)
        assert not overlap(row['ordinary'],mm)
        lc.expect_bad(lambda:cav.solve(broken=True),'not a contraction')
        lc.expect_bad(lambda:cav.check_leaf(broken=True),'leaf identity failed')
        print('old square overlaps, changed signs and broken inverse rejected',flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('source',type=Path)
    p.add_argument('--js',required=True)
    p.add_argument('--g',type=F,required=True)
    p.add_argument('--bits',type=int,default=24)
    p.add_argument('--control',type=Path)
    run(p.parse_args())
