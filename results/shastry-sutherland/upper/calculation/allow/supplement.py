"""Reprice every remaining rank-two family on a frozen 01110 state.

Run one candidate at a time. No stored LP3 cap or activity is used.
"""
from check import BASE,CASE,HERE,load,dump,digest,readback,F,report
import sys, json, argparse, math, gc
from itertools import combinations
from pathlib import Path
from contextlib import redirect_stdout
import inspect, textwrap
from functools import lru_cache
from joint import emitters, compare, fuse_closures
import numpy as np

TWO=CASE/'group6785/two'
THETA=CASE/'test6785/theta'
def q(x):
    return F.from_float(float(x))

def row_caps(cp,table,b):
    # Compute rational ceilings from interval rows. Check all inequalities.
    u,d,h=table
    o=[[q(v) for v in cp.row_sum(x)] for x in u]
    y=[[q(v) for v in cp.row_sum(x)] for x in d]
    z=list(map(q,cp.row_sum(h)))
    def up(v):
        return F(math.ceil(v*10000),10000)
    lam=tuple(F(math.ceil(float(o[6][i])**(1/6)*10000)+1,10000) for i in range(3))
    p=tuple(up(max(o[t][i]/lam[i]**t for t in range(7))) for i in range(3))
    m=tuple(up(max(y[t][i]/t/lam[i]**t for t in range(1,7))) for i in range(3))
    e=tuple(map(up,z))
    def validate(r):
        for i in range(3):
            assert 0<r[i]*b<1
            assert o[6][i]<=r[i]**6
            assert z[i]<=e[i]
            for t in range(7):
                assert o[t][i]<=p[i]*r[i]**t
                if t:
                    assert y[t][i]<=m[i]*t*r[i]**t
    validate(lam)
    try:
        validate(tuple(z/2 for z in lam))
    except AssertionError:
        print('understated rate rejected')
    else:
        raise AssertionError('understated rate escaped')
    for block in (o,y,[z]):
        print('path rows',[[float(v) for v in r] for r in block])
    print('lambda prefix mark cross',lam,p,m,e)
    return lam,p,m,e

def patch(mod,fn,old,new):
    f=getattr(mod,fn)
    src=f.patch_source if hasattr(f,'patch_source') else inspect.getsource(f)
    assert src.count(old)==1
    updated=src.replace(old,new)
    exec(updated,mod.__dict__)
    getattr(mod,fn).patch_source=updated

def main():
    p=argparse.ArgumentParser()
    p.add_argument('folder',type=Path)
    p.add_argument('tag')
    p.add_argument('--compact',type=int,choices=(0,4,6,8),default=4)
    p.add_argument('--direct-lobe',type=int,choices=(6,8),default=8)
    p.add_argument('--slow',action='store_true')
    args=p.parse_args()
    assert sys.flags.optimize==0
    dep=HERE/'upstream.sha256'
    assert digest(dep)=='fc391f721672cfeb2f028bc7ed1b80cf34f65b4baf63f7087b079e44350c619d'
    for line in dep.read_text().splitlines():
        val,name=line.split()
        assert digest(HERE/name)==val
    d=args.folder.resolve()
    assert HERE in d.parents and args.tag.isalnum()
    dest=d/args.tag
    dest.mkdir()
    rec=json.loads((d/'state.json').read_text())
    base=json.loads((d/'allowance.json').read_text())
    src=d/'input.npy'
    for key in ('source_sha256','state_sha256','a','g'):
        assert rec[key]==base[key]
    assert digest(src)==rec['source_sha256'] and rec['down']==base['q_down'] and rec['up']==base['q_up']
    g=F(rec['g'])
    b=1/(1-F(rec['down']))
    ex,gram,lc,ctx,br,cy,bi,al=load(g)
    ex.LP3_HASH,ex.LP3_STATE=rec['source_sha256'],d/'state.json'
    import local_bounds
    assert Path(local_bounds.__file__).resolve()==BASE/'local_bounds.py'
    assert local_bounds.G==g
    sys.path.insert(0,str(TWO))
    import common as c,certify_paths as cp,certify_sparse as cs
    c.SOURCE,c.DIGEST,c.STATE,c.A=src,ex.LP3_HASH,rec['state_sha256'],b
    import geometry
    assert Path(c.__file__).parent==TWO and Path(geometry.__file__).parent==THETA
    al.SOURCE,al.COUPLING,al.DOWN,al.UP=c.DIGEST,str(g),F(rec['down']),F(rec['up'])
    records={k:readback(d/(k+'.log')) for k in al.FILES}
    assert al.assemble(records)=={k:v for k,v in base.items() if k not in ('component_costs','unpaid')}
    C=c.pin_model()
    assert C.V.a==F(rec['a']) and C.V.h==F(rec['onsite_exact'])
    assert c.G==g and Path(cp.__file__).parent==THETA and Path(cs.__file__).parent==THETA
    report('configuration',c.STATE,g,b)
    table=cp.build(src,c.DIGEST)
    # Validate every path cap before importing consumers by value.
    c.LAMBDA,c.COEFF,c.MARK,c.CROSS=row_caps(cp,table,b)
    c.read_paths=lambda:table
    c.pin_model=lambda:C
    import bowties as bow, dumbbells as dumb, theta_generic as gen, theta_matched as match
    import theta_compact as compact, theta_group as group, lobe_tail as lobe, frobenius as frob
    for mod in (bow,dumb,gen,match,compact,group,lobe,frob):
        assert Path(mod.__file__).parent==TWO
        assert getattr(mod,'A',b)==b
        assert getattr(mod,'LAMBDA',c.LAMBDA)==c.LAMBDA
        assert getattr(mod,'G',g)==g
        assert getattr(mod,'STATE',c.STATE)==c.STATE
    # More conservative candidates may use larger local bounds. The code
    # accepts them only after fresh verification on this exact state.
    R=cs.Primitive.__new__(cs.Primitive)
    R.C,R.V,R.zsq,R.F=C,C.V,{},local_bounds.FrobeniusChecker(C.V,C)
    raw=textwrap.dedent(inspect.getsource(cs.Primitive.checked))
    pos=raw.index('    for m,cap in zip((M,H,W),BADGE):')
    exec(raw[:pos]+'    return tuple(map(to_q,(M,H,W)))',cs.__dict__)
    bow.JUNCTION=cs.checked(R)
    assert all(x>0 for x in bow.JUNCTION)
    print('computed junction caps',bow.JUNCTION)
    patch(bow,'long_long','M,H,W = (F(19,20), F(5,4), F(6,5))','M,H,W = JUNCTION')
    report('local and path caps passed')
    paths=c.ExactPaths(C,True,26)
    notes={}
    def add(k,w,e):
        assert w>=0 and e>=0
        notes[k]=dict(ordinary=str(w),marked=str(e))
        report(k,'millionths',float(10**6*w),float(10**6*e))
        dump(dest/(k+'.json'),notes[k])
    def checkpoint(name):
        assert len(notes)==11 and set(notes)=={'bowtie10','bowtie12','bowtieShort4',
             'bowtieShort6','bowtieShort8','bowtieLong','dumbbell',
             'thetaGeneric','theta4','theta6','theta8'}
        paid=[sum(F(v[label]) for v in notes.values()) for label in ('ordinary','marked')]
        room={}
        for k in ('positive_rooted','negative_rooted','energy_per_cell'):
            room[k]=F(base[k]['rational'])-paid[int(k=='energy_per_cell')]
        report(name,'room for ranks >=3 before boundary',*[float(x*10**6) for x in room.values()])
        dump(dest/(name+'.json'),dict(state_sha256=c.STATE,g=str(g),b=str(b),
             components=notes,ordinary_both=str(paid[0]),marked=str(paid[1]),
             remaining={k:str(x) for k,x in room.items()},boundary=base['boundary_coefficient']))
    if not args.slow:
        original=lobe.linear_caps
        emissions=emitters(ex,c,gen,cp,lobe,patch)
        cache=fuse_closures(c,bow,dumb,paths)
    # Save each completed port table, and require our own marker on input.
    files=[]
    for legs in combinations(range(4),3):
        result=dest/('junction'+''.join(map(str,legs))+'.log')
        with result.open('x') as f,redirect_stdout(f):
            gen.local(tuple(legs))
            print('Completed junction',c.STATE,str(g))
        files.append(result)
        gc.collect()
        report('junction',legs)
    patch(gen,'assign',"txt[-1].startswith('Light exit 0,')","txt[-1]=="+repr('Completed junction '+c.STATE+' '+str(g)))
    caps=gen.assign(files)
    if not args.slow:
        report('captured port caps',len(emissions))
        assert len(emissions)==144
        compare(original,lobe,C,paths,frob.Triples(C,cache_size=8))
        gc.collect()
    # Price the bowties with both loops >=10 by the just-validated junction bounds.
    for size in (10,12):
        num,alln,w,e=bow.explicit_bowties(C,paths,size,0,None)
        assert num==alln=={10:8,12:40}[size]
        add('bowtie'+str(size),w,e)
    for n in (4,6,8):
        num,alln,w,e=bow.sum_short(C,paths,n,26,14)
        assert num==alln=={4:4,6:8,8:32}[n]
        add('bowtieShort'+str(n),w,e)
    add('bowtieLong',*bow.long_long(paths,10,26))
    # Every lobe is oriented from its smaller port. Count both bridge orientations.
    R=None
    gc.collect()
    bow.fused_control(C,paths)
    bridge=dumb.rows(C)
    dumb.controls(C,paths)
    square=None
    others=[[F(0)]*5 for j in range(4)]
    for n in range(4,args.direct_lobe+1,2):
        count,total,rows=dumb.explicit(C,paths,n,0,None)
        assert count==total==len(c.rooted_polygons(n))
        if n==4:
            square=rows
        else:
            others=[dumb.plus(x,y) for x,y in zip(others,rows)]
        report('dumbbells exact lobe',n,count)
    if not args.slow:
        report('shared closure cache',cache.cache_info())
        cache.cache_clear()
        paths.raw.cache_clear()
    T=frob.Triples(C,cache_size=8)
    for legs in combinations(range(4),3):
        for j in legs:
            u,z=[x for x in legs if x!=j]
            price=lobe.one(C,paths,T,j,u,z,args.direct_lobe+2,26,bridge)
            others[j]=dumb.plus(others[j],price)
        report('lobe emission',legs)
    add('dumbbell',*dumb.account(square,others,bridge))
    T.clear()
    del T
    gc.collect()
    residual=gen.generic(*caps,8,10,34,22)
    add('thetaGeneric',sum(residual[::2]),sum(residual[1::2]))
    prim=match.Primitive(paths,caps)
    def price(n,calc):
        configs=tuple(group.configurations(n))
        assert len(configs)=={4:24,6:82,8:480}[n]
        w=e=F(0)
        count=0
        for i,item in enumerate(configs):
            ow,oe,j=calc(item)
            w+=ow
            e+=oe
            count+=j
            if i%24==23:
                report('theta configs',n,i+1,len(configs))
        assert count=={4:512,6:308,8:76}[n]
        return w,e
    for n in (4,6,8):
        add('theta'+str(n),*price(n,lambda item:match.prices(prim,item,10,26,14)))
    checkpoint('conservative')
    if args.compact:
        fused=compact.Compact(C,paths)
        fused.pack=lru_cache(maxsize=160)(fused.pack_cached)
        fused.T=frob.Triples(C,cache_size=16)
        for n in (4,6,8):
            if n>args.compact:
                break
            w,e=price(n,lambda item:compact.charge(fused,item,10,26,14))
            label='theta'+str(n)
            notes[label]={'ordinary':str(w),'marked':str(e)}
            report('compact',n,'millionths',float(w*10**6),float(e*10**6))
            checkpoint('compact'+str(n))
    checkpoint('higher')
if __name__=='__main__':
    main()
