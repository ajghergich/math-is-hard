"""Combine direct, partial and directed-product groups without changing source files."""
from pathlib import Path
from types import FunctionType
import argparse,json,re,sys
import recombine,inspect,mix
from mix import ROOT,HARD,ordinary,emit,parse,sha,SCHEMA
def files(path,names):
    for name in names:
        f=path/name
        print('measurement',f,sha(f))
        yield from map(parse,f.read_text().splitlines())
def partial_rows(path,meta,names):
    out={}
    sig=dict(state=meta['state_sha256'],g=meta['g'],coeff=meta['coeff_sha256'])
    for r in files(path,names):
        assert all(r[k]==v for k,v in sig.items())
        i=r['index']
        assert i in HARD and i not in out and r['name']=='ordinary_response'
        _,t,v=SCHEMA[i]
        assert t==r['kind'] and tuple(r['masks'])==v
        assert len(r['ordinary'])==2 and all(type(a)==int and a>0 for a in r['ordinary'])
        assert all(len(z)==5 and min(z[3:])>0 and all(type(a)==int for a in z[3:]) for z in r['ports'])
        out[i]=r
    return out
def merge(base,partial):
    assert base['index']==partial['index']
    base['ordinary']=list(map(min,base['ordinary'],partial['ordinary']))
    v={(p,d):z for p,d,*z in partial['ports']}
    assert len(v)==len(base['ports'])==len(partial['ports'])
    for entry in base['ports']:
        p,d,w=entry[:3]
        z=v.pop((p,d))
        assert w==z[0]
        entry[3:5]=list(map(min,entry[3:5],z[1:]))
    assert not v
    return base
def combine(path,metadata,O,measured,pairs,partial):
    q=partial_rows(path,metadata,partial)
    used=set()
    def replacement():
        inner=recombine.generalized()
        def step(i,*args):
            r=inner(i,*args)
            if i not in q:return r
            assert i not in used
            used.add(i)
            return merge(r,q[i])
        return step
    # Derive each composite group after all strictly smaller groups.
    f=recombine.assemble_all
    bound=FunctionType(f.__code__,dict(f.__globals__,generalized=replacement))
    rows=bound(path,metadata,O,measured,pairs)
    print('ordinary and response overlays',sorted(used))
    print('full measurements supersede partial',sorted(set(q)-used))
    return rows
def args():
    p=argparse.ArgumentParser()
    p.add_argument('label')
    p.add_argument('--caps',default='caps44.npz')
    p.add_argument('--measured',nargs='+',default=['controls.jsonl','light.jsonl'])
    p.add_argument('--partial',nargs='*',default=['or.jsonl'])
    p.add_argument('--pairs',nargs='+',default=['low.jsonl','high.jsonl'])
    p.add_argument('--out',default='patch.jsonl')
    x=p.parse_args()
    assert all(re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*',v) for v in (x.label,x.caps,x.out,*x.measured,*x.partial,*x.pairs))
    return x
if __name__=='__main__':
    x=args()
    path=ROOT/'runs/d20'/x.label
    gauge=ROOT.parents[2]/'ordinary/d20'/x.label
    meta,O=ordinary(gauge,path/'ordinary-manifest.json',gauge/x.caps)
    assert meta['js']=='01110210'
    rows=combine(path,meta,O,x.measured,x.pairs,x.partial)
    emit(path/x.out,rows)
