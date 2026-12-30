"""Estimate the cost of replacing 80 direct rows on A12 or J15 without new contractions."""
from mix import *
from fractions import Fraction as F
from types import FunctionType
import k12_rows as geo
def preview(d,label,dest):
    src=ROOT.parent/('flex' if d==12 else 'd15')/'runs'/('d%d'%d)/label
    state=ROOT.parents[2]/'ordinary'/('portable' if d==12 else 'd%d'%d)/label
    info,O=ordinary(state,src/'ordinary-manifest.json',state/'caps44.npz')
    rec=assemble(src,info,O,['groups.jsonl'],['pairs.jsonl'],[])
    replace={r['index']:r for r in rec}
    inp=src/'checked/minimum-fit.json'
    rows=load(inp)
    meta=load(inp.parent/'minimum-meta.json')
    assert meta['state']==info['state_sha256'] and F(meta['g'])==F(info['g'])
    prices={}
    for r in rows:
        if r[0]!='GROUP':continue
        i=r[1]
        if i in replace:
            g=replace[i]
            assert g['kind']==r[2] and g['masks']==r[3:-4]
            r[-4:]=g['ordinary']+list(map(min,g['raw'],g['modified']))
        prices[i]=r[-4:-2]
    for r in rows:
        if r[0]!='PORT':continue
        i,p,j=r[1:4]
        if i in replace:
            w,=[t[3:] for t in replace[i]['ports'] if t[:2]==[p,j]]
            r[6:]=w
        _,k,ms=SCHEMA[i]
        sub=list(ms)
        sub[p]^=1<<j
        if tuple(sub) in INDEX:
            v=INDEX[tuple(sub)]
            assert SCHEMA[v][1]==k
            r[4:6]=prices[v]
    g=F(meta['g'])
    expected=sorted((d,a,b,math.ceil(3*S*(g if t<2 else 1))) for d in (2,3) for t,(a,b) in enumerate(geo.cross[d-2]))
    check=FunctionType(geo.check.__code__,dict(vars(geo),expected=expected))
    print('geometry',check(rows))
    dest.mkdir()
    for name,r in [('minimum-fit.json',rows),('minimum-meta.json',meta)]:
        path=dest/name
        with path.open('x') as f:json.dump(r,f,separators=(',',':'),allow_nan=False)
        print('wrote',path,sha(path))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('label',choices=('a12','j15'))
    args=p.parse_args()
    preview({'a12':12,'j15':15}[args.label],args.label,ROOT/('demo-'+args.label))
