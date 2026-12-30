"""Freeze and recheck a 20-dimensional spin-01110210 chart and reciprocal gauge."""
import argparse
import json
import re
import sys
from fractions import Fraction as Q
from pathlib import Path

import numpy as np

HERE=Path(__file__).resolve().parent
R=HERE.parents[1]
import gauge20 as g
import exact20

def sources():
    sys.path.insert(0,str(R/'lead'))
    import exact_state as t
    assert g.sha(Path(t.__file__))=='e3b4b0c72fbbbcd1292bce0fd2022e8dc2723289ede5255a65a4685c5559729b'
    assert g.sha(t.SRC/'SHA256SUMS')=='671d4ee164a8329eadb7619f29e602b35a984ed3e481ea8fee966050e92c3cf9'
    t.check_inputs()
    assert g.JS==(0,1,1,1,0,2,1,0) and g.D==20 and g.q==400
    assert t.T.BITS==59
    return t
def read(path):
    def unique(rows):
        v=dict(rows)
        assert len(v)==len(rows)
        return v
    return json.loads(path.read_text(),object_pairs_hook=unique)
def folder(tag):
    assert re.fullmatch('[A-Za-z0-9][A-Za-z0-9_-]*',tag)
    return HERE/tag
def check_chart(path,record,coupling):
    t=sources()
    assert set(record)>={'s','a','source_sha256','state_sha256','g'}
    assert len(record['s'])==20 and all(type(x)==str for x in record['s'])
    assert Q(record['a'])==g.ALPHA and 0<Q(record['g'])==coupling<1
    assert record.get('js','01110210')=='01110210' and record.get('bits',59)==59
    assert record['source_sha256']==g.sha(path)
    src=np.load(path,allow_pickle=False)
    assert src.dtype==np.float64 and src.shape==(46679,) and np.isfinite(src).all()
    Z,s,ss,h0,_,sha=t.raw(path,g.JS,record)
    assert Z.shape==(16,20,20,20,20) and Z.dtype==np.int64
    assert sha==record['source_sha256'] and t.log_context.state_id(Z,s,g.ALPHA)==record['state_sha256']
    if 'onsite_exact' in record:assert Q(record['onsite_exact'])==g.ALPHA*coupling*h0
    if 'H0' in record:assert Q(record['H0'])==h0
    if 'norm' in record:assert Q(record['norm'])==ss
    assert min(s)>Q(1,10**5)
    _,_,_,rs=t.gram(Z,g.JS,ss,g.ALPHA,s,False)
    tau=1-g.ALPHA*ss
    assert 0<tau<Q(1,10**7)
    if 'tau' in record:assert Q(record['tau'])==tau
    dist=max(sum((a[i][j]/tau-int(i==j)*s[i]**2)**2/(s[i]*s[j])
                 for i in range(20) for j in range(20)) for a in rs)
    assert dist<Q(1,10**6)
    s=np.array(s,float)
    assert all(g.norm(g.openket(Z,s,m))<6.0 for m in g.MASKS)
    g.note('checked state',record['state_sha256'],'coupling',coupling,'tau',float(tau),'repair distance squared',float(dist))
    return Z,s
def coeff(path):
    with np.load(path,allow_pickle=False) as z:
        assert sorted(z.files)==['c0','c1','c2','c3','c4']
        return [z['c%d'%j] for j in range(5)]
def proposal(a):
    if a.coeff:return coeff(a.coeff)
    W=np.load(a.gauge,allow_pickle=False) if a.gauge else np.broadcast_to(np.eye(400),(4,400,400))
    assert W.shape==(4,400,400) and W.dtype==np.float64 and np.isfinite(W).all()
    return g.make_coeff(W)
def manifest(root):
    record=read(root/'state.json')
    return dict(js='01110210',input_sha256=g.sha(root/'input.npy'),chart_sha256=g.sha(root/'state.json'),
                state_sha256=record['state_sha256'],g=str(Q(record['g'])),gauge_sha256=g.sha(root/'W.npy'),
                coeff_sha256=g.sha(root/'coeff.npz'))
def load(root):
    m=manifest(root)
    assert read(root/'manifest.json')==m
    Z,s=check_chart(root/'input.npy',read(root/'state.json'),Q(m['g']))
    C=coeff(root/'coeff.npz')
    W=g.checked(C)
    mid=np.load(root/'W.npy',allow_pickle=False)
    assert mid.dtype==np.float64 and mid.shape==W.shape and g.norm(mid-W)<1.e-13
    exact20.verify(g.space(),C,mid)
    g.note('checked gauge',m['coeff_sha256'],m['gauge_sha256'])
    return Z,s,W,m
def freeze(a):
    root=folder(a.label)
    assert not root.exists()
    rec=read(a.chart)
    Z,s=check_chart(a.input,rec,a.g)
    bad=dict(rec,g=str(a.g+Q(1,10000)))
    try:check_chart(a.input,bad,a.g)
    except AssertionError:pass
    else:raise AssertionError('accepted changed coupling')
    C=proposal(a)
    for j,x in enumerate(C):
        v=np.linalg.svd(x,compute_uv=False)
        g.note('trial spin',j,'maximum',v.max(),'inverse maximum',1./v.min())
    W=g.checked(C)
    exact20.verify(g.space(),C,W)
    g.note("max K norm",max(g.norm(g.openket(Z,s,j)) for j in g.MASKS))
    for i,w in enumerate(W):g.note('gauge max singular estimate',i,np.linalg.svd(w,compute_uv=False)[0])
    root.mkdir()
    for key,path in [('input.npy',a.input),('state.json',a.chart)]:
        with (root/key).open('xb') as f:f.write(path.read_bytes())
        assert g.sha(root/key)==g.sha(path)
    with (root/'W.npy').open('xb') as f:np.save(f,W)
    with (root/'coeff.npz').open('xb') as f:np.savez(f,c0=C[0],c1=C[1],c2=C[2],c3=C[3],c4=C[4])
    m=manifest(root)
    with (root/'manifest.json').open('x') as f:print(json.dumps(m,indent=2),file=f)
    assert load(root)[-1]==m
    g.note('PASS rejected wrong coupling, froze',json.dumps(m,sort_keys=True))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('label')
    p.add_argument('--input',type=Path,required=True)
    p.add_argument('--chart',type=Path,required=True)
    p.add_argument('--g',type=Q,required=True)
    group=p.add_mutually_exclusive_group(required=True)
    group.add_argument('--coeff',type=Path)
    group.add_argument('--gauge',type=Path)
    group.add_argument('--identity',action='store_true')
    freeze(p.parse_args())
