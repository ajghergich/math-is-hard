"""Freeze and recheck a 12-dimensional spin-011100 chart and reciprocal gauge."""
import argparse
import json
import re
import sys
from fractions import Fraction as Q
from pathlib import Path

import numpy as np

HERE=Path(__file__).resolve().parent
O=HERE.parent
R=O.parent
sys.path.insert(0,str(O))
import gauge as g

def sources():
    for file,expected in (
        ('gauge.py','8c254491ba93d7d4aa3ae61bea63b21c5e52eaf082980e5d0b06c9d0eda5186a'),
        ('checker.py','624d8090f4053a9bd4148b1fb42cfd151567a0856563247bb7b11e0473fe7c4e'),
        ('dense34.py','d3d69596cfa2e08226e3aeaa64efe46d9ac53f5083c16d6654c86427e709158a')):
        assert g.sha(O/file)==expected
    sys.path.insert(0,str(R/'lead'))
    import exact_state as t
    assert g.sha(Path(t.__file__))=='e3b4b0c72fbbbcd1292bce0fd2022e8dc2723289ede5255a65a4685c5559729b'
    assert g.sha(t.SRC/'SHA256SUMS')=='671d4ee164a8329eadb7619f29e602b35a984ed3e481ea8fee966050e92c3cf9'
    t.check_inputs()
    assert g.JS==(0,1,1,1,0,0) and g.D==12 and g.q==144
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
    assert len(record['s'])==12 and all(type(x)==str for x in record['s'])
    assert Q(record['a'])==g.ALPHA and 0<Q(record['g'])==coupling<1
    assert record.get('js','011100')=='011100' and record.get('bits',59)==59
    assert record['source_sha256']==g.sha(path)
    src=np.load(path,allow_pickle=False)
    assert src.dtype==np.float64 and src.shape==(10697,) and np.isfinite(src).all()
    Z,s,ss,h0,_,sha=t.raw(path,g.JS,record)
    assert Z.shape==(16,12,12,12,12) and Z.dtype==np.int64
    assert sha==record['source_sha256'] and t.log_context.state_id(Z,s,g.ALPHA)==record['state_sha256']
    if 'onsite_exact' in record:assert Q(record['onsite_exact'])==g.ALPHA*coupling*h0
    if 'H0' in record:assert Q(record['H0'])==h0
    if 'norm' in record:assert Q(record['norm'])==ss
    _,_,_,rs=t.gram(Z,g.JS,ss,g.ALPHA,s,False)
    tau=1-g.ALPHA*ss
    assert 0<tau<Q(1,10**7)
    if 'tau' in record:assert Q(record['tau'])==tau
    dist=max(sum((a[i][j]/tau-int(i==j)*s[i]**2)**2/(s[i]*s[j])
                 for i in range(12) for j in range(12)) for a in rs)
    assert dist<Q(1,10**6)
    s=np.array(s,float)
    assert all(g.norm(g.openket(Z,s,m))<4.0 for m in g.MASKS)
    g.note('checked state',record['state_sha256'],'coupling',coupling,'tau',float(tau),'repair distance squared',float(dist))
    return Z,s
def coeff(path):
    with np.load(path,allow_pickle=False) as z:
        assert sorted(z.files)==['c0','c1','c2']
        return [z['c%d'%j] for j in range(3)]
def proposal(a):
    if a.coeff:return coeff(a.coeff)
    W=np.load(a.gauge,allow_pickle=False) if a.gauge else np.broadcast_to(np.eye(144),(4,144,144))
    assert W.shape==(4,144,144) and W.dtype==np.float64 and np.isfinite(W).all()
    return g.make_coeff(W)
def manifest(root):
    record=read(root/'state.json')
    return dict(js='011100',input_sha256=g.sha(root/'input.npy'),chart_sha256=g.sha(root/'state.json'),
                state_sha256=record['state_sha256'],g=str(Q(record['g'])),gauge_sha256=g.sha(root/'W.npy'),
                coeff_sha256=g.sha(root/'coeff.npz'))
def load(root):
    m=manifest(root)
    assert read(root/'manifest.json')==m
    Z,s=check_chart(root/'input.npy',read(root/'state.json'),Q(m['g']))
    W=g.checked(coeff(root/'coeff.npz'))
    mid=np.load(root/'W.npy',allow_pickle=False)
    assert mid.dtype==np.float64 and mid.shape==W.shape and g.norm(mid-W)<1.e-13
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
    W=g.checked(C)
    V=g.low(Z,s,W)
    assert max(map(g.norm,V.values()))<1.2
    for i,w in enumerate(W):g.note('gauge max singular estimate',i,np.linalg.svd(w,compute_uv=False)[0])
    for i,u in enumerate(g.lowcaps(V)):g.note('site estimates',i,u[list(g.MASKS[:-1])])
    root.mkdir()
    for key,path in [('input.npy',a.input),('state.json',a.chart)]:
        with (root/key).open('xb') as f:f.write(path.read_bytes())
        assert g.sha(root/key)==g.sha(path)
    with (root/'W.npy').open('xb') as f:np.save(f,W)
    with (root/'coeff.npz').open('xb') as f:np.savez(f,c0=C[0],c1=C[1],c2=C[2])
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
