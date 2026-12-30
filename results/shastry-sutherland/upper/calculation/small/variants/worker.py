"""Measure raw graph intervals. Apply deletion weights in read.py only."""
import argparse
import json
import math
from fractions import Fraction as F
from pathlib import Path
import resource
import sys
from time import monotonic
from chart import ALPHA,JS,R,bind,code,fixtures,fixed_ids,graph,label_args,meta,sha

START=monotonic()

def emit(event,**values):
    print(json.dumps(dict(event=event,seconds=round(monotonic()-START,4),
        peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,**values),
        allow_nan=False,separators=(',',':')),flush=True)

def model(root,ch,m,ranks):
    sys.path.insert(0,str(R/'lead'))
    import exact_state as t
    assert sha(Path(t.__file__))=='e3b4b0c72fbbbcd1292bce0fd2022e8dc2723289ede5255a65a4685c5559729b'
    assert sha(t.SRC/'SHA256SUMS')=='671d4ee164a8329eadb7619f29e602b35a984ed3e481ea8fee966050e92c3cf9'
    t.check_inputs()
    src=root/'input.npy'
    Z,s,norm,h0,_,source=t.raw(src,JS,ch)
    sid=t.log_context.state_id(Z,s,ALPHA)
    assert Z.shape==(16,12,12,12,12) and t.T.BITS==59
    assert source==m['input_sha256'] and sid==m['state_sha256']
    g=F(m['g'])
    assert 'onsite_exact' in ch or 'H0' in ch
    for key,target in [('norm',norm),('H0',h0),('onsite_exact',ALPHA*g*h0),('tau',1-ALPHA*norm)]:
        if key in ch:assert F(ch[key])==target
    margins,(d,r),_,_=t.gram(Z,JS,norm,ALPHA,s,False)
    assert min(margins)>0
    env={}
    exec(compile(code(m),'<direct-variant>','exec'),env)
    assert env['g']==g and env['A']==ALPHA and env['c']==ALPHA/2**118
    tau,h,links=env['bind'](Z,s)
    assert tau==1-ALPHA*norm and h==ALPHA*g*h0 and links[2]+links[3]==d+g*r
    if 'tree_plus_three_halves' in ch:assert h+d+g*r+F(3,2)==F(ch['tree_plus_three_halves'])
    emit('state',source=source,state=sid,g=str(g),spin='011100',tree=str(h+d+g*r),repair=str(tau))
    return env['build'](ranks)

def measure(group,key,strict):
    n,k,m,w=graph.make(key,strict)
    method,z=group(w,m)
    assert method in ('binary','grid') and len(z)==4
    assert all(math.isfinite(x) for x in z) and min(z[1],z[3])>=0
    return dict(n=n,k=k,key=graph.digest(key),method=method,dyadic=[float(x).hex() for x in z])

def main():
    p=argparse.ArgumentParser(description=__doc__)
    label_args(p)
    choose=p.add_mutually_exclusive_group()
    choose.add_argument('--ids',nargs='+',type=int)
    choose.add_argument('--ids-file',type=Path)
    choose.add_argument('--pilot',action='store_true')
    p.add_argument('--ranks',nargs=3,type=int)
    p.add_argument('--census',action='store_true')
    p.add_argument('--show',action='store_true')
    o=p.parse_args()
    root,ch,m=bind(o.label,o.manifest)
    if o.show:
        print(code(m))
        return
    ranks=o.ranks
    assert not ranks or all(1<=a<=18 for a in ranks)
    ids=o.ids or (list(map(int,o.ids_file.read_text().split())) if o.ids_file is not None
                  else [0,3,14,39] if o.pilot else fixed_ids())
    assert ids and len(set(ids))==len(ids) and min(ids)>=0 and max(ids)<513
    ids=sorted(ids)
    keys=graph.keys()
    if o.census:assert graph.census()==(513,graph.KEYID)
    emit('request',meta=meta(o.label,o.manifest),ranks=ranks,ids=ids,census=o.census)
    group=model(root,ch,m,ranks)
    for name,key in fixtures():
        z=measure(group,key,False)
        assert z['method']=='binary'
        emit('fixture',name=name,**z)
    rows=[]
    for i in ids:
        z=measure(group,keys[i],True)
        rows.append([i,z['n'],z['k'],z['key'],z['method'],z['dyadic']])
        emit('graph',i=i,**z)
    emit('result',count=len(rows),mask=hex(sum(1<<i for i in ids)),digest=graph.digest(rows))

if __name__=='__main__':main()
