"""Direct conditional bounds for K12. Write worker output to a fresh log."""
import argparse
from fractions import Fraction as F
import hashlib
import json
import math
from pathlib import Path
import resource
import sys
from time import monotonic

import adapt
import graph

if not __debug__:raise RuntimeError('Enable assertions')
HERE=Path(__file__).resolve().parent
BASE=HERE.parent
CHART=BASE/'allow/first-k12'
SOURCE='a9dff0c7210e1b044686d2364b6091904f40e0198b8db43d7cc9b2d0f2458f5e'
STATE='991eca0684aed0988361145425dbf69f6a9afae6f5f729f17a77a6bfc1bd35c4'
ALPHA=F(16777215,16777216)
G=F(13563,20000)
B=F(625,624)
C=F(5000,5033)
JS=(0,1,1,1,0,0)
START=monotonic()

def emit(event,**values):
    print(json.dumps(dict(event=event,seconds=round(monotonic()-START,4),
        peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,**values),
        allow_nan=False,separators=(',',':')),flush=True)

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def model():
    sys.path.insert(0,str(BASE/'lead'))
    import exact_state as t
    assert sha(Path(t.__file__))=='e3b4b0c72fbbbcd1292bce0fd2022e8dc2723289ede5255a65a4685c5559729b'
    assert sha(t.SRC/'SHA256SUMS')=='671d4ee164a8329eadb7619f29e602b35a984ed3e481ea8fee966050e92c3cf9'
    t.check_inputs()
    assert sha(CHART/'input.npy')==SOURCE
    assert sha(CHART/'state.json')=='8af94aa2af10a7a3816789c99dd09c9b797436d8f60a2e3c585c355108f2ae01'
    chart=json.loads((CHART/'state.json').read_text())
    assert F(chart['a'])==ALPHA and F(chart['g'])==G
    assert F(chart['down'])==1-1/B and F(chart['up'])==1/C-1
    Z,s,norm,h0,_,src=t.raw(CHART/'input.npy',JS,chart)
    assert src==SOURCE and t.log_context.state_id(Z,s,ALPHA)==STATE==chart['state_sha256']
    assert Z.shape==(16,12,12,12,12) and t.T.BITS==59
    assert ALPHA*G*h0==F(chart['onsite_exact'])
    margins,(d,r),_,_=t.gram(Z,JS,norm,ALPHA,s,False)
    assert min(margins)>0
    env=adapt.module()
    assert env['g']==G and env['A']==ALPHA and env['c']==ALPHA/2**118
    tau,h,links=env['bind'](Z,s)
    assert tau==1-ALPHA*norm and h==ALPHA*G*h0 and links[2]+links[3]==d+G*r
    emit('state',source=src,state=STATE,g=str(G),b=str(B),inverse_upper=str(C),
         spin='011100',tree=str(h+d+G*r),repair=str(tau))
    return env

def amount(n,values):
    x,r,t,h=map(F,values)
    assert min(r,h)>=0 and 4<=n<=11
    return (n*B**(n-1)*max(x+r,0),n*B**(n-1)*max(r-x,0),
            max((t+h)*B**n,(t+h)*C**n),B**n*(abs(t)+h),B**n*h)

def reference(name,stage):
    lines=(CHART/name).read_text().splitlines()
    assert lines[-1].startswith('Completed ')
    rows=[json.loads(x) for x in lines if x.startswith('{')]
    meta,=[x for x in rows if x['stage']=='coverage configuration']
    assert meta['source_sha256']==SOURCE and meta['state_sha256']==STATE
    assert F(meta['coupling'])==G and F(meta['a'])==ALPHA
    return [x for x in rows if x['stage']==stage]

def check(group):
    def diagram(key):
        n,k,ms,inc=graph.make(key,False)
        method,data=group(inc,ms)
        assert method=='binary'
        return data
    def intersects(data,ref):
        return all(x-r<=hi and x+r>=lo for (x,r),(lo,hi) in
                   zip((data[:2],data[2:]),ref))
    sq=graph.rectangle(2,2)
    q,=reference('local.log','validated projected square')
    val=diagram(sq)
    assert intersects(val,(q['ordinary'],q['derivative']))
    assert not intersects((val[0],val[1],-val[2],val[3]),(q['ordinary'],q['derivative']))
    emit('control',name='square and changed energy sign',values=val)
    theta=[graph.rectangle(2,3),graph.rectangle(3,2)]
    def bow(j):
        key=sq+tuple((x+1,y+j,k) for x,y,k in sq)
        return tuple(sorted((x,y-min(0,j),k) for x,y,k in key))
    branch=reference('branch-0.log','certified short branch')
    for kind,keys in [('theta',theta),('bowtie',[bow(-1),bow(1)])]:
        targets=[a for a in branch if a['kind']==kind and a['index']<4]
        assert len(targets)==2
        seen=set()
        for key in keys:
            val=diagram(key)
            hit,=[a['index'] for a in targets if intersects(val,(a['w'],a['d']))]
            assert hit not in seen
            seen.add(hit)
            emit('control',name=kind,index=hit,values=val)
    emit('controls passed',count=5)

def execute(args):
    ks=graph.keys()
    if args.census:
        count,key=graph.census()
        emit('independent census',count=count,digest=key)
    if args.trial:ids=[0,1,3,5,7,14,39]
    elif args.ids:ids=args.ids
    else:ids=list(range(args.start,args.stop))
    assert ids and ids==sorted(set(ids)) and 0<=ids[0]<=ids[-1]<513
    mask=sum(1<<i for i in ids)
    code=adapt.source().encode()
    emit('request',count=len(ids),keys=graph.KEYID,requested=hex(mask),
         kernel=hashlib.sha256(code).hexdigest(),ranks=args.ranks,
         hashes={k:sha(HERE/k) for k in ('adapt.py','run.py','graph.py')})
    env=model()
    group=env['build'](args.ranks)
    if args.check or args.trial:check(group)
    totals=[F(0)]*5
    accepted=0
    for i in ids:
        key=ks[i]
        n,k,ms,inc=graph.make(key)
        try:
            method,vals=group(inc,ms)
        except ArithmeticError as err:
            if not (len(err.args)==1 and isinstance(err.args[0],tuple)
                    and err.args[0]==('geometry',ms)):raise
            emit('no plan',i=i,n=n,k=k,key=graph.digest(key))
            continue
        assert all(math.isfinite(z) for z in vals) and vals[1]>=0 and vals[3]>=0
        vals=tuple(float(z) for z in vals)
        costs=amount(n,vals)
        totals=[a+b for a,b in zip(totals,costs)]
        accepted|=1<<i
        emit('graph',i=i,n=n,k=k,key=graph.digest(key),method=method,
             dyadic=[x.hex() for x in vals],micro=[float(x*10**6) for x in costs])
    emit('result',count=accepted.bit_count(),mask=hex(accepted),missing=hex(mask^accepted),
         costs=[str(x) for x in totals],micro=[float(x*10**6) for x in totals])

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--trial',action='store_true')
    p.add_argument('--check',action='store_true')
    p.add_argument('--census',action='store_true')
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int,default=513)
    p.add_argument('--ids',type=int,nargs='+')
    p.add_argument('--ranks',type=int,nargs=3)
    args=p.parse_args()
    assert not args.ranks or all(1<=k<=18 for k in args.ranks)
    execute(args)
