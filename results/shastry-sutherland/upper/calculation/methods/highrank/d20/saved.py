"""Reconcile saved G20 finite charges. Do not generate any prices."""
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter,defaultdict
import argparse,json,hashlib
if not __debug__:raise RuntimeError('enable assertions')
H=Path(__file__).resolve().parent
P=H.parents[2]
source=P.parent/'test6785/lead/near-edges.json'
b=Q(500,499)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(p):return json.loads(p.read_text())
def points(e):return Counter(v for x,y,t in e for v in ((x,y),(x+int(t==2),y+int(t==3))))
def info(x):
    pts=points(x)
    width=1+max(i for i,j in pts)-min(i for i,j in pts)
    height=1+max(j for i,j in pts)-min(j for i,j in pts)
    return (len(pts),len(x)-len(pts)+1,min(width,height),max(width,height),sum(d==4 for d in pts.values()))
def payment(n,u,v):
    return [10**6*n*b**(n-1)*u/2**66,10**6*b**n*v/2**66]
def costs(path):
    z=load(path)
    assert Q(z['b'])==b and Q(z['g'])==Q(3389,5000)
    assert z['keys_digest']=='a6f93c204c3e6feb4c5888fb3d7428f0e13e89485fa9f04678a936230aef9bfc'
    assert z['source_sha']=='8bc7f1c80bfcecf55df01d912b3cf7b36926af406b7e67de7a11ea925d8dcfd8'
    assert z['data_sha']==sha(H/'runs/d20/g20/patched/minimum-fit.json')=='1c9baa709c639fdbc375146e5ef2cf637de1128c4547454b177b62c97fa3e5cc'
    assert len(z['small'])==len(graphs)==513
    assert all(n==info(g)[0] for g,(n,u,v) in zip(graphs,z['small']))
    assert set(z['parts'])==set(map(str,range(2,8)))
    medium=[]
    for n,count in enumerate([1927,6616,28942,100716,406185,1441676],12):
        k,u,v=map(sum,zip(*(rows[n-12] for rows in z['parts'].values())))
        assert k==count
        medium.append(payment(n,u,v))
    return list(payment(*r) for r in z['small']),medium
def total(p):return [sum(r) for r in zip(*p)]
def fmt(a):return ' '.join('%.9f'%float(x) for x in a)
def diff(u,v):return [x-y for x,y in zip(u,v)]
def main(a):
    paid={int(i):[Q(q)*10**6 for q in v] for i,v in load(a.direct).items()}
    assert all(0<=i<513 and len(v)==2 and min(v)>=0 for i,v in paid.items())
    print('direct',a.direct,len(paid),sha(a.direct),'subtotal',fmt(total(paid.values())))
    raw,prior=costs(a.base)
    def chosen(vals):
        return [[min(u,v) for u,v in zip(fee,paid.get(i,fee))] for i,fee in enumerate(vals)]
    old=chosen(raw)
    print('base',sha(a.base),'gross',fmt(total(raw)),'after direct',fmt(total(old)),'12..17',fmt(total(prior)))
    for file in (a.test or [a.base]):
        new,medium=costs(file);now=chosen(new)
        if file!=a.base:assert load(file)['replacement']['old']==sha(a.base)
        print('tested',file,sha(file),'8..11 gross',fmt(total(new)),'after direct',fmt(total(now)),'12..17',fmt(total(medium)))
        print('savings gross',fmt(diff(total(raw),total(new))),'after direct',fmt(diff(total(old),total(now))),
              '12..17',fmt(diff(total(prior),total(medium))))
        print('medium by size',[(n,round(float(u[1]-v[1]),6)) for n,(u,v) in enumerate(zip(prior,medium),12)])
        op=[]
        for i,v in enumerate(now):
            op.append((v[1],i,'paid' if i in paid else '',info(graphs[i]),new[i][1],old[i][1]-v[1]))
        print('critical IDs, marked upper fees before and after direct, change, (vertices,rank,min side,max side,deg4)')
        for v,i,msg,kind,before,d in sorted(op,reverse=True)[:a.limit]:
            print('%3d %s %s %s'%(i,fmt([before,v,d]),kind,msg))
        cat=defaultdict(Q);unused=defaultdict(Q)
        for v,i,msg,kind,before,d in op:
            cat[kind]+=v
            if not msg:unused[kind]+=v
        print('unpaid classes',[(k,round(float(v),6)) for k,v in sorted(unused.items(),key=lambda z:-z[1])[:12]])
        print('four grids 51,59,73,304',fmt(total(now[i] for i in (51,59,73,304))))
        print('without chosen direct or four grids',fmt(total(v for i,v in enumerate(now) if i not in paid and i not in (51,59,73,304))))
        savings=sorted([(old[i][1]-v[1],i) for i,v in enumerate(now) if old[i][1]>v[1]],reverse=True)
        print('strictly reduced',len(savings),'largest',[(i,round(float(d),6)) for d,i in savings[:15]])
if __name__=='__main__':
    assert sha(source)=='30331524b0374ad6400cc7d5e0efc2749836e4027ceecc113d4ac5ea3b140aaa'
    graphs=sorted(sorted(e) for e in load(source) if len(e)>=len(points(e))+2)
    assert hashlib.sha256(json.dumps(graphs,separators=(',',':')).encode()).hexdigest()=='a6f93c204c3e6feb4c5888fb3d7428f0e13e89485fa9f04678a936230aef9bfc'
    ap=argparse.ArgumentParser()
    ap.add_argument('test',type=Path,nargs='*')
    ap.add_argument('--base',type=Path,default=P/'g20/fin1.json')
    ap.add_argument('--direct',type=Path,default=P/'small/higher/atoms/g25.json')
    ap.add_argument('--limit',type=int,default=18)
    main(ap.parse_args())
