"""Select costly 12 to 14 cell graphs. Keep the rest of the finite census unchanged."""
from pathlib import Path
from fractions import Fraction as Q
from copy import deepcopy
import inspect,json,argparse,sys,re,time
import closed as propose
import closed_check as audit
from closed import ROOT,P,sha,read,S
if not __debug__:raise RuntimeError('enable assertions')

def expanded():
    def text(fn,old,new):
        s=inspect.getsource(fn)
        assert s.count(old)==1
        return s.replace(old,new)
    g=dict(vars(propose))
    exec(text(propose.compute,'8<=N<=11','12<=N<=14'),g)
    k=dict(vars(audit))
    exec(text(audit.Inspector,'8<=self.n<=11','12<=self.n<=14'),k)
    return g['compute'],k['Inspector']
def select(c,tab,limit,source,names):
    e=c.environment()
    rows=read(tab)
    c.witness(rows,e['fin_data']())
    costs=e['fin_prepare'](rows)
    pool=[]
    seen=set()
    for w in range(2,(limit-2)//2+1):
        subtotal=[[0,0,0] for _ in range(limit-11)]
        for n,M in e['fin_graphs'](w,limit):
            for tr in range(1+(w!=M.shape[1])):
                a,b=e['fin_price'](M,tr,costs)
                x,y=c.two_sums(a,b)
                v=subtotal[n-12]
                v[0]+=len(a);v[1]+=x;v[2]+=y
                for j,m in enumerate(M):
                    key=c.tag(m,tr)
                    assert key not in seen
                    seen.add(key)
                    # There is no symmetry reduction. Keep both orientations.
                    if names or j in (0,len(M)-1):c.check_graph(m,n)
                    pool.append((int(b[j]),n,w,int(a[j]),key))
        assert subtotal==source['parts'][str(w)][:limit-11]
    for w in range((limit-2)//2+1,8):
        assert source['parts'][str(w)][:limit-11]==[[0,0,0] for _ in range(limit-11)]
    assert len(pool)==sum(c.COUNTS[:limit-11])
    print('retagged',len(pool),'physical diagrams through',limit,'all integer sums reproduced',flush=True)
    return sorted(pool,reverse=True)
def ceil_fraction(n,d):
    assert n>0 and d>0
    return (n+d-1)//d
def main():
    t=time.monotonic()
    p=argparse.ArgumentParser()
    p.add_argument('case',choices=['j15','g20'])
    p.add_argument('folder')
    p.add_argument('baseline',type=Path)
    p.add_argument('out')
    p.add_argument('--count',type=int,default=128)
    p.add_argument('--limit',type=int,choices=(12,13,14),default=13)
    p.add_argument('--check',action='store_true')
    p.add_argument('--save')
    a=p.parse_args()
    assert all(re.fullmatch(r'[A-Za-z0-9_-]+',v) for v in (a.folder,a.out))
    assert not a.save or re.fullmatch(r'[A-Za-z0-9_-]+',a.save)
    assert a.case=='g20' or a.folder=='checked'
    sys.path.insert(0,str(P/a.case))
    import census as c
    assert Path(c.__file__).resolve()==P/a.case/'census.py'
    stamp=propose.stamps(a.case,a.folder)
    prices=propose.ref(a.case,a.folder)
    old=read(a.baseline)
    assert stamp['prices']==old['data_sha']==sha(prices)
    assert old['source_sha']==sha(c.source)
    assert old['keys_digest']==c.SMALL and len(old['small'])==513
    assert Q(old['b'])==Q(stamp['beta'])==c.BETA and Q(old['g'])==Q(stamp['g'])==c.G
    assert 'replacement' not in old
    c.verify(c.combine(old['parts']))
    compute,Inspector=expanded()
    candidates=select(c,prices,a.limit,old,a.check)
    assert 1<=a.count<=len(candidates)
    picked=candidates[:a.count]
    def total(ledger):
        return [float(q*10**6) for q in c.evaluate(c.combine(ledger['parts']))]
    worth=sum(c.price((n,x,y))[1] for y,n,w,x,key in picked)
    print('original total',total(old),'top',len(picked),'marked subtotal',float(worth*10**6),flush=True)
    meta=dict(table=stamp,census=sha(a.baseline),count=a.count,limit=a.limit)
    path=ROOT/(a.out+'.jsonl')
    if not a.check:
        tab=propose.prices(prices)
        with path.open('x') as f:
            print(json.dumps(meta,separators=(',',':')),file=f)
            for idx,(y,n,w,x,key) in enumerate(picked):
                cost=compute(key,tab)
                print(json.dumps(dict(rank=idx,key=key,price=cost),separators=(',',':')),file=f,flush=True)
                if idx%25==0:print('rank',idx,n,'elapsed',round(time.monotonic()-t,3),flush=True)
    z=deepcopy(old)
    info,*claims=map(json.loads,path.read_text().splitlines())
    assert info==meta and len(claims)==a.count
    rows,b=audit.load(info['table'],False)
    checker=Inspector(rows)
    for idx,(row,(y,n,w,x,key)) in enumerate(zip(claims,picked)):
        assert idx==row['rank'] and tuple(map(tuple,row['key']))==key
        checker.diagram(key)
        assert checker.n==n
        u,v=checker.check(row['price'])
        newx=ceil_fraction(u<<66,S**n)
        newy=ceil_fraction(v<<66,S**(n+1))
        slot=z['parts'][str(w)][n-12]
        slot[1]-=max(0,x-newx)
        slot[2]-=max(0,y-newy)
    for mode in ('marked','ordinary'):
        broken=deepcopy(claims[-1]['price'])
        broken[mode]-=1
        try:checker.check(broken)
        except AssertionError:pass
        else:raise AssertionError('accepted damaged schedule')
    assert z['small']==old['small']
    c.verify(c.combine(z['parts']))
    print('schedule digest',sha(path),'new total',total(z),'gain',[x-y for x,y in zip(total(old),total(z))],
          'elapsed',round(time.monotonic()-t,3))
    if a.save:
        z['replacement']=dict(old=sha(a.baseline),witness=sha(path),limit=a.limit,count=len(claims))
        out=ROOT/(a.save+'.json')
        with out.open('x') as f:json.dump(z,f,separators=(',',':'))
        assert read(out)==z
        print('saved',out,sha(out))
if __name__=='__main__':
    if sys.argv[1:]==['--static']:
        expanded()
        print('compiled 12 to 14 cell constructor and checker')
    else:main()
