"""Dimer-only positive prices for connected components of cycle rank at least two."""
from dimer import *
import argparse
from collections import Counter,defaultdict
from itertools import product
from time import monotonic
import numpy as np
TICK=monotonic()

def go(o):
    sys.path.insert(0,str(R/o.name))
    import shortside as h
    assert Path(h.__file__).resolve()==R/o.name/'shortside.py'
    rows,z,sp,data=record(o.name,o.table,o.local)
    e=h.environment()
    h.witness(rows,e['fin_data']())
    assert h.G==F(z['manifest']['g'])
    b=h.BETA
    assert b==1/(1-F(z['down']))
    rows,sp,K=adapt(rows,z,sp)
    data.update(mode=o.mode,b=str(b),K=K,base=str(F(z['base'],z['scale'])),source=sha(h.source),
                script=sha(Path(__file__)),builder=sha(A/'dimer.py'))
    print('dimer pass',data,'special',sp,flush=True)
    if o.mode in ('small','finite'):
        scale=1<<12
        tab=e['fin_prepare'](adjust(rows,scale))
        # Use the relaxed rank-two area bound. Accept all ranks from two.
        source=h.code[h.code.index('def fin_graphs('):h.code.index('def squares(')]
        key='>=n+2 if ceiling!=8 and not pair else np.bitwise_count(e)+np.bitwise_count(u)==n+1'
        assert source.count(key)==1
        exec(source.replace(key,'>=n+1'),e)
        totals=defaultdict(int)
        count=Counter()
        small=set()
        def checked_sum(x):
            assert x.dtype==np.int64 and x.min()>0
            width=min(len(x),(2**63-1)//int(x.max()))
            assert width>0
            return sum(int(x[t:t+width].sum()) for t in range(0,len(x),width))
        for cap in (8,11,17):
            if cap==17 and o.mode=='small':break
            for w in range(2,(cap-1)//2+1):
                for n,M in e['fin_graphs'](w,cap,True):
                    if cap==8 and n==8:continue
                    deg=np.bitwise_count(M).sum((1,2)).astype(np.int64)
                    assert np.all(deg>=2*n+2) and not np.any(deg%2)
                    r2=deg==2*n+2
                    for tr in range(1+(w!=M.shape[1])):
                        a,d=e['fin_price'](M,tr,tab)
                        assert len(d)==len(r2)
                        if n<=11:
                            for m in M:
                                tag=h.tag(m,tr)
                                assert tag not in small
                                small.add(tag)
                        for case,sel in ((2,r2),(3,~r2)):
                            if not sel.any():continue
                            count[case,n]+=int(sel.sum())
                            totals[case,n]+=checked_sum(d[sel])*scale
                h.note('width',w,'through',cap,'count',sum(count.values()),'cumulative cell',
                       float(sum(F(x,2**66)*b**n for (_,n),x in totals.items())))
        assert [count[2,n] for n in (6,7,8)]==[2,2,20]
        assert sum(count[3,n] for n in range(6,12))==513
        if o.mode=='finite':assert [count[3,n] for n in range(12,18)]==h.COUNTS
        data.update(items=[[k,n,count[k,n],v] for (k,n),v in sorted(totals.items())])
        total=sum(F(v,2**66)*b**n for (k,n),v in totals.items())
    else:
        e=h.make(rows,sp)
        items=[]
        bank={}
        def add(tag,x,y):
            assert min(x,y)>0
            h.note('class',tag,'root and dimer millionths',float(x),float(y))
            items.append([tag,str(x),str(y)])
        for w in (6,5):
            v=e['narrow'](rows,2,w,o.end,18,bank=bank)
            assert len(v)==2*o.end+2-18
            for j,(n,x,y) in enumerate(v):
                assert n==18+j
                add(f'width{w}-{n}',x,y)
        if o.mode=='narrow':
            def part(w,k,a,stop):
                masks,f=e['narrow'](rows,2,w,k,18,callback=a,bank=bank)
                u=e['gap'](w,k,a,masks,f,0,stop)
                if stop:u=u.sum(0)
                assert np.isfinite(u).all() and u.min()>0
                x,y=[F(ceil(F(float(v))*100001),100000) for v in u]
                add(f'width{a}-{w}-end{k}-stop{stop}',x,y)
            bank.clear()
            part(15,8,13,0)
            bank.clear()
            part(12,9,11,0)
            part(10,9,10,0)
            for j in (9,8,7):part(j,9,j,2*o.join)
            bank.clear()
            for j in (9,8,7):part(j,o.join,j,0)
        data.update(items=items,end=o.end,join=o.join)
        total=sum(F(t[2]) for t in items)/10**6
    data.update(cell=str(total))
    print('result',o.mode,'dimer cell',float(total),'elapsed',monotonic()-TICK)
    if o.out:
        with o.out.open('x') as f:json.dump(data,f,indent=2)
        assert load(o.out)==data
        print('saved',o.out,sha(o.out))
if __name__=='__main__':
    assert __debug__
    p=argparse.ArgumentParser()
    p.add_argument('name',choices=['j15','g20'])
    p.add_argument('mode',choices=['small','finite','short','narrow'])
    p.add_argument('--table',type=Path)
    p.add_argument('--local',type=Path)
    p.add_argument('--out',type=Path)
    p.add_argument('--end',type=int,choices=(10,11,12),default=10)
    p.add_argument('--join',type=int,choices=(10,11),default=10)
    go(p.parse_args())
