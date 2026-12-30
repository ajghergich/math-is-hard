"""Measure streamable diagrams. Verify square and other fixtures separately."""
from stream20 import bind,emit,meta,SPECS,build,chart,graph,worker,STAT,validate_stats,kernel,exact,local_source,source
from pathlib import Path
import argparse,gc,sys
if not __debug__:raise RuntimeError('enable assertions')

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('label',choices=SPECS)
    pick=p.add_mutually_exclusive_group()
    pick.add_argument('--ids',nargs='+',type=int)
    pick.add_argument('--ids-file',type=Path)
    pick.add_argument('--binary123',action='store_true')
    p.add_argument('--ranks',nargs='+',type=int)
    p.add_argument('--square-only',action='store_true')
    p.add_argument('--show',action='store_true')
    o=p.parse_args()
    label=o.label
    _,js,g,down,up,_=SPECS[label]
    if o.show:
        m=dict(js=js,g=g)
        print(exact(m)+local_source()+source(m))
        return
    _,ch,m=bind(label)
    from fractions import Fraction as F
    b=1/(1-F(down))
    nq=2*max(map(int,js))+1
    ranks=o.ranks or [6,4,2,1,1][:nq]
    assert len(ranks)==nq and ranks==sorted(ranks,reverse=True)
    assert all(type(x)==int and 1<=x<=24 for x in ranks)
    ids=o.ids or (list(map(int,o.ids_file.read_text().split())) if o.ids_file else
                 [i for i in chart.fixed_ids() if i not in (3,39)] if o.binary123 else [39,3])
    assert ids and len(set(ids))==len(ids) and min(ids)>=0 and max(ids)<513
    keys=graph.keys()
    emit('request',meta=meta(label),ids=ids,ranks=ranks,full=not o.square_only,b=str(b),up=up)
    group=build(label,ranks)
    for name,key in chart.fixtures():
        row=worker.measure(group,key,False)
        assert row['method']=='binary'
        if name=='square':
            w,r,d,s=map(float.fromhex,row['dyadic'])
            assert w-r>0 and d+s<0
        emit('fixture',name=name,**row)
        if o.square_only:break
    log=[]
    for i in ids:
        kernel.memory()
        STAT.clear()
        row=worker.measure(group,keys[i],True)
        if i in (3,39):
            assert row['method']=='grid'
            validate_stats(STAT,2*nq-1)
        else:assert row['method']=='binary' and not STAT
        log.append([i,*[row[s] for s in ('n','k','key','method','dyadic')]])
        emit('graph',i=i,guards=STAT,**row)
        gc.collect()
    emit('result',count=len(log),mask=hex(sum(1<<i for i in ids)),digest=graph.digest(log))

if __name__=='__main__':main()
