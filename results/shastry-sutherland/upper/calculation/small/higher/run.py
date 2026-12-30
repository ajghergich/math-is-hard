"""Measure guarded grids and binary graphs at virtual dimensions 12, 15 and 17."""
from model import BASE,SMALL,R,graph,worker,chart,SPECS,sha,emit,bind,prepare,exact_source,adapt,F
import kernel
from pathlib import Path
import argparse,hashlib,inspect,gc
import read as vr

def digest(source):return hashlib.sha256(source.encode()).hexdigest()

def refs(label):
    _,ch,m=bind(label)
    root=R/'allow'/('first-'+label)
    assert sha(Path(vr.__file__))=='20daab8790851f2ddb0afc2d23379bf366093b8d7d3a7a2034f7f84bdbdf90d9'
    src=adapt.fix(inspect.getsource(vr.read_allow),'F(71,10)','F(12)')
    e=dict(vars(vr))
    exec(src,e)
    targets,b,p=e['read_allow'](root,m,ch)
    assert b==1/(1-F(SPECS[label][3])) and p==F(SPECS[label][4])
    assert len(targets)==5 and all(len(t)==4 and t[0]<=t[1] and t[2]<=t[3] for t in targets)
    return targets,b,p

def meta(label):
    root,ch,m=bind(label)
    folder=R/'allow'/('first-'+label)
    return dict(label=label,frozen=m,manifest=sha(root/'manifest.json'),
                checked={j:sha(folder/j) for j in ('local.log','branch-0.log','state.json')},
                program={j:sha(BASE/j) for j in ('model.py','blocks.py','kernel.py','run.py')},
                exact=digest(exact_source(m)),kernel=digest(kernel.source(m)),keys=graph.KEYID)

def limits(label,ranks):
    nq=2*max(map(int,SPECS[label][1]))+1
    assert len(ranks)==nq and all(type(x)==int and 1<=x<=12 for x in ranks)
    assert ranks==sorted(ranks,reverse=True)
    return 2*nq-1

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('label',choices=SPECS)
    choose=p.add_mutually_exclusive_group()
    choose.add_argument('--ids',type=int,nargs='+')
    choose.add_argument('--ids-file',type=Path)
    choose.add_argument('--binary123',action='store_true')
    p.add_argument('--ranks',nargs='+',type=int)
    p.add_argument('--square-only',action='store_true')
    p.add_argument('--show',action='store_true')
    o=p.parse_args()
    label=o.label
    _,ch,m=bind(label)
    if o.show:
        print(exact_source(m)+kernel.source(m))
        return
    refs0,b,p=refs(label)
    ranks=o.ranks or ([8,5,2,1,1] if label=='f17' else [8,5,2])
    nq=limits(label,ranks)
    ids=o.ids or (list(map(int,o.ids_file.read_text().split())) if o.ids_file else
                 [i for i in chart.fixed_ids() if i not in (3,39)] if o.binary123 else [39,3])
    assert ids and len(set(ids))==len(ids) and min(ids)>=0 and max(ids)<513
    keys=graph.keys()
    emit('request',meta=meta(label),ids=ids,ranks=ranks,full=not o.square_only,
         b=str(b),up=str(p))
    from blocks import Blocks
    dev=Blocks(prepare(label),tuple(map(int,m['js'])))
    group=kernel.make(m,dev,ranks)
    for (name,key),ref in zip(chart.fixtures(),refs0,strict=True):
        row=worker.measure(group,key,False)
        x=vr.box(row,key,'binary')
        vr.combine(x,ref)
        if name=='square':assert max(-x[3],ref[2])>min(-x[2],ref[3])
        emit('fixture',name=name,**row)
        if o.square_only:break
    log=[]
    for i in ids:
        kernel.memory()
        kernel.STAT.clear()
        row=worker.measure(group,keys[i],True)
        if i in (3,39):
            assert row['method']=='grid'
            kernel.check_stat(kernel.STAT,nq)
        else:
            assert row['method']=='binary' and not kernel.STAT
        log.append([i,*[row[s] for s in ('n','k','key','method','dyadic')]])
        emit('graph',i=i,guards=kernel.STAT,**row)
        gc.collect()
    emit('result',count=len(log),mask=hex(sum(1<<i for i in ids)),digest=graph.digest(log))

if __name__=='__main__':main()
