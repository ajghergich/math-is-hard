"""Combine direct logs from one repaired state, with optional grouped prices."""
from pathlib import Path
import argparse,json
from fractions import Fraction as Q
import readcharges as ac
from readcharges import pay20,charged
from pay20 import pay,run,graph,chart,sha,R
from pay import vr
def accepted(label,paths):
    raw={}
    streamed,test=pay20.reader()
    for p in paths:
        rows=pay.observed(p)
        request=rows[0]
        full=request['full']
        prog=request['meta']['program']
        if 'fast.py' in prog:
            import readfast,readall
            ctx=readfast.context(label,full,None)
            checkall,controls=readall.reader()
            found=checkall(rows,ctx)
            controls(rows,ctx)
        elif 'allgrids.py' in prog:
            import readall
            ctx=readall.context(label,full,None)
            checkall,controls=readall.reader()
            found=checkall(rows,ctx)
            controls(rows,ctx)
        elif 'charged.py' in prog:
            ctx=ac.context(label,full,None)
            found=streamed(rows,ctx)
            test(rows,ctx)
        elif 'stream20.py' in prog:
            ctx=pay20.context(label,full)
            found=streamed(rows,ctx)
            test(rows,ctx)
        else:
            assert label!='g20'
            ctx=pay.context(label)
            found=pay.check(rows,ctx)
            pay.controls(rows,ctx)
        print('verified',p.name,sha(p),len(found),'ranks',rows[0]['ranks'])
        for i,box in found.items():
            if i in raw:box=pay.intersection(raw[i],box)
            raw[i]=box
    return ctx,raw

def allowed(label):
    if label=='a12':return pay.SMALL.parent/'methods/highrank/flex/runs/d12/a12/checked/minimum-fit.json'
    engine='d20' if label=='g20' else 'd15'
    return pay.SMALL.parent/'methods/highrank'/engine/'runs'/('d'+label[1:])/label/'checked/minimum-fit.json'

def benchmark(group,old,ctx):
    kinds=ctx[2]
    baseline={i:group[i][-1] for i in group}
    rem={i:min(u,old.get(i,(u,u,u))[-1]) for i,u in baseline.items()}
    for k in ('binary','no plan','grid'):
        ids=[i for i,v in enumerate(kinds) if k==v and i not in old]
        print('remaining',k,len(ids),'energy µ',vr.micros(sum(rem[i] for i in ids)))
    order=sorted(rem,key=lambda i:-rem[i])
    print('highest remaining charges, before further work')
    for i in order[:10]:
        print(i,kinds[i],'direct' if i in old else 'unmeasured','µ',vr.micros(rem[i]))
    ranked=[i for i in order if kinds[i]=='binary' and i not in old]
    for n in (5,10,25,50,125):
        if n<=len(ranked):
            print('upper savings if free',n,'binary µ',vr.micros(sum(rem[i] for i in ranked[:n])))
    return ranked

def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('label',choices=charged.b.SPECS)
    a.add_argument('logs',type=Path,nargs='+')
    a.add_argument('--finite',type=Path)
    a.add_argument('--table',type=Path)
    a.add_argument('--save',type=Path)
    a.add_argument('--next',type=int)
    a.add_argument('--list',type=Path)
    args=a.parse_args()
    ctx,raw=accepted(args.label,args.logs)
    meta,keys,kinds,ch,targets,b,p,dim=ctx
    if args.label=='a12':pay.prior_a12(raw,keys)
    out=pay.prices(raw,ctx)
    pay.verify(out,raw,ctx)
    direct={int(i):(Q(x),Q(x),Q(y)) for i,(x,y) in out.items()}
    vr.summary(direct,{},False)
    if args.finite:
        table=args.table or allowed(args.label)
        print('finite and table',sha(args.finite),sha(table))
        group=vr.finite(args.label,meta['frozen'],args.finite,keys,b,table)
        vr.summary(direct,group,False)
        ranked=benchmark(group,direct,ctx)
        if args.next:
            assert 0<args.next<=len(ranked)
            print('next',*ranked[:args.next])
            if args.list:
                with args.list.open('x') as fh:print(*sorted(ranked[:args.next]),file=fh)
    else:assert not any([args.next,args.table,args.list])
    if args.save:
        with args.save.open('x') as f:json.dump(out,f,separators=(',',':'))
        pay.verify(chart.read(args.save),raw,ctx)
        print('saved',args.save,sha(args.save))

if __name__=='__main__':main()
