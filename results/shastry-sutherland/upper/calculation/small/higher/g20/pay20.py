"""Validate streamed logs and compute absolute rational deletion charges."""
from stream20 import (R,SMALL,HERE,PARENT,bind,meta,sha,chart,graph,
                      adapt,F,run,ALPHA,SPECS)
import pay,inspect,argparse,json
from pathlib import Path
from collections import Counter

MANIFEST='6b698e3a0f817a22ea1fce402ce4ccd46af07bcd19b7ee7bbf0b1de8ceacb13a'
CHART='0f74149687ca85bca8752d540d49a5eb4033ab57ddc8e7ffc8264696c9adb0f8'
STATE='25834bfce345d71c7a6c66c3a3c1cc96cf4e5531ac3529728ae43051ef89e780'
assert sha(Path(pay.__file__))=='64288f213bdc8aee5757d935813c7d5ae70d0c357994feee3339130e4ed107e8'
assert sha(Path(run.vr.__file__))=='20daab8790851f2ddb0afc2d23379bf366093b8d7d3a7a2034f7f84bdbdf90d9'

def references(folder,m,ch,full):
    path=folder/'local.log'
    if full:
        src=adapt.fix(inspect.getsource(run.vr.read_allow),'F(71,10)','F(24)')
        env=dict(vars(run.vr))
        exec(src,env)
        t,b,p=env['read_allow'](folder,m,ch)
        assert (b,p)==(F(500,499),F(3,250))
        return t
    lines=path.read_text().splitlines()
    assert lines[-1].startswith('Completed local '),'unfinished local reference'
    refs=[json.loads(t,object_pairs_hook=chart.unique) for t in lines if t.startswith('{')]
    cfg,=[r for r in refs if r['stage']=='coverage configuration']
    assert cfg['state_sha256']==STATE and cfg['source_sha256']==m['input_sha256']
    assert cfg['coupling']==m['g'] and F(cfg['a'])==ALPHA
    z,=[r for r in refs if r['stage']=='validated projected square']
    return [tuple(map(F,z['ordinary']+z['derivative']))]

def context(label,full,folder=None):
    root,ch,m=bind(label)
    if label!='g20':return (meta(label),*pay.context(label)[1:])
    assert sha(root/'manifest.json')==MANIFEST and sha(root/'state.json')==CHART
    assert m['state_sha256']==STATE and F(m['g'])==F(3389,5000)
    assert sha(SMALL/'prices.py')=='c47cf6b7ecee64c234c860c38bbf5ab4773e0dbf979bed21deae3150a5153904'
    from prices import geometry
    keys=pay.keydata()
    kinds=list(map(geometry,keys))
    targets=references(folder or R/'allow/first-g20',m,ch,full)
    return meta(label),keys,kinds,ch,targets,F(500,499),F(3,250),[1,10,41,90,116,90,41,10,1]

def reader():
    src=adapt.fix(inspect.getsource(pay.check),'maxrank=12','maxrank=24')
    env=dict(vars(pay))
    exec(src+'\n'+inspect.getsource(pay.controls),env)
    return env['check'],env['controls']

def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('label',choices=SPECS)
    a.add_argument('logs',type=Path,nargs='+')
    a.add_argument('--allow',type=Path)
    a.add_argument('--check',action='store_true')
    a.add_argument('--ids',type=int,nargs='+')
    a.add_argument('--intersect',action='store_true')
    a.add_argument('--save',type=Path)
    a.add_argument('--finite',type=Path)
    a.add_argument('--table',type=Path)
    args=a.parse_args()
    raw={}
    check,controls=reader()
    for path in args.logs:
        rows=pay.observed(path)
        full=rows[0]['full']
        ctx=context(args.label,full,args.allow)
        expected,keys,kinds,ch,targets,b,p,dim=ctx
        if args.label=='g20':
            folder=args.allow or R/'allow/first-g20'
            print('square',sha(folder/'local.log'))
            if full:print('branches',sha(folder/'branch-0.log'))
        z=check(rows,ctx)
        if args.check:controls(rows,ctx)
        print(path.name,sha(path),'count',len(z),'ranks',rows[0]['ranks'])
        for i,box in z.items():
            if i in raw:
                assert args.intersect,'duplicate ID across logs'
                box=pay.intersection(raw[i],box)
            raw[i]=box
    print('input',expected['frozen']['state_sha256'],'b',b,'up',p)
    if args.label=='a12':pay.prior_a12(raw,keys)
    if args.ids:
        assert len(set(args.ids))==len(args.ids) and set(args.ids)<=set(raw)
        raw={i:raw[i] for i in sorted(args.ids)}
    data=pay.prices(raw,ctx)
    pay.verify(data,raw,ctx)
    out={int(i):(F(u),F(u),F(d)) for i,(u,d) in data.items()}
    for i in sorted(out):
        if i in (3,39) or len(out)<=10:
            print('direct µ',i,run.vr.micros(out[i][0]),run.vr.micros(out[i][2]))
    run.vr.summary(out,{},False)
    if args.finite or args.table:
        assert args.finite and args.table
        print('finite',sha(args.finite),'table',sha(args.table))
        group=run.vr.finite(args.label,expected['frozen'],args.finite,keys,b,args.table)
        run.vr.summary(out,group,False)
    if args.save:
        with args.save.open('x') as f:json.dump(data,f,separators=(',',':'))
        pay.verify(chart.read(args.save),raw,ctx)
        print('saved',args.save,sha(args.save))

if __name__=='__main__':main()
