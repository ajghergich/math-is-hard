"""Evaluate the fixed 01110 tensor through simple loops and the first rank-two families."""
import argparse
from contextlib import redirect_stdout
from copy import deepcopy
from fractions import Fraction as F
import gc
from hashlib import sha256
import json
from pathlib import Path
import resource
import sys
from time import monotonic

HERE=Path(__file__).resolve().parent
CASE=HERE.parents[1]
BASE=CASE/'test6785'/'repair'/'lp3-review-delta'
OLD_ID='c7fc82fedf3f683b06f5d7fa8f2c1ed5adddb299f7aba2a92d55aad59e54e174'
OLD_G=F(1357,2000)
OLD_HASH='bd14bb7606b78eda2987fe97603159d143cd5000d530f482b30a4e911687fb47'
T0=monotonic()
def report(*a):
    print(*a,'seconds',round(monotonic()-T0,3),'peak bytes',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
def digest(p):
    return sha256(p.read_bytes()).hexdigest()
def dump(p,d):
    with p.open('x') as f:
        print(json.dumps(d,indent=2,allow_nan=False),file=f)

def load(g):
    # Bind g before any module that imports exact_tensor.G by value.
    sys.path.insert(0,str(BASE))
    import exact_tensor
    assert exact_tensor.G==OLD_G
    exact_tensor.G=g
    import exact_marginals,local_checker,log_context,certified_branches,certified_cycles,certified_bridges,allowance,ball
    assert digest(BASE/"SHA256SUMS")=="671d4ee164a8329eadb7619f29e602b35a984ed3e481ea8fee966050e92c3cf9"
    manifest={n:h for h,n in (line.split() for line in (BASE/'SHA256SUMS').read_text().splitlines())}
    for mod in (exact_tensor,exact_marginals,local_checker,log_context,certified_branches,
                certified_cycles,certified_bridges,allowance,ball):
        p=Path(mod.__file__).resolve()
        assert p.parent==BASE and digest(p)==manifest[p.name]
        assert getattr(mod,'G',g)==g
    assert allowance.SOURCE==OLD_HASH and allowance.COUPLING==str(OLD_G)
    assert exact_tensor.JS==(0,1,1,1,0) and local_checker.REPAIR_BITS==24
    assert digest(BASE/'lp3-state.json')==manifest['lp3-state.json']
    for j in range(4):
        assert [c for a,b,c in local_checker.link_entries(j)]==[3*g,3*g,3]
    return exact_tensor,exact_marginals,local_checker,log_context,certified_branches,certified_cycles,certified_bridges,allowance

def runfile(folder,key,module,opts):
    path=folder/(key+'.log')
    start=monotonic()
    args=sys.argv
    sys.argv=[str(module.__file__),*opts]
    with path.open('x') as f, redirect_stdout(f):
        module.main()
        print('Completed',key,monotonic()-start)
    sys.argv=args
    gc.collect()
    report('checked',key)
    return readback(path)
def readback(path):
    lines=path.read_text().splitlines()
    assert lines[-1].startswith('Completed '+path.stem+' ')
    return [json.loads(x) for x in lines if x.startswith('{')]

def verify(data,folder,state,c):
    records={k:readback(folder/(k+'.log')) for k in data.FILES}
    for k,r in records.items():
        assert data.unique(r,'coverage configuration')['state_sha256']==state
        assert data.unique(r,'exact positive local state')['onsite_exact']==c
    total=data.assemble(records)
    assert total['state_sha256']==state
    data.controls(records)
    for key in ('coupling','source_sha256'):
        bad=deepcopy(records)
        data.unique(bad['local'],'coverage configuration')[key]='0'
        try:
            data.assemble(bad)
        except ValueError as exc:
            assert 'source, repair, or coupling mismatch' in str(exc)
        else:
            raise AssertionError('bad binding accepted')
    print('Rejected altered coupling and source')
    charges={}
    for name,rows in records.items():
        if name=='local':
            bill=data.R(data.unique(rows,'verified local reference and responses')['tree_energy_plus_3_over_2'][1])
        elif name.startswith('cycles-explicit'):
            bill=data.add(data.select(rows,'certified explicit simple cycles'),'energy_upper')
        elif name=='cycles-tail':
            hits=data.select(rows,'certified quadratic map and simple tail')
            bill=data.add(hits,'finite_derivative_upper')+data.add(hits,'far_derivative_upper')
        elif name=='bridges':
            bill=data.R(data.unique(rows,'certified square bridges excluding length one')['absolute_energy_upper'])
        else:
            bill=data.R(data.unique(rows,'short branch budget')['energy_upper'])
        charges[name]=bill
    assert -sum(charges.values())==F(total['energy_per_cell']['rational'])
    total['component_costs']={k:data.printable(x) for k,x in charges.items()}
    total['unpaid']='longer rank-two theta and bowtie, rank-two dumbbell with nonsquare lobe, all rank >= 3, boundary'
    dump(folder/'allowance.json',total)
    for k,v in charges.items():
        print(k,'millionths charge',float(v*10**6))
    print('ROOTED AND MARKED ROOM BEFORE COMPLETE RANK TWO')
    for k in ['positive_rooted','negative_rooted','energy_per_cell','boundary_coefficient']:
        print(k,total[k]['decimal'],total[k]['rational'])
    return total

def control(old,data):
    # The old aggregation test reads archived LP3 rows only.
    base=BASE/'logs'
    records={k:data.load(base,k) for k in data.FILES}
    expected=json.JSONDecoder().raw_decode((base/'allowance.log').read_text())[0]
    assert data.assemble(records)==expected and expected['state_sha256']==OLD_ID
    data.controls(records)
    for k in ['local','cycles-explicit16','branch-0']:
        rows=readback(old/(k+'.log'))
        for row in rows:
            stage=row['stage']
            if stage=='certified explicit simple cycles':
                ref=next(x for x in records[k] if x['stage']==stage and x['perimeter']==row['perimeter'])
                for field in ['energy_upper','rooted_positive_upper','rooted_negative_upper']:
                    assert abs(ref[field]-row[field])<1.e-12
            if stage in ['verified local reference and responses','validated projected square','certified short branch']:
                if stage=='certified short branch':
                    ref=next(x for x in records[k] if x['stage']==stage and x['index']==row['index'])
                    fields=['w','d']
                else:
                    ref=data.unique(records[k],stage)
                    fields=['tree_energy'] if 'tree_energy' in row else ['ordinary','derivative']
                for field in fields:
                    assert max(row[field][0],ref[field][0])<=min(row[field][1],ref[field][1])
    report('LP3 local, cycles 4 through 8, first theta and archived allowance PASS',expected['energy_per_cell']['decimal'])

def main():
    p=argparse.ArgumentParser()
    p.add_argument('out',type=Path)
    p.add_argument('--source',type=Path,default=HERE.parent/'lead'/'j3.npy')
    p.add_argument('--g',type=F,default=F(339,500))
    p.add_argument('--down',type=F,default=F(1,625))
    p.add_argument('--up',type=F,default=F(1,200))
    p.add_argument('--control',action='store_true')
    p.add_argument('--local',action='store_true')
    p.add_argument('--resume',action='store_true')
    p.add_argument('--quick',action='store_true')
    args=p.parse_args()
    if args.control:
        args.g=OLD_G
        args.down=F(1,250)
        args.up=F(1,200)
        args.source=BASE/'lp3.npy'
    assert 0<args.g<1 and 0<args.down<1 and 0<args.up<1
    assert sys.flags.optimize==0
    out=args.out.resolve()
    assert HERE in out.parents
    out.mkdir(parents=True,exist_ok=args.resume)
    exact,marginal,local,metadata,branch,cycle,bridge,data=load(args.g)
    from memo import install,polygon_batch
    memory=install(local,cycle,branch)
    polygon_batch(cycle)
    src=args.source.resolve()
    raw=src.read_bytes()
    sha=sha256(raw).hexdigest()
    if args.control:
        assert sha==OLD_HASH
    sample=out/'input.npy'
    chart=out/'state.json'
    if args.resume:
        assert sample.read_bytes()==raw
    else:
        with sample.open('xb') as f:
            f.write(raw)
    # Freeze the chart made by the original rational projection.
    if args.resume:
        rec=json.loads(chart.read_text())
        assert rec['source_sha256']==sha
    else:
        integer,s,norm,energy,_,seen=exact.build(source=sample,expected_hash=sha)
        assert seen==sha
        rec=dict(source_sha256=sha,a=data.ALPHA,s=[str(x) for x in s],
                 state_sha256=metadata.state_id(integer,s,F(data.ALPHA)),g=str(args.g),
                 down=str(args.down),up=str(args.up),onsite_exact=str(F(data.ALPHA)*args.g*energy))
        dump(chart,rec)
    exact.LP3_HASH=sha
    exact.LP3_STATE=chart
    integer,s,norm,energy,_,seen=exact.build(source=sample,expected_hash=sha)
    state=metadata.state_id(integer,s,F(data.ALPHA))
    assert state==rec['state_sha256'] and rec['a']==data.ALPHA and rec['onsite_exact']==str(F(data.ALPHA)*args.g*energy)
    assert (rec['g'],rec['down'],rec['up'])==(str(args.g),str(args.down),str(args.up))
    if sha==OLD_HASH:
        assert state==OLD_ID
    report('state',state,'g',args.g,'source',sha,'q',args.down,args.up)
    data.SOURCE,data.COUPLING,data.DOWN,data.UP=sha,str(args.g),args.down,args.up
    fixed=['--source',str(sample),'--source-sha256',sha]
    q=['--q-down',str(args.down),'--q-up',str(args.up)]
    def go(key,mod,extra):
        path=out/(key+'.log')
        if args.resume and path.exists():
            return readback(path)
        return runfile(out,key,mod,fixed+extra)
    result=go('local',local,['--square'])
    reference=data.unique(result,'verified local reference and responses')
    square=data.unique(result,'validated projected square')
    print('TREE',reference['tree_energy_plus_3_over_2'],'SQUARE',square)
    assert square['ordinary'][0]>0 and square['derivative'][1]<0
    assert data.unique(result,'exact positive local state')['onsite_exact']==rec['onsite_exact']
    gram=go('grams',marginal,['--full-control','--square'])
    for u,v in ((reference['tree_energy'],data.unique(gram,'validated exactly rebuilt marginal response')['base']),
                (square['ordinary'],data.unique(gram,'validated exactly rebuilt marginal square')['weight']),
                (square['derivative'],data.unique(gram,'validated exactly rebuilt marginal square')['derivative'])):
        assert max(u[0],v[0])<=min(u[1],v[1])
    if args.local:
        return
    if args.control:
        go('cycles-explicit16',cycle,['--cut','8','--short-only','--controls']+q)
        go('branch-0',branch,['--start','0','--stop','1']+q)
        control(out,data)
        return
    cyc=go('cycles-explicit16',cycle,['--cut','16','--limit','54','--short-only','--controls']+q)
    cost=data.R(reference['tree_energy_plus_3_over_2'][1])+data.add(data.select(cyc,'certified explicit simple cycles'),'energy_upper')
    report('preliminary TREE + signed cycles through 16',float(cost))
    go('cycles-tail',cycle,['--cut','18','--limit','54','--tail-only']+q)
    go('bridges',bridge,['--cut','5']+q[:2])
    if args.quick:
        return
    for start in (0,6,12,18):
        go('branch-'+str(start),branch,['--start',str(start),'--stop',str(start+6)]+q)
    report('three-leg cache',len(memory[0]),len(memory[1]))
    for entries in memory:
        entries.clear()
    gc.collect()
    go('cycles-explicit18',cycle,['--cut','18','--limit','54','--only-perimeter','18','--short-only']+q)
    verify(data,out,state,rec['onsite_exact'])
    report('PASS base only')
if __name__=='__main__':
    main()
