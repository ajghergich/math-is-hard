"""Compute ordinary and response bounds, or all marks on selected hard groups."""
import argparse,sys,json,re,time,gc,inspect
from pathlib import Path
from stream_groups import streamed
from build20 import ROOT,generate
from light import HARD
PILOT=(90,473,488)
LEAD=(238,253,307,315,317,337,338,343)
SECOND=(474,475,476)
TAIL=(196,89,14,164)
def subset(spec):
    defaults=list(LEAD+SECOND+TAIL)+sorted(set(HARD)-set(LEAD+SECOND+TAIL+PILOT))
    assert len(defaults)==77
    if spec=='all':return defaults
    if spec=='lead8':return list(LEAD)
    if spec=='lead12':return list(LEAD+SECOND)
    if spec=='pilot':return list(PILOT)
    ids=list(map(int,spec.split(',')))
    assert set(ids)<=set(HARD) and len(ids)==len(set(ids))
    return ids

def ordinary_source(text):
    # Retain exactly the ordinary, response and vacuum parts of the direct routine.
    i=text.index('def occurrence(')
    j=text.index('    Y,g,b,R,M=out(-1)',i)
    k=text.index('    ports=[]',j)
    l=text.index('        sp=[31<<58]*8',k)
    result=text[i:j]+text[k:l]+'''        ports.append([p,k,v,*prices(resp)])
    return dict(index=i,kind=t,masks=ms,ordinary=prices(plain),ports=ports)
'''
    assert result.count('out(None)')==1 and 'out(-1)' not in result and 'spin' not in result
    return compile(result,'partial#ordinary','exec')

def compare(result,reference):
    assert result['index']==reference['index'] and result['kind']==reference['kind']
    assert list(result['masks'])==reference['masks']
    old={(p,j):z for p,j,*z in reference['ports']}
    x=list(result['ordinary'])
    y=list(reference['ordinary'])
    for p,j,v,*w in result['ports']:
        z=old.pop((p,j))
        assert z[0]==v
        x.extend(w);y.extend(z[1:1+len(w)])
    assert not old and len(x)==len(y)
    dev=max(abs(u-v)/max(1,u,v) for u,v in zip(x,y))
    assert all(10**6*abs(u-v)<=max(65536*10**6,u,v) for u,v in zip(x,y)),(result,reference)
    return dev

def go(a):
    generate()
    import binding
    sys.path.insert(0,str(ROOT))
    import kernel
    assert Path(kernel.__file__).resolve()==ROOT/'kernel.py'
    exec(compile(streamed(kernel.source()),'kernel#row_tiles','exec'),vars(kernel))
    import groups
    assert Path(groups.__file__).resolve()==ROOT/'groups.py'
    assert groups.og is binding.og and groups.HERE==binding.HERE and groups.kernel is kernel
    namespace=dict(vars(groups))
    exec(ordinary_source(inspect.getsource(groups)),namespace)
    routine=groups.occurrence if a.mode=='full' else namespace['occurrence']
    label='group' if a.mode=='full' else 'ordinary_response'
    note=groups.note
    path=groups.HERE/a.output
    assert path.parent==groups.HERE and re.fullmatch(r'[A-Za-z0-9_-]+\.jsonl',path.name) and not path.exists()
    control=groups.HERE/'controls.jsonl'
    check={r['index']:r for r in map(json.loads,control.read_text().splitlines())}
    assert len(check)==24 and all(i in check for i in PILOT)
    dev=groups.Runtime(a.cache)
    dev.upgrade=(a.mode=='full')
    dev.tests=groups.defaultdict(list)
    dev.xpeak=0.
    if dev.upgrade:dev.basis=groups.og.basis()
    groups.crosscheck(dev)
    # The pilot comparison does not supply any replacement. Keep the old direct rows.
    ids=subset(a.ids or ('lead12' if dev.upgrade else 'all'))
    if a.compare:
        for i in (90,473):
            z=namespace['occurrence'](dev,i)
            note('partial control',i,'largest relative difference',compare(z,check[i]))
    done=[]
    with path.open('x') as f:
        for i in ids:
            if done and a.seconds and time.monotonic()-T0>=a.seconds:
                note('soft stop before',i,'remaining',ids[len(done):])
                break
            start=time.monotonic()
            z=routine(dev,i)
            if i in PILOT:note('requested pilot',i,'largest relative difference',compare(z,check[i]))
            obj=groups.summary(dev,label,z)
            print(json.dumps(obj,separators=(',',':'),allow_nan=False),file=f,flush=True)
            done.append(i)
            note('partial',label,i,len(done),'of',len(ids),'seconds',round(time.monotonic()-start,3),'O',z['ordinary'])
            dev.clear()
            gc.collect()
    assert done and done==ids[:len(done)]
    note('verified prefix',done,'all requested',done==ids,'digest',groups.state.digest(path))

if __name__=='__main__':
    T0=time.monotonic()
    if sys.argv[1:]==['--static']:
        ordinary_source((ROOT/'groups.py').read_text())
        for a in ('all','lead8','lead12','pilot','14,89,164,196'):assert set(subset(a))<=set(HARD)
        print('ordinary source compiled, 77 new candidates, 11 full lead candidates')
        raise SystemExit
    p=argparse.ArgumentParser()
    p.add_argument('d',type=int,choices=[20])
    p.add_argument('label')
    p.add_argument('output')
    p.add_argument('--mode',choices=['ordinary','full'],default='ordinary')
    p.add_argument('--ids')
    p.add_argument('--compare',action='store_true')
    p.add_argument('--cache',type=int,default=16)
    p.add_argument('--seconds',type=int)
    a=p.parse_args()
    assert not a.seconds or a.seconds>=1
    go(a)
