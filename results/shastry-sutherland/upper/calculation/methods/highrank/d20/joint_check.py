"""Reconstruct group geometry and the exact signed endpoint ledger from the joint log."""
from fractions import Fraction as Q
from pathlib import Path
from copy import deepcopy
import hashlib,json,argparse,re,math
if not __debug__:raise RuntimeError('enable assertions')
H=Path(__file__).resolve().parent
P=H.parents[2]
WD=H/'runs/d20/g20'
state='25834bfce345d71c7a6c66c3a3c1cc96cf4e5531ac3529728ae43051ef89e780'
g=Q(3389,5000);beta=Q(500,499)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def unique(items):
    z=dict(items)
    assert len(items)==len(z)
    return z
def decode(t):return json.loads(t,object_pairs_hook=unique)
def rows(f):return list(map(decode,f.read_text().splitlines()))
def inputs():
    assert sha(H/'joint20.py')=='122bed3c1106fcdd317fd8e8cba9a4326faa144c5f38b9e526e5e0e971664e2f'
    assert sha(WD/'ordinary-manifest.json')=='6b698e3a0f817a22ea1fce402ce4ccd46af07bcd19b7ee7bbf0b1de8ceacb13a'
    assert sha(WD/'branches.jsonl')=='d54a98ed1baf74f849b20100a8b735454eddd2cd057744a11373486116aea121'
    assert sha(WD/'or.jsonl')=='fb306cb02283e664c4d14584581f1690b0f08ddbae78cb7a8fea16c4e60d7be0'
    log=P/'allow/first-g20/local.log'
    assert sha(log)=='a49ddc504af21f9a1eca5085700447bf33882348f13497ae90af4e39a2a7aab6'
    records=[decode(t) for t in log.read_text().splitlines() if t.startswith('{')]
    ref,=[v for v in records if v['stage']=='verified local reference and responses']
    config,=[v for v in records if v['stage']=='coverage configuration']
    assert config['state_sha256']==state and Q(ref['g'])==g
    main=decode((WD/'ordinary-manifest.json').read_text())
    assert main['state_sha256']==state and Q(main['g'])==g and main['js']=='01110210'
    fixed=dict(state=state,coeff=main['coeff_sha256'],g=str(g))
    orows={r['index']:r for r in rows(WD/'or.jsonl')}
    assert len(orows)==77
    source=P.parent/'test6785/lead/near-edges.json'
    assert sha(source)=='30331524b0374ad6400cc7d5e0efc2749836e4027ceecc113d4ac5ea3b140aaa'
    keys=[]
    for t in decode(source.read_text()):
        q={(x,y) for x,y,d in t}|{(x+(d==2),y+(d==3)) for x,y,d in t}
        if len(t)>len(q)+1:keys.append(sorted(t))
    keys.sort()
    assert len(keys)==513 and hashlib.sha256(json.dumps(keys,separators=(',',':')).encode()).hexdigest()=='a6f93c204c3e6feb4c5888fb3d7428f0e13e89485fa9f04678a936230aef9bfc'
    return ref,fixed,orows,keys
def inspect(z,group,data):
    ref,fixed,known,keys=data
    i=z['index'];a=z['case']
    assert {51:14,59:164,73:89,304:196}[a]==i==group['index']
    y=known[i]
    assert all(q[k]==v for q in (z,group,y) for k,v in fixed.items())
    assert y['name']=='ordinary_response' and group['name']=='group'
    assert all(group[k]==y[k] for k in ('kind','masks','ordinary'))
    assert sorted(v[:5] for v in group['ports'])==sorted(y['ports'])
    assert keys[a]==z['shape'] and len(keys[a])==11
    vertices={(x,y):0 for x in range(3) for y in range(3)}
    for x,h,d in keys[a]:
        vertices[x,h]+=1<<d
        vertices[x+(d==2),h+(d==3)]+=1<<(d^2)
    assert sorted(v.bit_count() for v in vertices.values())==[2]*5+[3]*4
    # Recover the unique edge of the box formed by the three straight-tail sites.
    sides=[]
    for axis in (0,1):
        for t in (0,2):
            side=[u for u in vertices if u[axis]==t]
            if all(vertices[u].bit_count()==2 for u in side):sides.append((axis,t))
    (axis,t),=sides
    d=axis+2*(t==2)
    assert y['kind']==7-axis
    assert len(y['ports'])==2 and all(u[1]==d for u in y['ports'])
    start=1 if t==0 else 0
    order=[(start,0),(start,1),(start,2),(start+1,2),(start+1,1),(start+1,0)]
    if axis:order=[(w,r) for r,w in order]
    assert [vertices[p] for p in order]==y['masks']
    coeff=[(1,0,g),(3,2,g),(3,0,Q(1))] if not axis else [(2,0,g),(3,1,g),(2,1,Q(1))]
    center=ref['vertical' if axis else 'horizontal']
    required={'base':(Q(1),Q(0)),'tail':(Q(1),Q(0))}
    for j in (0,1):
        required['vacuum'+str(j)]=(-Q(1),Q(0))
        required['center'+str(j)]=(None,Q(float(1e-9)))
        for l,r,q in coeff:
            if t==0:l,r=r,l
            required['spin%d.%d.%d'%(j,l,r)]=(3*q,Q(float(1e-14)))
    w,wr=map(Q,z['ordinary'])
    assert 0<wr<1 and abs(w)<1
    u=v=Q(0)
    for name,x,r,c,e in z['terms']:
        f,h=required.pop(name)
        assert all(math.isfinite(t0) for t0 in (x,r,c,e))
        x,r,c,e=map(Q,(x,r,c,e))
        assert 0<r<1 and abs(x)<1 and e==h
        if f is None:
            assert (w,wr)==(x,r)
            assert max(abs(c+Q(v0)) for v0 in center)<=e
        else:assert abs(c-f)<=e
        u+=x*c;v+=r*(abs(c)+e)+abs(x)*e
    assert not required and [str(u),str(v)]==z['derivative'] and 0<v<1
    return [9*beta**8*(abs(w)+wr),beta**9*(abs(u)+v)]
def checkrun(o):
    fixed=inputs()
    f=WD/(o.name+'.jsonl');j=WD/(o.name+'-signed.jsonl')
    gs=rows(f);qs=rows(j)
    assert len(gs)==len(qs) and gs and len(gs)<=4
    assert len(set(t['case'] for t in qs))==len(qs)
    log=o.log.read_text().splitlines()
    assert [x for x in log if x.startswith('exit ')]==['exit 0']
    stamp='verified delivered prefix '+sha(f)+' '+sha(j)+' '
    assert any(x.startswith(stamp) for x in log)
    assert all(any(x.startswith('theta closure '+str(i)+' ') and 'signed controls passed' in x for x in log) for i in (254,261,329,336))
    fees={z['case']:inspect(z,r,fixed) for r,z in zip(gs,qs)}
    for what in ('grid','charge','derivative','ordinary','term'):
        z=deepcopy(qs[-1])
        if what=='grid':z['shape'][0][0]+=1
        elif what=='charge':z['terms'][-1][3]*=-1
        elif what=='term':z['terms'].pop(0)
        else:z[what][1]=str(Q(z[what][1])*Q(99,100))
        try:inspect(z,gs[-1],fixed)
        except (AssertionError,KeyError):pass
        else:raise AssertionError('accepted broken '+what)
    print('inputs',sha(o.log),sha(f),sha(j))
    for k,item in sorted(fees.items()):print('unsigned',k,*(float(u*10**6) for u in item))
    print('new direct-only total',*(float(sum(y)*10**6) for y in zip(*fees.values())))
    if o.merge:
        extra={int(i):list(map(Q,v)) for i,v in decode(o.merge.read_text()).items()}
        assert all(0<=i<513 and len(v)==2 and min(v)>=0 for i,v in extra.items())
        print('other direct prices are conditional on their own checks',sha(o.merge))
        for i,w in extra.items():fees[i]=list(map(min,w,fees.get(i,w)))
    if o.save:
        assert re.fullmatch('[A-Za-z0-9_-]+',o.save)
        file=H/(o.save+'.json')
        obj={str(i):list(map(str,w)) for i,w in sorted(fees.items())}
        with file.open('x') as h:json.dump(obj,h,separators=(',',':'))
        assert decode(file.read_text())==obj
        print('saved',file,len(fees),sha(file))
    print('PASS signed terms, base and tail geometry, coefficients, radii, rejected five corruptions')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('name')
    p.add_argument('--log',type=Path,required=True)
    p.add_argument('--merge',type=Path)
    p.add_argument('--save')
    a=p.parse_args()
    assert re.fullmatch('[A-Za-z0-9_-]+',a.name)
    checkrun(a)
