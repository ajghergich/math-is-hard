"""Check the charged branches against a separate shape enumeration. Price each term in rationals."""
from itertools import product,combinations
from fractions import Fraction as Q
from collections import Counter
from pathlib import Path
from time import monotonic
import json,math,argparse,hashlib
if not __debug__:raise RuntimeError('enable assertions')
D=((-1,0),(0,-1),(1,0),(0,1))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def norm(X):
    a=min(x for x,y in X)
    b=min(y for x,y in X)
    return frozenset((x-a,y-b) for x,y in X)
def census():
    sets={frozenset({(0,0)})}
    answers=[]
    for n in range(2,9):
        sets={norm(t|{q}) for t in sets for x,y in t for a,b in D for q in [(x+a,y+b)] if q not in t}
        for t in sets:
            E=sorted(((x,y),w) for x,y in t for w in ((x+1,y),(x,y+1)) if w in t)
            for k in range(n+1,min(len(E),9)+1):
                for e in combinations(E,k):
                    c=Counter(v for pair in e for v in pair)
                    if len(c)!=n or min(c.values())<2:continue
                    connected={min(t)}
                    for _ in t:
                        for a,b in e:
                            if a in connected or b in connected:connected.update((a,b))
                    if connected==t:answers.append(e)
    assert len(answers)==24 and Counter(map(len,answers))=={7:2,8:2,9:20}
    return sorted(answers,key=lambda e:(len(e),e))
def validate(rows,graphs):
    assert len(rows)==24
    for i,(r,e) in enumerate(zip(rows,graphs,strict=True)):
        verts=sorted({p for t in e for p in t})
        assert r['stage']=='certified short branch' and r['index']==i and r['edges']==len(e)==len(verts)+1
        assert r['vertices']==len(verts) and list(map(tuple,r['sites']))==verts
        assert tuple(tuple(map(tuple,t)) for t in r['geometry'])==e
        masks=[]
        for p in verts:
            x,y=p
            masks.append(sum(1<<d for d,(a,b) in enumerate(D) if tuple(sorted((p,(x+a,y+b)))) in e))
        assert masks==r['masks']
        if 15 in masks:assert r['kind']=='bowtie'
        else:
            a,b=[p for p,m in zip(verts,masks) if m.bit_count()==3]
            assert (a,b) in e
            seen={a}
            for _ in verts:
                for v,w in e:
                    if (v,w)!=(a,b) and (v in seen or w in seen):seen.update((v,w))
            assert r['kind']==('theta' if b in seen else 'dumbbell')
        for tag,j in (('w',0),('d',2)):
            x,radius=map(Q,r['raw'][j:j+2])
            lo,hi=map(Q,r[tag])
            assert lo<=x-radius<x+radius<=hi

def price(r,s,down,up):
    b=1/(1-down)
    n=r['vertices']
    x,y=map(Q,r['w'])
    a,d=map(Q,r['d'])
    ratio=Q(1)
    used=set()
    for u,v in map(tuple,r['sites']):
        at={(u-i,v-j) for i,j in product((0,1),repeat=2)}
        k=len(at-used)
        used.update(at)
        assert 1<=k<=4
        lo=1-down+k*s/(1+up)**3
        hi=1+up-(4-k)*s*b**3
        assert 0<lo<=hi
        ratio/=lo if d>=0 else hi
    span=sum(max(p[i] for p in r['sites']) for i in range(2))+4
    return dict(rooted_positive_upper=max(0,y)*n*b**(n-1),rooted_negative_upper=max(0,-x)*n*b**(n-1),
                energy_upper=d*ratio,boundary_coefficient_upper=span*b**n*max(abs(a),abs(d)),
                energy_interval_radius_upper=(d-a)*b**n/2)
def upfloat(x):
    y=float(x)
    if Q(y)<x:y=math.nextafter(y,math.inf)
    assert Q(y)>=x
    return y
def run(p,down,up,out=None,local=None):
    tic=monotonic()
    assert 0<down<1 and 0<up<1
    meta,*z=[json.loads(line) for line in p.read_text().splitlines()]
    assert meta['stage']=='branch input' and Q(meta['a'])==1-Q(1,1<<24)
    src=p.parent/'ordinary-manifest.json'
    m=json.loads(src.read_text())
    assert sha(src)==meta['manifest'] and m['g']==meta['g']
    assert m['input_sha256']==meta['source_sha256'] and m['state_sha256']==meta['state_sha256']
    graphs=census()
    validate(z,graphs)
    bad=z.copy()
    bad[0]=dict(z[0],geometry=z[1]['geometry'])
    try:validate(bad,graphs)
    except AssertionError:print('rejected changed geometry')
    else:raise AssertionError('accepted wrong geometry')
    s=Q(meta['square'][0][0])
    assert 0<s<Q(1,20)
    print('input',sha(p),m['state_sha256'],m['g'],'q',down,up,'s',float(s))
    costs=[price(r,s,down,up) for r in z]
    print('total', {k:upfloat(sum(x[k] for x in costs)) for k in costs[0]})
    if out is None:return
    assert local is not None and not out.exists() and out.parent==p.parent
    logs=[json.loads(x) for x in local.read_text().splitlines() if x.startswith('{')]
    positive,=[r for r in logs if r['stage']=='exact positive local state']
    cfg,=[r for r in logs if r['stage']=='coverage configuration']
    assert cfg['role']=='local' and cfg['state_sha256']==meta['state_sha256']
    assert cfg['source_sha256']==positive['source_sha256']==meta['source_sha256']
    assert cfg['a']==positive['a']==meta['a'] and cfg['coupling']==meta['g']
    sq,=[r for r in logs if r['stage']=='validated projected square']
    for k,key in enumerate(('ordinary','derivative')):
        a,b=meta['square'][k]
        x,y=sq[key]
        assert max(a,x)<=min(b,y)
    out.mkdir()
    for j in range(0,24,6):
        budget={k:upfloat(sum(x[k] for x in costs[j:j+6])) for k in costs[0]}
        c=dict(stage='coverage configuration',role='branches',source_sha256=meta['source_sha256'],state_sha256=meta['state_sha256'],
               a=meta['a'],coupling=meta['g'],q_down=str(down),q_up=str(up),first_index=j,stop_index=j+6,total_classes=24,
               charged_source=sha(p),local_source=sha(local),square_lower=str(s))
        key='branch-%d'%j
        with (out/(key+'.log')).open('x') as f:
            for row in (positive,c,*z[j:j+6],dict(stage='short branch budget',start=j,stop=j+6,**budget)):
                print(json.dumps(row,allow_nan=False),file=f)
            print('Completed',key,monotonic()-tic,file=f)
    print('wrote',out)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('file',type=Path)
    p.add_argument('--down',type=Q,required=True)
    p.add_argument('--up',type=Q,required=True)
    p.add_argument('--local',type=Path)
    p.add_argument('--out',type=Path)
    a=p.parse_args()
    run(a.file,a.down,a.up,a.out,a.local)
