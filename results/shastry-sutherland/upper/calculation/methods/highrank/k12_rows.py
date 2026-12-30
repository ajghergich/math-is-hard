"""Validate the support and exact row labels on the K12 selected output."""
from pathlib import Path
from fractions import Fraction as Q
from math import ceil
from collections import Counter, defaultdict
import json, hashlib
if not __debug__:raise RuntimeError('enable assertions')

h=Path(__file__).resolve().parent
state=h.parents[1]/'allow/first-k12'
S=1<<60
g=Q(13563,20000)
cross=[[(1,0),(3,2),(3,0)],[(2,0),(3,1),(2,1)]]
expected=sorted((d,i,j,ceil(S*3*(g if q<2 else 1))) for d in (2,3)
                for q,(i,j) in enumerate(cross[d-2]))
masks=[m for m in range(16) if m.bit_count()>=2]
pairs={(m,n,a) for m in masks for n in masks for a in (0,1) if m&(4<<a) and n&(1<<a)}
def shape(t,ms):
    if t==1:return [(0,0)]
    assert t in (4,5,6,7)
    n=2 if t in (4,5) else 3
    c=[(i,0) for i in range(n)]+[(i,1) for i in reversed(range(n))]
    if t==7:c=[(y,x) for x,y in c]
    if t==5:
        y,=[near(p,k) for p,m in zip(c,ms) for k in range(4) if m&(1<<k) and near(p,k) not in c]
        c.append(y)
    return c
def near(p,k):
    x,y=((-1,0),(0,-1),(1,0),(0,1))[k]
    return p[0]+x,p[1]+y
def check(rows):
    assert Counter(x[0] for x in rows)==dict(CENTER=2,J=6,PAIR=98,GROUP=489,PORT=1088)
    assert [x[1] for x in rows if x[0]=='CENTER']==[2,3]
    assert [tuple(x[1:]) for x in rows if x[0]=='J']==expected
    assert len(pairs)==98 and {tuple(x[1:4]) for x in rows[8:106] if x[0]=='PAIR'}==pairs
    groups={};ids={};ports=defaultdict(dict)
    for row in rows:
        tag,*v=row
        assert all(type(z)==int and 0<=z for z in v)
        if tag=='GROUP':
            i,t,*q=v
            ms=tuple(q[:-4])
            assert all(m in masks for m in ms)
            assert i==len(groups) and ms not in ids and len(ms)==min(t,6)
            assert min(q[-4:])>0
            groups[i]=(t,ms)
            ids[ms]=i
        if tag=='PORT':
            j,p,k,*z=v
            assert i==j and (p,k) not in ports[j] and len(z)==12 and min(z[2:])>0
            valid={bond[0 if k>1 else 1] for bond in cross[k%2]}
            for a in range(4):
                assert all((z[4+2*a+s]!=(31<<58))==(a in valid) for s in (0,1))
            ports[j][p,k]=z
        if tag=='PAIR':assert len(v)==9 and min(v[-6:])>0
    assert set(groups)==set(ports)==set(range(489))
    assert {ms[0] for t,ms in groups.values() if t==1}==set(masks)
    category=Counter()
    for i,(t,ms) in groups.items():
        c=shape(t,ms)
        assert len(c)==len(set(c))==len(ms)
        todo=set()
        for p,(x,m) in enumerate(zip(c,ms)):
            for k in range(4):
                if not m&(1<<k):continue
                y=near(x,k)
                if y in c:
                    assert ms[c.index(y)]&(1<<(k^2))
                    continue
                todo.add((p,k))
                sub=list(ms)
                sub[p]^=1<<k
                v=ports[i][p,k][:2]
                if sub[p].bit_count()==1:
                    assert v==[0,0]
                    category['zero']+=1
                elif tuple(sub) in ids:
                    assert groups[ids[tuple(sub)]][0]==t and min(v)>0
                    category['lower']+=1
                else:
                    assert len(ports[i])==1 and t in (4,6,7) and min(v)>0
                    category['closed']+=1
        assert todo==set(ports[i])
    assert category==dict(zero=36,lower=1004,closed=48)
    return category

def signed(meta):
    log=[json.loads(line) for line in (state/'local.log').read_text().splitlines() if line.startswith('{')]
    cfg,=[r for r in log if r['stage']=='coverage configuration']
    base,=[r for r in log if r['stage']=='verified local reference and responses']
    assert cfg['state_sha256']==meta['state']==json.loads((state/'state.json').read_text())['state_sha256']
    assert g==Q(cfg['coupling'])==Q(meta['g'])==Q(base['g'])
    for name in ('horizontal','vertical'):
        u,v=map(Q,base[name])
        assert Q(-21,100)<u<=v<Q(-19,100)
        print(name,base[name])
    assert not meta['native']

if __name__=='__main__':
    path=h/'checked2/minimum-fit.json'
    rows=json.loads(path.read_text())
    signed(json.loads(path.with_name('minimum-meta.json').read_text()))
    print('selected',hashlib.sha256(path.read_bytes()).hexdigest())
    print('ports',check(rows))
    for tag in ('J','PORT'):
        k=next(i for i,x in enumerate(rows) if x[0]==tag)
        test=rows.copy()
        test[k]=rows[k].copy()
        test[k][4 if tag=='J' else 3]^=1
        try:check(test)
        except (AssertionError,KeyError):print('rejected changed',tag)
        else:raise AssertionError('accepted invalid row')
