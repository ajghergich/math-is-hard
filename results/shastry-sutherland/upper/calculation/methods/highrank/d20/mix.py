"""Use directed products of existing smaller blocks for the 80 costly groups."""
import argparse,json,sys,math,hashlib,re
from itertools import combinations
from functools import lru_cache
from pathlib import Path
from light import HARD
from reader import ordinary,load,parse,sha,S,masks,pairs
from k12_rows import shape,near
ROOT=Path(__file__).resolve().parent
REFERENCE=ROOT.parent/'flex/runs/d12/a12/checked/minimum-fit.json'
assert sha(REFERENCE)=='f2478f6a4c7157547116c6799989ea6ca255e124602f25574a5061b38a38bf26'
if not __debug__:raise RuntimeError('enable assertions')
DIR=((0,1),(0,3))
SCHEMA=[(i,t,tuple(a[:-4])) for tag,i,t,*a in load(REFERENCE) if tag=='GROUP']
assert len(SCHEMA)==489
INDEX={m:i for i,t,m in SCHEMA}
assert len(INDEX)==489
BAD=31<<58
def times(vals):
    assert vals and all(type(x)==int and x>0 for x in vals)
    den=S**(len(vals)-1)
    return (math.prod(vals)+den-1)//den
def anchors(points,labels):
    x0=min(x for x,y in points)
    y0=min(y for x,y in points)
    return tuple(sorted((x-x0,y-y0,l) for (x,y),l in zip(points,labels)))
STENCIL={}
for i,t,ms in SCHEMA:
    pos=shape(t,ms)
    key=anchors(pos,ms)
    assert key not in STENCIL
    STENCIL[key]=i
def group(idx,records,links,O,stamp):
    _,kind,ms=SCHEMA[idx]
    assert kind in (4,6,7)
    pos=shape(kind,ms)
    V=frozenset(range(len(ms)))
    I={p:i for i,p in enumerate(pos)}
    E=[]
    ext=[]
    for i,(p,m) in enumerate(zip(pos,ms)):
        for j in range(4):
            if not m>>j&1:continue
            y=near(p,j)
            if y not in I:ext.append((i,j))
            elif j>=2:E.append((i,I[y],j))
    assert len(ext) in (2,3)
    # A fragment stores its sweep costs, pair endpoint identities, and any usable ports.
    frag={}
    edges={}
    for e,(a,b,d) in enumerate(E):
        k=(ms[a],ms[b],d-2)
        obj=links[k]
        F=frozenset((a,b))
        edges[F]=e
        frag[F]=(O[k],obj,{})
    for n in (1,4,5):
        if n>=len(V):continue
        for c in combinations(range(len(V)),n):
            pts=[pos[i] for i in c]
            key=anchors(pts,[ms[i] for i in c])
            k=STENCIL.get(key)
            if k is None or k not in records:continue
            obj=records[k]
            _,t,mm=SCHEMA[k]
            px=shape(t,mm)
            dx=min(x for x,y in pts)-min(x for x,y in px)
            dy=min(y for x,y in pts)-min(y for x,y in px)
            slots=[I[x+dx,y+dy] for x,y in px]
            assert set(slots)==set(c) and [ms[i] for i in slots]==list(mm)
            ports={(slots[i],d):q for i,d,v,*q in obj['ports']}
            frag[frozenset(c)]=(O[mm[0]] if n==1 else obj['ordinary'],obj,ports)
    def partitions(remaining):
        if not remaining:
            yield ()
            return
        k=min(remaining)
        for f in frag:
            if k in f and f<=remaining:
                for p in partitions(remaining-f):yield (f,)+p
    def dag(partition,side):
        owner={i:k for k,f in enumerate(partition) for i in f}
        assert set(owner)==V and sum(map(len,partition))==len(V)
        todo=set(owner.values())
        arcs=set()
        for i,j,d in E:
            a,b=owner[i],owner[j]
            if a!=b:arcs.add((a,b) if d not in side else (b,a))
        while todo:
            avail=todo-{b for a,b in arcs if a in todo}
            if not avail:return False
            todo-=avail
        return True
    result=dict(index=idx,kind=kind,masks=list(ms),ordinary=[],raw=[],modified=[],ports=[],name='group',**stamp)
    ports={}
    for a,d in ext:
        lower=list(ms);lower[a]^=1<<d
        v=[0,0] if lower[a].bit_count()==1 else INDEX[tuple(lower)]
        if isinstance(v,int):assert SCHEMA[v][1]==kind
        ports[a,d]=[a,d,v]+[BAD]*10
    for s,side in enumerate(DIR):
        combos=[p for p in partitions(V) if dag(p,side)]
        assert combos
        def ordinary_product(p):
            return times([frag[f][0][s] for f in p])
        result['ordinary'].append(min(map(ordinary_product,combos)))
        def weight(p,f,c):
            return times([c]+[frag[u][0][s] for u in p if u!=f])
        for mode in ('raw','modified'):
            # Pay each unmatched link with its own directed collapse.
            link={f:min(weight(p,f,frag[f][1][mode][s]) for p in combos if f in p) for f in edges}
            def derivative(p):
                inner=sum(weight(p,f,frag[f][1][mode][s+2*(f in edges)]) for f in p)
                cross=sum(v for e,v in link.items() if not any(e<=f for f in p))
                return inner+cross
            result[mode].append(min(map(derivative,combos)))
        for x,port in ports.items():
            for h in range(s,10,2):
                values=[weight(p,f,frag[f][2][x][h]) for p in combos for f in p if x in frag[f][2] and frag[f][2][x][h]!=BAD]
                singleton=frag[frozenset([x[0]])][2][x][h]
                assert bool(values)==(singleton!=BAD)
                if values:
                    port[3+h]=min(values)
                    assert 0<port[3+h]<BAD
    result['ports']=list(ports.values())
    return result

def assemble(path,meta,O,groups,contacts,controls):
    stamp=dict(state=meta['state_sha256'],coeff=meta['coeff_sha256'],g=meta['g'])
    records={};links={}
    def read(f):
        print('input',f,sha(f))
        for line in f.read_text().splitlines():
            row=parse(line)
            assert all(row[k]==v for k,v in stamp.items())
            if row['name']=='group':
                i=row['index'];_,t,ms=SCHEMA[i]
                assert list(ms)==row['masks'] and t==row['kind']
            yield row
    for name in groups+contacts:
        for row in read(path/name):
            if row['name']=='group':
                i=row['index'];assert i not in records
                records[i]=row
            else:
                k=tuple(row['pair'])
                assert row['name']=='pair' and k not in links
                links[k]=row
    assert set(links)==pairs and set(records)|set(HARD)==set(range(489))
    measured={k:records.pop(k) for k in HARD if k in records}
    use={}
    for name in controls:
        for row in read(path/name):
            i=row['index']
            if i in HARD:
                if i in use:assert use[i]==row
                use[i]=row
            else:assert records[i]==row
    out={}
    ratios=[]
    for i in sorted(HARD,key=lambda k:(len(SCHEMA[k][2]),k)):
        if i in use:row=use[i]
        else:row=group(i,records,links,O,stamp)
        records[i]=out[i]=row
        if i in measured:
            ratios.append([min(y/x for y,x in zip(row[m],measured[i][m])) for m in ('ordinary','modified')])
    assert set(records)==set(range(489)) and len(out)==80
    print('direct',len(use),'compositional',len(out)-len(use))
    if ratios:
        for tag,idx in [('ordinary',0),('modified',1)]:
            vals=sorted(x[idx] for x in ratios)
            print(tag,'smaller ratio min median max',vals[0],vals[len(vals)//2],vals[-1])
    return [out[i] for i in sorted(out)]

def emit(out,rows):
    with out.open('x') as f:
        for r in rows:print(json.dumps(r,separators=(',',':'),allow_nan=False),file=f)
    print('wrote',out,sha(out))
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('d',type=int,choices=(12,15,17,20))
    a.add_argument('label')
    a.add_argument('--groups',nargs='+',default=['light.jsonl'])
    a.add_argument('--pairs',nargs='+',default=['low.jsonl','high.jsonl'])
    a.add_argument('--controls',nargs='*',default=['controls.jsonl'])
    a.add_argument('--caps',default='caps44.npz')
    a.add_argument('--out',default='hard.jsonl')
    x=a.parse_args()
    assert all(re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*',v) for v in (x.label,*x.groups,*x.pairs,*x.controls,x.caps,x.out))
    work=ROOT if x.d==20 else ROOT.parent/('flex' if x.d==12 else 'd15')
    path=work/'runs'/('d%d'%x.d)/x.label
    state=ROOT.parents[2]/'ordinary'/('portable' if x.d==12 else 'd%d'%x.d)/x.label
    info,O=ordinary(state,path/'ordinary-manifest.json',state/x.caps)
    rows=assemble(path,info,O,x.groups,x.pairs,x.controls)
    emit((path if x.d==20 else ROOT)/x.out,rows)
