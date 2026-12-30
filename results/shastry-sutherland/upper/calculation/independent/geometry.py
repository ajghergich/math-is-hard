"""Independent walk and profile enumerations for the G20 supplement."""
from itertools import product,permutations
from collections import defaultdict,Counter
from fractions import Fraction as Q
from pathlib import Path
from ast import literal_eval
from math import prod,isfinite
from hashlib import sha256
from array import array
from zipfile import ZipFile
import json,re,sys
assert __debug__ and sys.byteorder=='little'
root=(0,0)
delta=((-1,0),(0,-1),(1,0),(0,1))
def step(p,k):return tuple(a+b for a,b in zip(p,delta[k]))
def opposite(w):return tuple(d^2 for d in w[::-1])
def log(src,prefix):return [s for s in Path(src).read_text().splitlines() if s.startswith(prefix)]
# Generate in increasing length order, allowing a final return to the starting site.
walks=defaultdict(list)
rings=defaultdict(list)
arr=[((),root,frozenset())]
for n in range(1,11):
    nxt=[]
    for w,last,visited in arr:
        seen=visited|{last}
        for k in range(4):
            q=step(last,k)
            if q==root and n>=4:
                rings[n].append(w+(k,))
            if q in seen:continue
            walks[n].append((w+(k,),q,seen))
            if n<10:nxt.append((w+(k,),q,seen))
    arr=nxt
assert [len(walks[n]) for n in range(1,8)]==[4,12,36,100,284,780,2172]
assert [len(rings[n]) for n in [4,6,8,10]]==[8,24,112,560]
lobes=Counter()
for n,loops in rings.items():
    for a in loops:
        if a[0]<(a[-1]^2):
            for j in set(range(4))-{a[0],a[-1]^2}:
                lobes[(a[0],a[-1]^2,j),a]+=1
measured=Counter()
for name in ['012','013','021','023','031','032','120','123','130','132','230','231']:
    doc=json.loads(Path('tailgain/lobes/'+name+'.json').read_text())
    assert doc['legs']==list(map(int,name))
    for word,values in doc['short'].items():
        assert len(values)==4 and all(x>0 and isfinite(x) for x in values)
        measured[tuple(doc['legs']),tuple(map(int,word))]+=1
assert measured==lobes and len(lobes)==704
print('lobe words',Counter(len(w) for leg,w in measured))
# Form cores by joining endpoint buckets, without extracting subpaths from polygons.
def arms():
    bins=defaultdict(lambda:defaultdict(list))
    for n,row in walks.items():
        for w,q,V in row:
            if q>root and abs(q[0])+abs(q[1])<=5:
                bins[q][n].append((w,V-{root}))
    log8={h:int(c) for _,_,_,h,_,_,c in map(str.split,log('lead/upper20.log','exact-summand 8 '))}
    assert len(log8)==480
    for per,through in [(8,14),(10,20)]:
        cfg=0;cores=0
        counts=Counter()
        for q,T in bins.items():
            for n in range(1,per//2+1):
                m=per-n
                for (a,A),(b,B) in product(T[n],T[m]):
                    if A&B or (n==m and a>=b):continue
                    cores+=1
                    blocked=A|B
                    ports={(i,j):0 for i in set(range(4))-{a[0],b[0]} for j in set(range(4))-{a[-1],b[-1]}
                           if delta[i] not in blocked|{q} and step(q,j^2) not in blocked|{root}}
                    cfg+=len(ports)
                    for k in range(m,through-per+1,2):
                        for c,C in T[k]:
                            if C&blocked or (k==m and c<=b):continue
                            ports[c[0],c[-1]]+=1
                            counts[k+per]+=1
                    if per==8:
                        # The recorded digest includes repr(frozenset(...)), so allow
                        # any order of precisely the required six interior vertices.
                        for (i,j),count in ports.items():
                            pre='('+repr(a)+', '+repr(b)+', '+repr(q)+', frozenset({'
                            end='}), '+str(i)+', '+str(j)+')'
                            for order in permutations(map(repr,blocked)):
                                h=sha256((pre+', '.join(order)+end).encode()).hexdigest()
                                if h in log8:
                                    assert log8.pop(h)==count
                                    break
                            else:raise AssertionError((a,b,q,i,j))
        print('theta',per,'cores',cores,'port assignments',cfg,'continuations',sorted(counts.items()))
        if per==8:assert not log8 and cfg==480 and sum(counts.values())==76
        else:assert (cores,cfg)==(1260,3062) and counts=={16:22,17:420,18:2058,19:8440,20:19040}
arms()
# Test both sweeps by inspecting the signed increments, including the two external wires.
def eligible(w,sign):
    inc=[delta[k][0]+sign*delta[k][1] for k in w]
    if inc[0]!=inc[-1] or sum(inc[1:-1])*inc[0]>=0:return True
    return all(u==-v for u,v in zip(inc,inc[1:]))
ref={}
for n in range(3,7):
    for w in [w for w,_,_ in walks[n+1]]+rings[n+1]:
        if w>=opposite(w):continue
        allow=[eligible(w,s) for s in (-1,1)]
        if any(allow):ref[w]=allow
rows=[json.loads(s) for s in Path('methods/highrank/d20/frontier/chain6.jsonl').read_text().splitlines()]
assert len(rows)==len(ref)==1664 and set(tuple(r[0]) for r in rows)==set(ref)
assert all(len(r)==7 and min(r[1:])>0 and all(type(x)==int for x in r[1:]) for r in rows)
print('path census',sorted(Counter(len(w)-1 for w in ref).items()),'fallback orientations',sum(not all(t) for t in ref.values()))
assert sum(not all(t) for t in ref.values())==408
def incidence(e):
    graph=defaultdict(dict)
    for x,y,d in e:
        assert d in (2,3)
        a=(x,y)
        b=step(a,d)
        graph[a][b]=d
        graph[b][a]=d^2
    return graph
count=slots=paths=0
for edges in json.loads(Path('../test6785/lead/near-edges.json').read_text()):
    adj=incidence(edges)
    if len(edges)<len(adj)+2:continue
    count+=1;slots+=len(adj)
    used=set()
    for a,nb in adj.items():
        if len(nb)!=2:continue
        for y in nb:
            word=[adj[y][a]];pts=[];v=a
            while len(adj[v])==2 and len(pts)<6 and v not in pts:
                pts.append(v)
                x,=set(adj[v])-{y}
                word.append(adj[v][x])
                if tuple(word) in ref:
                    k=tuple(pts)
                    assert k not in used and k[::-1] not in used
                    used.add(k)
                y,v=v,x
    paths+=len(used)
assert (count,2*slots,2*paths)==(513,10962,1744)
print('physical graph, site and chain occurrences',count,slots,paths)
# Rebuild the indexing of the radial block tables directly from the walks.
z=ZipFile('tailgain/blocks.npz')
def data(name):
    buf=z.read(name+'.npy')
    assert buf[:8]==b'\x93NUMPY\x01\x00'
    pos=10+int.from_bytes(buf[8:10],'little')
    meta=literal_eval(buf[10:pos].decode())
    assert meta['descr']=='<f8' and not meta['fortran_order']
    v=array('d',buf[pos:])
    assert len(v)==prod(meta['shape']) and all(isfinite(x) and x>=0 for x in v)
    return v
wtab=data('words')
bucket=defaultdict(lambda:[Q(0)]*5)
index=0
for length in range(1,8):
    # The stored first direction points back to the site before the first transfer.
    for w,q,_ in sorted(walks[length],key=lambda triple:(triple[0][0]^2,triple[0][1:])):
        x,y=(q[k]-delta[w[0]][k]+6 for k in (0,1))
        for spin in range(5):
            off=(((w[0]^2)*4+(w[-1]^2))*13+x)*13+y
            addr=(length-1)*4*4*13*13*5+5*off+spin
            val=wtab[index:index+5];index+=5
            if length!=3:assert val[-1]==0
            for k,num in enumerate(val):bucket[addr][k]+=Q(num)
assert index==len(wtab)==3388*25
for k,tag in enumerate(('u','d','f','h','cross')):
    stored=data(tag)
    offset=2*len(stored) if tag=='cross' else 0
    assert all(Q(stored[i-offset])>=row[k] for i,row in bucket.items() if offset<=i<offset+len(stored))
    print('verified upward primitive table',tag,len(stored))
for filename in ['lead/upper20.log','tailgain/build.log']:
    costs=[literal_eval(s[10:]) for s in log(filename,'path rows ')]
    vals,=log(filename,'lambda prefix mark cross ')
    vals=[Q(int(a),int(b)) for a,b in re.findall(r'Fraction\((\d+), (\d+)\)',vals)]
    assert len(vals)==20
    for s0 in range(5):
        rate,prefix,mark,cross=vals[s0::5]
        assert rate*Q(500,499)<1 and rate**6>=Q(costs[0][-1][s0])
        assert cross>=Q(costs[2][0][s0])
        assert all(Q(costs[0][n][s0])<=prefix*rate**n for n in range(7))
        assert all(Q(costs[1][n][s0])<=mark*n*rate**n for n in range(1,7))
    print('path rates',filename,'max b lambda',max(vals[:5])*Q(500,499))
