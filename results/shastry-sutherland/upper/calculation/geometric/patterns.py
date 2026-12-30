"""Check the physical groups, acyclic-sweep criterion and all overlaps of corrected keys."""
import itertools
from invoices import R, read, sha, bad
src=R.parent/'sprint6785-20261229/candidate/run.py'
assert sha(src)=='8bc7f1c80bfcecf55df01d912b3cf7b36926af406b7e67de7a11ea925d8dcfd8'
a=src.read_text()
ctx={}
exec(a[a.index('from hashlib import sha256'):a.index('"""Positive transfer with a projected')].replace('U=np.uint64','U=int'),ctx)
rates=ctx['rates']
data=read(R/'methods/highrank/d20/runs/d20/g20/patched/minimum-fit.json')
D=((-1,0),(0,-1),(1,0),(0,1))
masks=[i for i in range(16) if bin(i).count('1')>=2]
def step(z,k):return z[0]+D[k][0],z[1]+D[k][1]
def sides(group):
    wires=set()
    for z,m in group.items():
        assert m in masks
        for k in range(4):
            y=step(z,k)
            if y in group:assert (group[y]>>(k^2)&1)==(m>>k&1)
            elif m>>k&1:wires.add((z,k))
    return wires
def check(group):
    wires=sides(group)
    for t in [1,-1]:
        score=lambda z:z[0]+t*z[1]
        outputs={(z,k) for z,k in wires if score(step(z,k))>score(z)}
        for (u,_),(v,_) in itertools.product(wires-outputs,outputs):
            assert score(u)<=score(v)+1
            if score(u)==score(v)+1:
                layer={z for z in group if score(v)<=score(z)<=score(u)}
                seen={u}
                for i in range(len(group)):
                    seen|={step(z,k) for z in seen for k in range(4)}&layer
                assert v in seen
    return wires
def coords(w):
    return [(i,0) for i in range(w)]+[(i,1) for i in reversed(range(w))]
def verify_cycle(group):
    path=coords(len(group)//2)
    for z,y in zip(path,path[1:]+path[:1]):
        assert group[z]>>D.index((y[0]-z[0],y[1]-z[1]))&1
def force(key):
    for bottom in itertools.product(*[([i//16] if i//16 else [5,7]) for i in key]):
        top=[i%16 for i in key]
        g=dict(zip(coords(len(key)),list(bottom)+top[::-1]))
        assert 1<=len(check(g))<=2
        verify_cycle(g)
        yield g
forced=[g for key in rates for g in force(key)]
assert len(forced)==92
patterns=0
for i in masks:
    check({(0,0):i})
for row in data:
    if row[0]=='PAIR':
        x,y,k=row[1:4]
        check({(0,0):x,D[k+2]:y})
        patterns+=1
assert patterns==98
faces=0
for a,b,c,d in itertools.product((12,13,14,15),(9,11,13,15),(3,7,11,15),(6,7,14,15)):
    group=dict(zip(coords(2),(a,b,c,d)))
    verify_cycle(group)
    wires=check(group)
    if 1<=len(wires)<=3:faces+=1
assert faces==92
tested=compatible=parallel=0
for left,right in itertools.product(forced,repeat=2):
    for dx in range(1-len(right)//2,len(left)//2):
        for dy in [-1,0,1]:
            tested+=1
            other={(x+dx,y+dy):m for (x,y),m in right.items()}
            common=left.keys()&other.keys()
            assert common
            if any(left[x]!=other[x] for x in common):continue
            joined={**left,**other}
            if any(y in joined and (joined[y]>>(k^2)&1)!=(m>>k&1) for x,m in joined.items() for k in range(4) for y in [step(x,k)]):continue
            compatible+=1
            if len(common)<min(len(left),len(right)):
                parallel+=1
                assert len(joined)<=11 and not sides(joined)
bad(check,{(0,0):12,(0,1):12})
bad(verify_cycle,dict(zip(coords(2),(9,9,3,6))))
print('PASS two directed orderings for 11 singles, 98 pairs, 92 band faces and all 92 forced patterns')
print('overlap placements',tested,'compatible',compatible,'nonnested',parallel,'zero nonnested unions with a free port')
print('PASS malformed incident pair and broken perimeter rejected')
