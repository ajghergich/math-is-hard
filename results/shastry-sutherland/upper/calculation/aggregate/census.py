"""Rank at least three with 8 to 17 cells. Both physical orientations.

Use only the combinatorial enumerator and the disjoint-group cover recurrence
from the archived calculation. Never rotate a weight. The source table must
justify every cap before the returned sums can support an upper bound.
"""
from fractions import Fraction as Q
from pathlib import Path
from time import monotonic
import numpy as np
import json,hashlib,resource,argparse
from wide import code,source,hashfile,S,up
BETA=Q(625,624)
G=Q(13563,20000)
COUNTS=[1927,6616,28942,100716,406185,1441676]
SMALL='a6f93c204c3e6feb4c5888fb3d7428f0e13e89485fa9f04678a936230aef9bfc'
T0=monotonic()
def note(*x):
    print(*x,'elapsed',round(monotonic()-T0,3),'peak',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
def environment():
    e=dict(np=np,note=note,Q=Q)
    exec(code[code.index('def restore_ports('):code.index('def orbits(')],e)
    return e
def witness(rows,reference,g=G):
    fmt={'CENTER':1,'J':1,'GROUP':4,'PAIR':6,'PORT':12}
    assert len(rows)==len(reference)==1683
    for row,z in zip(rows,reference,strict=True):
        n=fmt[z[0]]
        assert z[:-n]==row[:-n] and len(row)==len(z)
        assert all(type(v)==int and v>=0 for v in row[-n:])
        if row[0]!='PORT':assert min(row[-n:])>0
    expected={}
    for d,s,t,z in ((2,1,0,g),(2,3,2,g),(2,3,0,1),(3,2,0,g),(3,3,1,g),(3,2,1,1)):
        expected[d,s,t]=3*z
    for k,*v in rows:
        if k=='J':assert Q(v[-1],S)>=expected.pop(tuple(v[:-1]))
    assert not expected
def price(q):
    n,a,b=q
    return n*BETA**(n-1)*a/2**66, BETA**n*b/2**66
def micro(a,b):return [float(a*10**6),float(b*10**6)]
def read(p):
    x=Path(p)
    return json.loads(x.read_text())
def tag(m,tr):
    return tuple(sorted((int(y),int(x),5-d) if tr else (int(x),int(y),d)
                 for y,x in zip(*np.nonzero(m)) for d in (2,3) if m[y,x] & (1<<d)))
def digest(keys):return hashlib.sha256(json.dumps(keys,separators=(',',':')).encode()).hexdigest()
def check_graph(m,n):
    # Independent walk on the complete graph retained for small sizes.
    h,w=m.shape
    V=set(zip(*np.nonzero(m)))
    assert len(V)==n and len({a for a,_ in V})==h and len({b for _,b in V})==w
    seen=set()
    frontier=[next(iter(V))]
    edges=0
    while frontier:
        x,y=frontier.pop()
        if (x,y) in seen:continue
        seen.add((x,y))
        assert int(m[x,y]).bit_count()>=2
        for d,(a,b) in enumerate(((0,-1),(-1,0),(0,1),(1,0))):
            if m[x,y]&(1<<d):
                z=x+a,y+b
                assert z in V and m[z]&(1<<(d^2))
                frontier.append(z); edges+=1
    assert seen==V and edges//2>=n+2
def two_sums(a,b):
    assert a.dtype==b.dtype==np.int64 and min(a.min(),b.min())>0
    assert max(int(a.max()),int(b.max()))*len(a)<2**63
    return int(a.sum()),int(b.sum())
def small(e,tab,check):
    points={}
    for w in range(2,5):
        for n,M in e['fin_graphs'](w,11):
            for tr in range(1+(w!=M.shape[1])):
                a,b=e['fin_price'](M,tr,tab)
                two_sums(a,b)
                if check and tr:
                    T=((M.transpose(0,2,1)&5)<<1)|((M.transpose(0,2,1)&10)>>1)
                    u,v=e['fin_price'](T,0,tab)
                    assert np.array_equal(a,u) and np.array_equal(b,v)
                for j,m in enumerate(M):
                    if check:check_graph(m,n)
                    key=tag(m,tr)
                    assert key not in points
                    points[key]=n,int(a[j]),int(b[j])
    keys=sorted(points)
    assert len(points)==513 and digest(keys)==SMALL and digest(keys[:-1])!=SMALL
    rows=[points[k] for k in keys]
    q=[sum(a) for a in zip(*(price(r) for r in rows))]
    note('through 11',len(keys),SMALL,'gross',micro(*q))
    for count in (5,25,64,100,180,250,350,409):
        h=sorted((price(r)[1] for r in rows),reverse=True)
        note('after dropping',count,'highest prices (must pay separately)',float(sum(h[count:])*10**6))
    return rows

def medium(e,tab,lo,hi,check):
    parts={}
    for w in range(lo,hi+1):
        acc=[[0,0,0] for k in range(6)]
        for n,M in e['fin_graphs'](w):
            if check:
                check_graph(M[0],n)
                check_graph(M[-1],n)
            for tr in range(1+(w!=M.shape[1])):
                a,b=e['fin_price'](M,tr,tab)
                x,y=two_sums(a,b)
                z=acc[n-12]
                z[0]+=len(a);z[1]+=x;z[2]+=y
        parts[w]=acc
        t=evaluate(acc)
        note('width',w,'count',sum(z[0] for z in acc),'subtotal',micro(*t))
    z=combine(parts)
    if lo==2 and hi==7:verify(z)
    return parts
def combine(parts):
    return [[sum(v) for v in zip(*(t[i] for t in parts.values()))] for i in range(6)]
def evaluate(acc):
    return [sum(x) for x in zip(*(price((n,a,b)) for n,(count,a,b) in enumerate(acc,12)))]
def verify(z):
    assert [q[0] for q in z]==COUNTS
    assert sum(COUNTS)==1986062
    assert all(a>0 and b>0 for _,a,b in z)
    note('all 12 to 17',sum(COUNTS),micro(*evaluate(z)))
    for n,r in enumerate(z,12):note('by size',n,r[0],micro(*price((n,*r[1:]))))
def run(a):
    e=environment()
    ref=e['fin_data']()
    anchor=a.table=='sprint'
    rows=ref if anchor else read(a.table)
    g=Q(1357,2000) if anchor else G
    witness(rows,ref,g)
    if a.check:
        bad=[r[:] for r in rows]
        next(r for r in bad if r[0]=='J')[-1]=1
        try:witness(bad,ref,g)
        except AssertionError:pass
        else:raise ArithmeticError('bad coupling accepted')
    tableid=hashfile(source) if anchor else hashfile(Path(a.table))
    note('rows',tableid,'g',g,'beta',BETA,'no C4 reductions')
    tab=e['fin_prepare'](rows)
    out=dict(source_sha=hashfile(source),data_sha=tableid,g=str(g),b=str(BETA))
    if not a.skip_small:
        out.update(keys_digest=SMALL,small=small(e,tab,a.check))
    if not a.small:
        out.update(parts=medium(e,tab,a.lo,a.hi,a.check))
    if a.save:
        assert not a.save.exists()
        a.save.write_text(json.dumps(out,separators=(',',':'))+'\n')
        assert read(a.save)==json.loads(json.dumps(out))
        note('saved',hashfile(a.save))
    note('complete for requested sizes')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('table')
    p.add_argument('--save',type=Path)
    p.add_argument('--lo',type=int,default=2)
    p.add_argument('--hi',type=int,default=7)
    p.add_argument('--small',action='store_true')
    p.add_argument('--skip-small',action='store_true')
    p.add_argument('--check',action='store_true')
    a=p.parse_args()
    assert 2<=a.lo<=a.hi<=7 and not(a.small and a.skip_small)
    run(a)
