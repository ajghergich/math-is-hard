"""Search signed additive decompositions after calculating the closed schedule costs."""
from pathlib import Path
from types import FunctionType
from collections import Counter
import inspect,sys,hashlib
import closed
from closed import S
if not __debug__:raise RuntimeError('enable assertions')
stats=Counter()
def basis(cols,cost,m):
    # Positive singletons and links give the starting identity basis.
    n=len(cost)
    assert len(cols)==n and n>=m and min(cost)>0
    M=[]
    for i in range(m):
        row=[int(i in c) for c in cols]
        assert row[:m]==[int(i==j) for j in range(m)]
        M.append(row+[-x for x in row]+[1])
    r=[c-sum(cost[j] for j in col) for c,col in zip(cost,cols)]
    r.extend(c+sum(cost[j] for j in col) for c,col in zip(cost,cols))
    M.append(r+[0])
    base=list(range(m));den=1
    for step in range(200):
        h=next((i for i,v in enumerate(M[-1][:-1]) if v<0),None)
        if h is None:break
        # Bland's entering and leaving tie rules. Keep a common determinant.
        t=None
        for i in range(m):
            if M[i][h]<=0:continue
            if t is None or (M[i][-1]*M[t][h],base[i])<(M[t][-1]*M[i][h],base[t]):t=i
        assert t is not None
        p=M[t][h];row=M[t]
        for i in range(m+1):
            if i==t:continue
            u=M[i][h]
            if not u and p==den:continue
            x=M[i]
            if den==1:M[i]=[p*a-u*b for a,b in zip(x,row)]
            else:
                g=[p*a-u*b for a,b in zip(x,row)]
                assert all(z%den==0 for z in g)
                M[i]=[z//den for z in g]
        den=p;base[t]=h
    assert den>0
    out={}
    for i,j in enumerate(base):
        a=M[i][-1]
        assert a>=0
        if a:
            curr=j%n
            assert curr not in out
            out[curr]=a if j<n else -a
    assert all(sum(a for k,a in out.items() if i in cols[k])==den for i in range(m))
    stats['graphs']+=1
    stats['negative']+=any(v<0 for v in out.values())
    stats['fractional']+=any(v%den for v in out.values())
    stats['pivots']+=step
    stats['without_dual']+=int(min(M[-1][:-1])<0)
    return den,out

def linearize(N,edges,internal,link,lw,plain,witness):
    singles=[1<<v for v in range(N)]
    keys=[(i,j) for i,j,d in edges]
    rest=sorted(set(internal)-set(singles))
    names=singles+keys+rest
    num=N+len(keys)
    columns=[{i} for i in range(num)]
    for f in rest:
        columns.append({i for i in range(N) if f>>i&1}|{N+h for h,(i,j) in enumerate(keys) if f>>i&1 and f>>j&1})
    costs=[link[x] if type(x)==tuple else internal[x][0] for x in names]
    den,w=basis(columns,costs,num)
    val=sum(costs[i]*abs(mult) for i,mult in w.items())
    groups=[];seams=[]
    for i,mult in w.items():
        x=names[i]
        if type(x)==tuple:seams.append([*x,mult,lw[x]])
        else:groups.append([x,mult,internal[x][1]])
    return dict(ordinary=plain,regular=witness,marked=(val+den-1)//den,denominator=den,inside=groups,links=seams)
def improved():
    assert closed.sha(Path(closed.__file__))=='d531e40c56a9dfb5608f24edbd65a98cfbaf3d694a875601107fdd9a6044ba0c'
    text=inspect.getsource(closed.compute)
    assert text.count('    fee={')==1
    text=text[:text.index('    fee={')]+'    return linearize(N,edges,internal,link,lw,U[-1],walk(allb))\n'
    scope=dict(vars(closed),linearize=linearize)
    exec(compile(text,'linear#group_schedules','exec'),scope)
    return scope['compute']
if __name__=='__main__':
    if sys.argv[1:]==['--static']:
        improved()
        print('compiled signed cover constructor')
        raise SystemExit
    original=closed.main
    call=FunctionType(original.__code__,dict(original.__globals__,compute=improved()))
    call()
    print('signed cover statistics',dict(stats))
