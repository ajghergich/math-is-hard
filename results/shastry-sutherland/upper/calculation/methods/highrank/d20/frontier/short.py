"""Check every path record on the 513 small graphs and compute alternative small prices."""
from cap import *
from collections import Counter
PROBE='1f5fb93a08c9a7d33fcba3bea39e8231f3276fdb728afa5a4af55d6c49aed05d'
def audit(P,v,a,b,d,ed):
    witnesses=list(find(P,v,a,b,d,ed))
    full={int(row[code(w)]):w for n,row in P.items() for w in words(n)}
    actual={}
    for z,u,j,edge,ext in witnesses:
        for nodes,idx in zip(z,u):
            k=tuple(map(int,nodes))
            assert k not in actual
            actual[k]=full[idx]
        for k,l,m in zip(j,edge,ext):
            i=z[k,0 if m==(full[u[k]][0]^2) else -1]
            if ed[i,m]!=l:
                assert m==full[u[k]][0]^2==full[u[k]][-1] and ed[z[k,-1],m]==l
        assert np.array_equal(j,np.arange(len(z)).repeat(2))
        for line,t,ee,xx in zip(z,u,edge.reshape(-1,2),ext.reshape(-1,2)):
            dirs=full[t]
            assert tuple(xx)==(dirs[0]^2,dirs[-1])
            assert tuple(ee)==(ed[line[0],xx[0]],ed[line[-1],xx[1]])
    out={}
    for i,x in enumerate(v):
        if int(x).bit_count()!=2:continue
        L=[k for k in range(4) if int(x)&(1<<k)]
        for first,nxt in [L,L[::-1]]:
            vertices=[i]
            dirs=[first^2,nxt]
            for _ in range(5):
                last=vertices[-1]
                j=ed[last,nxt]
                assert j>=0
                nextsite=int(a[j])+int(b[j])-last
                if nextsite in vertices or int(v[nextsite]).bit_count()!=2:break
                tmp=[k for k in range(4) if k!=nxt^2 and int(v[nextsite])&(1<<k)]
                nxt,=tmp
                vertices.append(nextsite)
                dirs.append(nxt)
                if len(vertices)<3:continue
                w=tuple(dirs)
                if w>=tuple(x^2 for x in reversed(w)):continue
                assert tuple(map(int,v[vertices]))==masks(w)
                ok=[]
                for s in (0,1):
                    forward={2,3 if s==0 else 1}
                    steps=[1 if t in forward else -1 for t in w]
                    yes=steps[0]!=steps[-1] or sum(steps[1:-1])*steps[0]>=0
                    if not yes:
                        yes=all(t==(-1)**j*steps[0] for j,t in enumerate(steps[:-1]))
                    assert yes==profile(w,s)
                    ok.append(yes)
                if any(ok):out[tuple(vertices)]=w
    assert out==actual
    counts['paths']+=len(out);counts['sites']+=len(v)
    yield from witnesses
def run(option):
    reader=initialize
    if option=='ports':
        import seam
        reader=seam.init_seam
    path=F/'chain6.jsonl'
    assert f.sha(path)==PROBE
    e,rows,tab,base=reader(path,6,'twirl')
    e['finder']=audit
    costs={}
    for w in range(2,5):
        for n,M in e['fin_graphs'](w,11):
            for tr in range(1+(w!=M.shape[1])):
                X,Y=f.evaluate(e,M,tr,tab)
                for j,m in enumerate(M):
                    c.check_graph(m,n)
                    key=c.tag(m,tr)
                    assert key not in costs
                    costs[key]=[n,int(X[j]),int(Y[j])]
    keys=sorted(costs)
    assert len(keys)==513 and c.digest(keys)==c.SMALL
    out=[costs[k] for k in keys]
    assert all(a==d and 0<b<=e0 and 0<c0<=f0 for (a,b,c0),(d,e0,f0) in zip(out,base['small'],strict=True))
    total=[sum(k) for k in zip(*(c.price(row) for row in out))]
    c.note('small checked',counts,'gross',c.micro(*total))
    file=F/('short-'+option+'.json')
    with file.open('x') as fp:json.dump(dict(keys=c.SMALL,items=out,option=option),fp,separators=(',',':'))
    c.note('saved',file,f.sha(file))
counts=Counter()
if __name__=='__main__':
    assert sys.argv[1] in ('paths','ports')
    run(sys.argv[1])
