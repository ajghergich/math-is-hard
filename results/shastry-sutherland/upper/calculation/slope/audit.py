"""Check G20 dimer charges by a second enumeration of each group and its subtiles."""
from dimer import A, F, S, adapt, adjust, record
import json
from copy import deepcopy

DIR=((-1,0),(0,-1),(1,0),(0,1))
SP=[0,1,3,2]
def move(p,d):return tuple(a+b for a,b in zip(p,DIR[d]))
def shape(kind,m):
    if kind==1:return [(0,0)]
    if kind==7:return [(0,0),(0,1),(0,2),(1,2),(1,1),(1,0)]
    if kind==6:return [(0,0),(1,0),(2,0),(2,1),(1,1),(0,1)]
    v=[(0,0),(1,0),(1,1),(0,1)]
    if kind==5:
        w,=[move(p,d) for p,u in zip(v,m) for d in range(4) if u>>d&1 and move(p,d) not in v]
        v.append(w)
    return v

def check(orig,z,tab,sp):
    u,c,f=[F(z[k],z['scale']) for k in ('response','center','message')]
    sites={int(k):F(v,z['scale']) for k,v in z['site'].items()}
    links={tuple(map(int,k.split(','))):F(v,z['scale']) for k,v in z['link'].items()}
    assert len(sites)==6 and len(links)==18
    scale=4096
    cheap=adjust(tab,scale)
    for a,y,x in zip(orig,tab,cheap,strict=True):
        edit={'CENTER':[2],'J':[4],'PAIR':[6,7,8,9],'PORT':[6,7],'GROUP':[len(a)-2,len(a)-1]}[a[0]]
        for j in range(len(a)):
            if j in edit:assert 0<y[j]<=x[j]*scale<y[j]+scale
            else:assert a[j]==y[j]==x[j]
        assert all(0<=v<2**63 for v in y[1:])
        if y[0]=='CENTER':assert F(y[2],S)>=c
        if y[0]=='J':
            _,d,l,r,n=y
            assert n==(3*S if (d,l,r) in [(2,3,0),(3,2,1)] else 1)
    for s in range(2):
        ids={r[1]:(r[2],tuple(r[3:-4])) for r in orig if r[0]=='GROUP'}
        O={ids[r[1]]:F(r[-4+s],S) for r in orig if r[0]=='GROUP'}
        Y={tuple(r[1:4]):F(r[4+s],S) for r in orig if r[0]=='PAIR'}
        P={};Z={}
        for row in tab:
            if row[0]=='PORT':
                _,i,j,d,*x=row
                assert F(x[2+s],S)>=u*O[ids[i]]
                P[ids[i],j,d]=F(x[s],S)
                Z[ids[i],j,d]=F(x[4+2*SP[d]+s],S)
        assert (len(O),len(Y),len(Z))==(489,98,1088)
        assert min(O.values())>0 and max(O.values())<=1
        def one(m):return O[1,(m,)]
        def add(group,j,d):
            t,m=group
            g=t,m[:j]+(m[j]+2**d,)+m[j+1:]
            if g not in O or (g,j,d) not in Z or shape(*g)!=shape(*group):return None
            return u*O[g]+f*Z[g,j,d]
        def site(m):
            a=sum(add((1,(m,)),0,d) for d in range(4) if not m>>d&1)
            return min(a,sites[m]) if m in sites else a
        def link(k):
            a,b,d=k
            x=((1,(a,)),0,d+2);y=((1,(b,)),0,d)
            val=3*Z[x]*Z[y]+c*Y[k]+u*(P[x]*one(b)+P[y]*one(a))
            return min(val,links[k]) if k in links else val
        for row in tab:
            if row[0]=='PAIR':
                key=tuple(row[1:4]);l,r,d=key
                assert min(Y[key],one(l)*one(r))>F(15,1000)
                assert F(row[6+s],S)>=link(key)
                assert F(row[8+s],S)>=link(key)+site(l)*one(r)+site(r)*one(l)
                assert row[8+s]>=row[6+s] and F(row[8+s],S)>F(8,100)
            if row[0]!='GROUP':continue
            g=ids[row[1]]
            t,m=g
            v=shape(t,m)
            assert len(v)==len(m) and O[g]>F(9,100)**len(v)
            if t==1:
                assert one(m[0])>F(19,100)
                assert site(m[0])+c*one(m[0])>F(1,1000)
                if m[0].bit_count()==2:assert site(m[0])<=F(str(sp[1]))
            ports=set();edges={}
            tiles={1<<i:one(q) for i,q in enumerate(m)}
            for i,p in enumerate(v):
                for d in range(4):
                    if not m[i]>>d&1:continue
                    h=move(p,d)
                    if h not in v:
                        ports.add((i,d));continue
                    j=v.index(h)
                    assert m[j]>>(d^2)&1
                    if d<2:continue
                    b=(1<<i)+(1<<j)
                    edges[b]=(m[i],m[j],d-2)
                    tiles[b]=Y[edges[b]]
                sq=[(p[0]+x,p[1]+y) for x,y in shape(4,())]
                if all(q in v for q in sq):
                    ix=[v.index(q) for q in sq]
                    k=(4,tuple(m[j] for j in ix))
                    if k in O:tiles[sum(1<<j for j in ix)]=O[k]
            assert ports=={(i,d) for q,i,d in P if q==g}
            # Add each optional tile once. For each occupied subset keep the least cost.
            cost={0:F(1)}
            for a,y in tiles.items():
                for b,x in list(cost.items()):
                    if not a&b:cost[a|b]=min(cost.get(a|b,x*y),x*y)
            allbits=(1<<len(m))-1
            val=sum(link(k)*cost[allbits-b] for b,k in edges.items())
            for i,q in enumerate(m):
                rest=cost[allbits-(1<<i)]
                subs=F()
                for d in range(4):
                    if q>>d&1:continue
                    x=rest*add((1,(q,)),0,d)
                    y=add(g,i,d) if move(v[i],d) not in v else None
                    subs+=min(x,y) if y is not None else x
                val+=min(subs,rest*site(q))
            assert F(row[-2+s],S)>=val
    print('Passed both sweeps, all groups, pairs, ports, physical directions, scales, range and seam tests.')

def absolute():
    logs=[(A/(x+'.log')).read_text().splitlines() for x in ('g20diag','g20collect')]
    assert all(t[-2]=='exit 0' for t in logs)
    ref,=[t.split() for t in logs[0] if t.startswith('reference ')]
    assert ref[3:8]==['eta','rad','U','boundary','leaf'] and ref[13]=='time'
    assert F(float(ref[2]))<F(30174,10**6) and 22<F(float(ref[11]))<23
    stages=[json.loads(t) for t in logs[0] if t.startswith('{"stage":')]
    cycles=[d for d in stages if 'perimeter' in d]
    tail=[d for d in stages if 'spin' in d]
    assert [(d['perimeter'],d['count']) for d in cycles]==[(4,1),(6,2),(8,7),(10,28)]
    assert sum(F(d['boundary_coefficient_upper']) for d in cycles)<F(227,10000)
    assert [(d['spin'],d['dimension']) for d in tail]==list(enumerate([26,49,31,9,1]))
    for d in tail:
        assert d['positive_definite_witness_lower']>0 and 3*F(d['quadratic_rate'])*F(500,499)**2<1
        assert d['first_perimeter']==12 and d['finite_limit']==40
    assert sum(F(d['finite_derivative_upper'])+F(d['far_derivative_upper']) for d in tail)<F(554,10**6)
    costs,=[json.loads(t.removeprefix('exact costs per cell ')) for t in logs[1] if t.startswith('exact costs per cell ')]
    assert set(costs)=={'base','finite','narrow','band','wide'}
    paid=sum(F(costs[k]) for k in costs if k!='base')
    assert paid<F(10251,10**6)
    value=(F(30174+554+10251,10**6)+F(227,60000)+F(23,10**12))/4
    assert value<F(112,10**4)
    print('Unsigned fallback, per spin',value,float(value),'< 0.0112')
if __name__=='__main__':
    assert __debug__
    rows,z,sp,meta=record('g20')
    tab,special,_=adapt(rows,z,sp)
    check(rows,z,tab,special)
    bad=deepcopy(tab)
    next(r for r in bad if r[0]=='GROUP' and r[2]==6)[-2]=1
    try:check(rows,z,bad,special)
    except AssertionError:print('Rejected an underpriced six-site group.')
    else:raise RuntimeError('bad control accepted')
    absolute()
