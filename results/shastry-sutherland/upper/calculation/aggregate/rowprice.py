"""Find exposed-port budgets for rows using disjoint pairs, squares and bridges."""
from corrections import *
from math import prod
def row_cap(rows,special,offer=None):
    names,ids,singles,ord0,normal,internal,ports,link,centers,J=read_table(rows)
    allowed=set(singles.values())|{489+i for i,q in enumerate(link) if q[2]==0}
    for i,(t,ms) in enumerate(names):
        if t==4 and 1<=len(ports[i])<=3 and all(m&z==z for m,z in zip(ms,(12,9,3,6))):allowed.add(i)
    N=len(names)
    a0,d0,center,l0=map(F,special[:4])
    assert min(a0,d0,l0)>0
    for m,i in singles.items():
        if deg(m)==2:
            allowed.add(len(names))
            names.append((1,(m,)))
            ports.append(ports[i])
            normal.append(int(a0*U))
            internal.append(up(d0*U))
    assert len(allowed)==158 and min(normal)>0
    K=0;constraints=[];contact=defaultdict(list)
    for i in sorted(allowed):
        t,ms=names[i]
        start=K
        for p,(k,d,x) in enumerate(ports[i]):
            a=U if t==1 else upper(ord0[singles[ms[k^1]]]) if t==2 else 0
            contact[d].append((i,ms[k],x,a,K))
            K+=1
        constraints.append(([(j,1) for j in range(start,K)]+[(440,-t)],-up(F(internal[i]*A,normal[i]))))
    assert K==440
    for d in (2,3):
        for i,m,x,a,p in contact[d]:
            for j,n,y,b,q in contact[d-2]:
                z=normal[i]*normal[j]
                if min(i,j)>=N:
                    h=up(A*l0*U**2/z)
                else:
                    v=centers[d]*z+S*(x[0]*y[1]+x[1]*y[0])+sum(c*x[2+r]*y[2+t] for r,t,c in J[d])
                    h=up(F(A*v,S*z))
                    if a and b:h=min(h,up(F(A*link[m,n,d-2]*a*b,U*z)))
                constraints.append(([(p,-1),(q,-1)],-h))
    assert len(constraints)==24592+158
    if not offer:
        i=[];j=[];v=[];rhs=[]
        for k,(cols,b) in enumerate(constraints):
            for c,a in cols:i.append(k);j.append(c);v.append(a)
            rhs.append(b)
        M=sparse.csr_matrix((v,(i,j)),shape=(len(rhs),K+1))
        opt=linprog(np.r_[np.zeros(K),1.],A_ub=M,b_ub=np.array(rhs,dtype=float),
                    bounds=(0,None),method='highs',options=dict(threads=1,parallel=False))
        assert opt.success,opt.message
        offer=[max(0,int(np.ceil(x))+1) for x in opt.x]
        offer[-1]+=24
    def check(x):
        return all(sum(c*x[j] for j,c in cols)<=b for cols,b in constraints)
    assert len(offer)==441 and min(offer)>=0 and all(type(v)==int for v in offer)
    assert check(offer) and not check(offer[:-1]+[0])
    print('row prices',len(allowed),K,len(constraints)-len(allowed),'K',offer[-1]/A,'negative control rejected')
    return offer,F(offer[-1],A)
def params(path):
    active=json.loads(Path(path).read_text())
    return [F(str(x))*F(100001,100000)+F(1,10**12) for x in active['special'][:4]]
if __name__=='__main__':
    from wide import hashfile,code
    p=argparse.ArgumentParser()
    p.add_argument('table')
    p.add_argument('special',nargs='?')
    p.add_argument('--save',type=Path)
    o=p.parse_args()
    if o.table=='sprint':
        t={}
        exec(code[code.index('def restore_ports('):code.index('def fin_boxes(')],t)
        rows=t['fin_data']()
        sp=[F(1,10),F(114,1000),F(1,5),F(13,1000)]
    else:
        rows=json.loads(Path(o.table).read_text())
        sp=params(o.special)
        print('table',hashfile(Path(o.table)),'spec',hashfile(Path(o.special)))
    x,q=row_cap(rows,sp)
    assert row_cap(rows,sp,x)[1]==q
    if o.save:
        assert not o.save.exists()
        o.save.write_text(json.dumps(dict(offer=x,cap=str(q),special=list(map(str,sp))))+'\n')
