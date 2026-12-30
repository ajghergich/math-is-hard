"""Use all three spin components on a directed external crossing."""
from groups import *
from lift import rotation

def addgram(G,k,A):
    B=A@A.T
    if k in G:G[k]+=B
    else:G[k]=B

def cost(G,f):
    assert 1.e-16<f<30
    return (math.sqrt(max(rayleigh(R/(f*f)) for R in G.values())+2.e-10)+1.e-9)*f*1.000001

def gram(X,j):
    g={}
    for k,V in X.items():addgram(g,k[j],matrix(V,j))
    return g

def twirl(dev,X,D,j,f):
    # Twirl the Gram on a single unmarked wire.
    Z=gram(X,j)
    G={}
    for a in range(3):
        terms=[]
        for m in range(-a,a+1):
            C=dev.basis[a,m][dev.idx[m]]
            q=m*dev.sign[D[j]]
            if q in Z:terms.append(C.T@Z[q]@C)
        if terms:G[a]=sum(terms)/(2*a+1)
    return cost(G,f)

def expanded(dev,X,D,t,f):
    # Put the sign-opposite auxiliary charge on the marked wire.
    V=[dev.ladder(X,D,-1),X,dev.ladder(X,D,1)]
    for i,A in enumerate(V):
        assert all(sum(k)==i-1 for k in A)
        g=norms(A)
        assert .5*f<=g<=2*f and abs(g-f)<1.e-8
    cols=defaultdict(dict)
    for h,Y in zip((-1,0,1),V):
        for k,A in Y.items():
            p=k[:t]+k[t+1:]
            cols[p][h]=matrix(A,t)
    G={}
    for p,z in cols.items():
        q=-sum(p)
        n=next(iter(z.values())).shape[1]
        A=np.vstack([z[h] if h in z else np.zeros((len(dev.idx[q+h]),n)) for h in (-1,0,1) if abs(q+h)<=2])
        addgram(G,q,A)
    return cost(G,f*math.sqrt(3))/math.sqrt(3),V

def verify_x(dev,m,j,a,X,f):
    # Independently insert Sx and contract all other legs.
    L=legs(m)
    k=L[j]
    S=.5*np.eye(16)[np.arange(16)^(8>>a)]
    U=dev.raw(m,S)
    for i in range(len(L)):
        if i!=j:project(U,dev.e,i)
    R=rotation(12)
    if len(L)==3:U-=np.moveaxis(dev.T[m^(1<<k)][...,None]*(R@dev.iz[k,a]),-1,j)
    for i,h in enumerate(L):
        if i!=j:U=move(U,dev.W[h],i)
    err=U.copy()
    for sign in (-1,1):
        Y=dev.ladder(X,L,sign)
        for k0,V in Y.items():
            idx=np.ix_(*(dev.idx[dev.sign[h]*q] for h,q in zip(L,k0)))
            err[idx]+=sign*V/math.sqrt(2)
    assert norm(err)<1.e-8 and norm(U)>1.e-4 and abs(norm(U)-f)<1.e-8,(m,j,a,norm(err),f)
    return norm(err)

def compute(dev,i,ctrl):
    _,t,ms=SCHEMA[i]
    inc=wires(t,ms)
    run=dev.group(inc,ms,True)
    ext={inc[j][legs(ms[j]).index(k)]:(j,k) for j,k in EXTERNAL[i]}
    values=[]
    peak=0.
    for q,(p,k) in ext.items():
        if not any(0<sum(h in ori for _,h in ext.values())<len(ext) for ori in sweeps):continue
        for v in sorted(set(a for a,_,_ in dev.contact(k))):
            Y,y,r,L=run((q,v))
            ix=L.index(q)
            D=[ext[h][1] for h in L]
            X=dev.apply(Y,D,ix)
            del Y
            f=norms(X)
            w=math.prod(dev.wn[h] for b,h in enumerate(D) if b!=ix)
            err=1.00002*(r*w+1.e-8*y+1.e-17)
            pr=[None,None]
            if f<=1.e-16:continue
            aug=None
            if ctrl:
                assert len(ms)==1
                peak=max(peak,verify_x(dev,ms[0],ix,v,X,f))
                aug,V=expanded(dev,X,D,ix,f)
            for s,side in enumerate(sweeps):
                a=[h in side for h in D]
                if sum(a)==0 or sum(a)==len(a):continue
                j=1-ix if len(a)==2 else a.index(sum(a)==1)
                if j!=ix:
                    x=twirl(dev,X,D,j,f)
                    pr[s]=x+1.00001*err+2.e-9*f
                    if ctrl:
                        z={}
                        for B in V:
                            for l,T in B.items():addgram(z,l[j],matrix(T,j))
                        v1=cost(z,math.sqrt(3)*f)/math.sqrt(3)
                        assert abs(v1-x)<1.e-8,(i,k,v,x,v1)
                        if len(D)==2:assert abs(aug-x)<1.e-8
                else:
                    if aug is None:aug,_=expanded(dev,X,D,ix,f)
                    pr[s]=aug+5.1*err+2.e-9*f
            values.append([p,k,v,*[int(math.ceil(z*SCALE)) if z is not None else None for z in pr]])
    return values,peak

def main(o):
    path=HERE/o.file
    assert path.parent==HERE and not path.exists() and path.suffix=='.json'
    dev=Runtime(o.cache)
    dev.basis=og.basis()
    truth={}
    inputs=['controls.jsonl'] if o.sites else ['groups.jsonl']
    for source in inputs:
        for line in (HERE/source).read_text().splitlines():
            d=json.loads(line)
            for p,k,w,*z in d['ports']:
                for a in range(4):truth[d['index'],p,k,a]=z[2+2*a:4+2*a]
    stats=defaultdict(list)
    out=[]
    peak=0.
    for i,t,ms in SCHEMA:
        if ms==(15,) or i<o.begin or i>=o.end or (o.sites and t!=1):continue
        rec,err=compute(dev,i,t==1)
        peak=max(peak,err)
        for p,k,a,w,z in rec:
            u=truth[i,p,k,a]
            assert u[0]!=31<<58
            ratios=[x/y for x,y in zip((w,z),u) if x is not None]
            stats[t].extend(ratios)
            out.append([i,p,k,a,w,z])
        if o.sites or i%40==0:note('index',i,'count',len(out))
    assert out
    if o.sites:assert len(out)==48
    if not o.sites and o.begin==0 and o.end==489:assert len(out)==1856
    note('largest direct Sx discrepancy',peak)
    for t,r in sorted(stats.items()):note('kind',t,'count',len(r),'ratios',np.quantile(r,[0,.1,.5,.9,1.]))
    with path.open('x') as f:json.dump(summary(dev,'spin',dict(rows=out)),f,separators=(',',':'))
    note('done',len(out),path.name,state.digest(path))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('file')
    p.add_argument('--sites',action='store_true')
    p.add_argument('--begin',type=int,default=0)
    p.add_argument('--end',type=int,default=489)
    p.add_argument('--cache',type=int,default=96)
    main(p.parse_args())
