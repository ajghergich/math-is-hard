"""Compute K12 marked pair prices and ports of mask 15 in full charge sectors."""
from groups import *
from math import prod

PAIRS=[tuple(r[1:4]) for r in data if r[0]=='PAIR']
assert len(PAIRS)==len(set(PAIRS))==98
def short(dev,m,n,a):
    ms=(m,n)
    inc=[list(L) for _,L,d in network(((0,0),near((0,0),a+2)),ms)]
    ext={q:j for p,l,d in network(((0,0),near((0,0),a+2)),ms) for q,j in d.items()}
    run=dev.group(inc,ms,True)
    def cap(h):
        X,f,r,L=run(h)
        D=[ext[q] for q in L]
        assert 2<=len(D)<=3
        return dev.caps(X,f,r,D,mark=True,both=True)
    raw,modified=np.hstack([np.asarray(cap(h)) for h in (-2,-1)])
    return dict(pair=[m,n,a],raw=prices(raw),modified=prices(modified))

def columns(dev,m,j):
    L=legs(m)
    t=L.index(j)
    d=defaultdict(dict)
    for name in (-1,-2,-3,-4,*spins(dev,j)):
        z={-1:None,-2:-1}.get(name,name)
        X,f,r=dev.leaf(m,t,z)
        for k,Y in dev.apply(X,L,skip=t).items():
            d[k][name]=matrix(Y,t).T
    return d

def spins(dev,j):
    return sorted(set(a for a,b,c in dev.contact(j)))

def grouped_indices(dev):
    # Group double-leg indices by the ket weight on each charge sector.
    IX={}
    for m in range(-2,3):
        pos=[]
        slices={}
        for n in (-1,0,1):
            a=np.flatnonzero(dev.mag==n)
            b=np.flatnonzero(dev.mag==n-m)
            if not len(a)*len(b):continue
            u=len(pos)
            pos.extend((12*a[:,None]+b).ravel().tolist())
            slices[n]=slice(u,len(pos)),a,b
        IX[m]=(np.array(pos),slices)
        assert np.array_equal(np.sort(IX[m][0]),dev.idx[m])
    return IX
def blocks(dev,indices,z,kets):
    charges=[a*b for a,b in zip(dev.sign,z)]
    slots=[indices[j][1] for j in charges]
    shape=tuple(len(indices[j][0]) for j in charges)
    prepared=[]
    for row in product(*[x.values() for x in slots]):
        sl,A,B=zip(*row)
        L=sum(np.ix_(*(a*12**(3-i) for i,a in enumerate(A)))).ravel()
        R=sum(np.ix_(*(b*12**(3-i) for i,b in enumerate(B)))).ravel()
        p=tuple(map(len,A+B))
        prepared.append((sl,L,R,p))
    def make(ket):
        X=np.empty(shape)
        for sl,L,R,p in prepared:
            A=dev.K[:,L].T@ket[:,R]
            Y=A.reshape(p).transpose(0,4,1,5,2,6,3,7)
            X[sl]=Y.reshape(tuple(p[i]*p[i+4] for i in range(4)))
        X*=dev.alpha
        return X
    return [indices[j][0] for j in charges],make

def four_columns(dev,j,indices,z):
    L,make=blocks(dev,indices,z,None)
    A={}
    t=L[j]
    def weighted(ket):
        Y=make(ket)
        for i,e in enumerate(L):
            if i==j:continue
            if not z[i]:project(Y,dev.e[e],i)
            Y=move(Y,dev.W[i][np.ix_(e,e)],i)
        return matrix(Y,j).T
    X=weighted(dev.K)
    if not z[j]:
        r=A[-3]=X@dev.e[t,None]
        X-=r*dev.e[t]
        A[-4]=X@dev.iu[j^2,t,None]
    A[-1]=X
    Y=weighted(dev.iH@dev.K)
    if not z[j]:Y-=(Y@dev.e[t,None])*dev.e[t]
    A[-2]=Y
    for v in spins(dev,j):
        Y=weighted(dev.isp[v,:,None]*dev.K)
        if not z[j]:Y-=r*dev.iz[j,v,t]
        A[v]=Y
    return t,A

class Gram:
    def __init__(self,dev,j):
        self.keys=(-1,-2,*spins(dev,j),-3,-4)
        self.Z={(a,b):np.zeros((1 if a in (-3,-4) else 144,1 if b in (-3,-4) else 144)) for a in self.keys for b in self.keys}
        self.rev=np.arange(144).reshape(12,12).T.ravel()
    def add(self,t,A,mirror):
        ids={}
        n=0
        ranges={}
        for a in self.keys:
            if a not in A:
                assert a in (-3,-4)
                continue
            ids[a]=np.array([0]) if a in (-3,-4) else t
            ranges[a]=slice(n,n+A[a].shape[1])
            n+=A[a].shape[1]
            assert A[a].shape[1]==len(ids[a])
        G=np.zeros((n,n))
        for i in range(0,len(A[-1]),16384):
            C=np.hstack([A[a][i:i+16384] for a in ranges])
            G+=C.T@C
        for a,b in product(ranges,repeat=2):
            H=G[ranges[a],ranges[b]]
            u,v=ids[a],ids[b]
            self.Z[a,b][np.ix_(u,v)]+=H
            if mirror:self.Z[a,b][np.ix_(self.rev[u],self.rev[v])]+=H
    def finish(self):
        self.f={a:sqrt(max(float(np.trace(self.Z[a,a])),0.))*1.000001+1.e-18 for a in self.keys}
        assert max(self.f.values())<10
        return self

def gram(dev,m,j,ix):
    Y=Gram(dev,j)
    if m==15:
        for z in product(range(-2,3),repeat=4):
            if sum(z)!=0 or z<tuple(-a for a in z):continue
            t,A=four_columns(dev,j,ix,z)
            Y.add(t,A,any(z))
            del A
    else:
        for k,A in columns(dev,m,j).items():
            if k[legs(m).index(j)]:A={a:Y for a,Y in A.items() if a not in (-3,-4)}
            Y.add(dev.idx[dev.sign[j]*k[legs(m).index(j)]],A,False)
    return Y.finish()

def direct_mark(dev,A,B,d):
    def price(terms):
        val=sum(float(c)*float(z)*float(np.sum(A.Z[a,u]*B.Z[b,v])) for a,b,c in terms for u,v,z in terms)
        p=sum(abs(float(c))*A.f[a]*B.f[b] for a,b,c in terms)
        e=8.e-6
        f=sum(abs(float(c))*e*(A.f[a]+B.f[b]+e) for a,b,c in terms)
        return sqrt(max(val,0.)+3.e-9*p*p+1.e-22)+1.0001*(f+1.e-9*p)
    k=d+2
    t=[(-1,-1,-dev.ib[k]),(-4,-3,-1),(-3,-4,-1),*dev.contact(k)]
    return [price(t)]*2+[price(t+[(-2,-1,1),(-1,-2,1)])]*2

def four(dev,a):
    values=[]
    ports=[]
    for k,G in enumerate(a):
        d=np.sum((dev.W[k].T@dev.W[k])*G.Z[-2,-2])
        values.append(sqrt(max(float(d),0.)+3.e-7*G.f[-2]**2)+4.e-5)
        v=ID[(15^(1<<k),)]
        r=prices([G.f[-4]+8.e-6]*2)
        sp=[31<<58]*8
        for i in spins(dev,k):sp[2*i:2*i+2]=prices([G.f[i]+8.e-6]*2)
        ports.append([0,k,v,*r,*sp])
    note('four-leg derivative controls',values)
    assert max(values)-min(values)<1.e-5
    b=prices([min(values)]*2)
    return dict(index=ID[(15,)],kind=1,masks=[15],ordinary=None,raw=b,modified=b,ports=ports)

def main(args):
    path=HERE/args.file
    assert path.parent==HERE and path.suffix=='.jsonl' and not path.exists()
    dev=Runtime(24)
    crosscheck(dev)
    G={}
    ix=grouped_indices(dev)
    def get(m,k):
        if (m,k) not in G:
            G[m,k]=gram(dev,m,k,ix)
            if m==15:note('Gram',m,k,G[m,k].f)
        return G[m,k]
    count=0
    with path.open('x') as f:
        def write(label,z):
            print(json.dumps(summary(dev,label,z),separators=(',',':')),file=f,flush=True)
        for high in (False,True):
            for m,n,a in PAIRS:
                if (15 in (m,n))!=high:continue
                if m.bit_count()+n.bit_count()<=5:
                    z=short(dev,m,n,a)
                    bound=prices(direct_mark(dev,get(m,a+2),get(n,a),a))
                    assert all(x<=y for x,y in zip(z['raw'],bound)),(m,n,a,z,bound)
                else:
                    p=prices(direct_mark(dev,get(m,a+2),get(n,a),a))
                    z=dict(pair=[m,n,a],raw=p,modified=p)
                write('pair',z)
                count+=1
            note('pair count',count)
            if not high:
                dev.clear()
                gc.collect()
                if args.low:return
        write('group',four(dev,[get(15,j) for j in range(4)]))
    assert count==98
    note('complete',count,'pairs and mask 15',state.digest(path))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('file')
    p.add_argument('--low',action='store_true')
    main(p.parse_args())
