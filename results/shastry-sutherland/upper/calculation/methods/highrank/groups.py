"""Compute full charged groups. Save a resume record after every group."""
from runtime import *
import argparse

SCHEMA=[(z[1],z[2],tuple(z[3:-4])) for z in data if z[0]=='GROUP']
assert len(SCHEMA)==489 and [i for i,t,m in SCHEMA]==list(range(489))
ID={m:i for i,t,m in SCHEMA}
assert len(ID)==489
EXTERNAL=defaultdict(set)
for z in data:
    if z[0]=='PORT':EXTERNAL[z[1]].add((z[2],z[3]))
def prices(z):
    assert min(z)>=0 and np.isfinite(z).all()
    return [int(math.ceil(float(x)*SCALE)) for x in z]
def wires(t,ms):
    return [list(L) for m,L,ds in network(geometry(t,ms),ms)]

def summary(dev,name,z):
    assert isinstance(z,dict)
    z.update(name=name,state=og.STATE,g=str(og.G),coeff=state.digest(og.HERE/'coeff.npz'))
    return z

def closed(dev,t,ms,marked=False):
    run=dev.group(wires(t,ms),ms,True)
    x,f,r,L=run(-1 if marked else None)
    assert not L and len(x)==1
    return float(x[()]),r

def crosscheck(dev):
    ms=(12,9,3,6)
    for marked,v in zip((False,True),(.00102769387079,-.002466532677)):
        a,r=closed(dev,4,ms,marked)
        note('signed square',marked,a,r)
        assert abs(a-v)<1.e-9 and r<1.e-5
    for t,ms in [(4,(12,9,3,7)),(4,(12,9,3,14))]:
        a=dev.group(wires(t,ms),ms,True)
        X,f,r,L=a(None)
        assert len(L)==1 and norms(dev.ladder(X,[legs(ms[-1])[-1]],1))<1.e-10
    note('square comparison passed')

def occurrence(dev,i):
    _,t,ms=SCHEMA[i]
    assert ms!=(15,)
    inc=wires(t,ms)
    run=dev.group(inc,ms,True)
    ext={inc[j][legs(ms[j]).index(k)]:(j,k) for j,k in EXTERNAL[i]}
    def out(h):
        X,f,r,L=run(h)
        assert set(ext)==set(L) and 0<f<10
        return X,f,r,[ext[q][1] for q in L],L
    X,f,r,D,L=out(None)
    plain=dev.caps(X,f,r,D)
    Y,g,b,R,M=out(-1)
    raw,adj=dev.caps(Y,g,b,R,mark=True,both=True)
    if i%25==0:
        note('index',i,'type',t,ms,'O',plain,'D',raw,'Dadj',adj,'radii',r,b)
    del Y
    ports=[]
    for j,q in enumerate(L):
        p,k=ext[q]
        sub=list(ms)
        sub[p]^=1<<k
        sub=tuple(sub)
        if sub[p].bit_count()==1:
            v=[0,0]
        elif sub in ID:
            v=ID[sub]
            assert SCHEMA[v][1]==t
        else:
            assert len(ext)==1 and t in (4,6,7)
            val,rad=closed(dev,t,sub)
            v=prices([abs(val)*1.000001+rad]*2)
        C={a[:j]+a[j+1:]:np.einsum('i,i...->...',dev.iu[k^2,dev.idx[0]],np.moveaxis(B,j,0)) for a,B in X.items() if a[j]==0}
        rc=1.00001*(r*(norm(dev.iu[k^2])+3.e-9)+f*3.001e-9)
        resp=dev.caps(C,1.000001*norms(C),rc,D[:j]+D[j+1:])
        sp=[31<<58]*8
        for z in sorted(set(a for a,_,_ in dev.contact(k))):
            U,h,c,F,N=out((q,z))
            sp[2*z:2*z+2]=prices(dev.caps(U,h,c,F,skip=N.index(q)))
            del U
        ports.append([p,k,v,*prices(resp),*sp])
    return dict(index=i,kind=t,masks=ms,ordinary=prices(plain),raw=prices(raw),modified=prices(adj),ports=ports)

def main(args):
    path=HERE/args.file
    assert path.parent==HERE and path.suffix=='.jsonl' and not path.exists()
    dev=Runtime(args.cache)
    crosscheck(dev)
    if args.controls:
        cases=[i for i,t,ms in SCHEMA if t==1 and ms!=(15,)]+[11,15,40,81,90,120,199,215,258,300,365,412,473,488]
        cases=list(dict.fromkeys(cases))
    else:
        cases=[i for i,t,ms in SCHEMA if args.begin<=i<args.end and ms!=(15,)]
    n=0
    with path.open('x') as f:
        for i in cases:
            z=occurrence(dev,i)
            print(json.dumps(summary(dev,'group',z),separators=(',',':')),file=f,flush=True)
            n+=len(z['ports'])
            if args.controls:note('control',i,z['masks'],'ports',len(z['ports']))
    if args.begin==0 and args.end==489 and not args.controls:assert len(cases)==488 and n==1084
    note('groups',len(cases),'ports',n,state.digest(path))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('file')
    p.add_argument('--begin',type=int,default=0)
    p.add_argument('--end',type=int,default=489)
    p.add_argument('--cache',type=int,default=96)
    p.add_argument('--controls',action='store_true')
    main(p.parse_args())
