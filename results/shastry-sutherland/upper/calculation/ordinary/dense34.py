"""Check 3 by 4 contacts from explicit zero-weight Grams."""
from checker import *

def charge(i,j,h):
    off=0
    out={}
    for z in CH:
        u=(h-SIGN[i]*z)*SIGN[j]
        if u not in CH:continue
        n=len(IX[z])*len(IX[u])
        out[z,u]=slice(off,off+n)
        off+=n
    return out,off

def maps(B,front,h):
    # Every block of the four-leg map with total signed weight h on front.
    back=tuple(i for i in range(4) if i not in front)
    order=front+back
    a,n=charge(*front,h)
    b,m=charge(*back,-h)
    assert n==m<=N
    X=np.empty((n,m))
    for ab,r in a.items():
        for cd,c in b.items():
            z=tuple((ab+cd)[order.index(i)] for i in range(4))
            X[r,c]=B[z].transpose(order).reshape(r.stop-r.start,-1)
    return X
def grams(B,front):
    H={}
    f=0.
    for h in (0,1,2,3,4):
        X=maps(B,front,h)
        f+=norm(X)**2*(1+(h!=0))
        H[h]=X@X.T
        del X
    assert f<9.1,f
    note('open side Gram',front,'mass',f)
    return H

def change_sign():
    t=np.arange(q).reshape(D,D).T.ravel()
    p={}
    for z in CH:
        a=np.searchsorted(IX[-z],t[IX[z]])
        assert np.array_equal(IX[-z][a],t[IX[z]])
        p[z]=a
    return p
NEG=change_sign()
def entry(H,front,c,p,x,i,y,j):
    h=SIGN[c]*x+SIGN[p]*i
    assert h==SIGN[c]*y+SIGN[p]*j
    a,b=(x,i) if c==front[0] else (i,x)
    d,e=(y,j) if c==front[0] else (j,y)
    if h<0:a,b,d,e=-a,-b,-d,-e
    sl,_=charge(*front,abs(h))
    Y=H[abs(h)][sl[a,b],sl[d,e]].reshape(*(len(IX[z]) for z in (a,b,d,e)))
    if h<0:Y=Y[np.ix_(*[NEG[-z] for z in (a,b,d,e)])]
    if c!=front[0]:Y=Y.transpose(1,0,3,2)
    return Y.transpose(0,2,1,3).reshape(len(IX[x])*len(IX[y]),-1)

def gram34(H,front,p,T,m):
    c,=set(front)-{p}
    d,=set(front)&set(legs(m))
    b=p^2
    t,=set(legs(m))-{b,d}
    assert b not in front and t not in front
    L=legs(m)
    A=T.transpose(L.index(b),L.index(d),L.index(t))
    G=np.zeros((N,N))
    for x,u,r in sectors(c,d):
        for y,v,s in sectors(c,d):
            a=np.zeros((len(IX[x])*len(IX[y]),len(IX[u])*len(IX[v])))
            for i in CH:
                j=i+SIGN[c]*SIGN[p]*(x-y)
                w=-(SIGN[b]*i+SIGN[d]*u)*SIGN[t]
                if j not in CH or w not in CH:continue
                assert SIGN[b]*j+SIGN[d]*v+SIGN[t]*w==0
                lo=A[np.ix_(IX[i],IX[u],IX[w])].reshape(-1,len(IX[w]))
                hi=A[np.ix_(IX[j],IX[v],IX[w])].reshape(-1,len(IX[w]))
                C=(lo@hi.T).reshape(*(len(IX[z]) for z in (i,u,j,v)))
                C=C.transpose(0,2,1,3).reshape(len(IX[i])*len(IX[j]),-1)
                P=entry(H,front,c,p,x,i,y,j)
                a+=P@C
                del P,C
            G[r,s]=a.reshape(*(len(IX[z]) for z in (x,y,u,v))).transpose(0,2,1,3).reshape(len(IX[x])**2,-1)
            del a
    return G

def cap(G):
    f=norm(G)
    assert 0.<f<16.
    scale=2.**int(np.floor(np.log2(1./f)))
    G*=scale
    val,k=big(G,0.)
    return sqrt(val/scale+2.e-9)+5.0*MASS,k

def cases(s,front):
    for p in front:
        for d in front:
            b=p^2
            t,=set(ORD[s])-{*front,b}
            m=(1<<b)|(1<<d)|(1<<t)
            key=(p%2,15,m) if p>=2 else (p,m,15)
            assert valid(*key)
            yield key,p,m

def run34(a):
    sw=[0,1] if a.sweep is None else [a.sweep]
    note('inputs',*[sha(HERE/p) for p in ('gauge.py','checker.py','dense34.py','coeff.npz','W.npy')])
    W=load()
    Z,s=state()
    T=low(Z,s,W)
    assert max(map(norm,T.values()))<1.2 and norm(openket(Z,s,15))<4
    B=assemble(Z,s,W)
    gc.collect()
    old=native()
    records=[]
    for sweep in sw:
        for f in range(2):
            front=ORD[sweep][2*f:2*f+2]
            H=grams(B,front)
            for key,p,m in cases(sweep,front):
                Y=gram34(H,front,p,T[m],m)
                note('gram',sweep,key,'frob',norm(Y))
                v,k=cap(Y)
                u=clip_native(old,key,sweep)
                note('bound',sweep,key,v,'native',u,'ratio',v/u,'columns',k)
                records.append([sweep,*key,v])
                del Y
                if a.sample:break
            del H
            if a.sample:break
    assert len(records)==len(sw)*(1 if a.sample else 8)
    rec=dict(state=STATE,coeff=sha(HERE/'coeff.npz'),records=records)
    with (HERE/(a.label+'.json')).open('x') as f:
        print(json.dumps(rec,indent=2,allow_nan=False),file=f)
    note('PASS',len(records),'three-four pairs')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--sweep',type=int,choices=(0,1))
    p.add_argument('--sample',action='store_true')
    p.add_argument('--label',default='dense34')
    run34(p.parse_args())
