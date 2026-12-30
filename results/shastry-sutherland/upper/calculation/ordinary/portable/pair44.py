"""Verify two neighboring mask-15 operators after splitting common-space signs."""
import argparse,sys,gc,json
from itertools import product
from pathlib import Path
from math import sqrt
import numpy as np
import freeze as z12
import dense44 as d4
sys.path.insert(0,str(z12.HERE.parent/'d14'))
import freeze14 as z14
from blocks14 import Layout,SG,PAR,CH,maps,negative
from spin14 import norm,note,sha

MASS=4.e-7
def stored(b,Y,order,charge,a,x):
    assert SG[order[0]]*a[0]+SG[order[1]]*x[0]==charge
    t=a[1]*x[1]
    if (charge,t) not in Y:
        assert charge and (-charge,t) in Y
        A=stored(b,Y,order,-charge,negative(a),negative(x))
        return b.mirror(A,(a,x))
    box,n=b.side(*order,charge,t)
    A=Y[charge,t]
    assert len(A)==n
    return A[box[a,x]].reshape(b.dim[a],b.dim[x],-1)
def arms(b,Y,order,p,h,x,i):
    if p==order[1]:return stored(b,Y,order,h,x,i)
    assert p==order[0]
    return stored(b,Y,order,h,i,x).transpose(1,0,2)
def widths(b,Y,par):
    rows={}
    off=0
    for h,t in product(CH,PAR):
        A=Y[h,t] if (h,t) in Y else Y[-h,t]
        n=A.shape[1]*b.dim.get((h,t*par),0)
        if n:
            assert b.dim[h,t*par]==b.dim[-h,t*par]
            rows[h,t]=slice(off,off+n)
            off+=n
    return rows,off
def combine(b,L,R,o1,o2,p,par):
    a=p^2
    c,=set(o1)-{p}
    d,=set(o2)-{a}
    lr,n=widths(b,L,par)
    rc,m=widths(b,R,par)
    assert n==m and n<=4906
    X=np.zeros((n,m))
    for (h,t),r in lr.items():
        for (k,v),s in rc.items():
            x=k*SG[c],par*v
            y=h*SG[d],par*t
            i=(h-k)*SG[p],par*t*v
            if i not in b.dim:continue
            U=arms(b,L,o1,p,h,x,i)
            V=arms(b,R,o2,a,k,y,i)
            X[r,s]=np.einsum('cia,dib->adbc',U,V,optimize=True).reshape(r.stop-r.start,s.stop-s.start)
    return X
def colbounds(b,Y,par):
    rows,n=widths(b,Y,par)
    a=np.empty(n)
    for (h,t),s in rows.items():
        U=Y[h,t] if (h,t) in Y else Y[-h,t]
        G=U.T@U
        d=G.diagonal().copy()
        G.flat[::len(G)+1]=0.
        assert norm(G)<1.e-6
        a[s]=np.repeat(d+norm(G)+1.e-10,b.dim[h,par*t])
    assert 0<min(a)<=max(a)<.2
    return a

def capcheck(X,p,dl,dr,v):
    t=float(v*v)
    a=d4.row_scales(t,p,dl)
    b=d4.row_scales(t,p,dr)
    Z=X*b
    Z*=a[:,None]
    n=len(Z)
    assert Z.shape==(n,n) and n<=4906 and norm(Z)<40
    A=Z.T@Z
    del Z
    A*=-1
    A.flat[::n+1]+=1.-2.e-6
    try:L=d4.cholesky(A,lower=True,check_finite=False)
    except np.linalg.LinAlgError:return False
    assert norm(L)<72
    for j in range(0,n,384):A[j:j+384]-=L[j:j+384]@L.T
    assert norm(A)<1.e-8
    return sqrt(t)+1.e-10

def search(X,p,dl,dr):
    # Estimate a trial value. Only capcheck can accept a price.
    T=p*p+p*max(max(dl),max(dr))
    lo=sqrt(T+.0001)
    hi=.12
    assert lo<hi
    x=np.random.default_rng(4297).standard_normal(len(X))
    for rep in range(12):
        v=(lo+hi)*.5
        t=v*v
        a=np.sqrt(v/(t-p*p-p*dl))
        b=np.sqrt(v/(t-p*p-p*dr))
        for j in range(6 if rep<2 else 2):
            u=a*(X@(b*x))
            x=b*(X.T@(a*u))
            x/=norm(x)
        if norm(a*(X@(b*x)))>1.:lo=v
        else:hi=v
    for extra in (1.002,1.012,1.04,1.1):
        test=capcheck(X,p,dl,dr,min(.13,hi*extra))
        if test:return test
    raise ArithmeticError('failed direct positive bound')

def factors(B,s,ranks):
    o1=d4.ORD[s][:2]
    L,R={},{}
    p=0.
    for h,t in product((2,1,0),PAR):
        X=maps(B,o1,h,t)
        y,U,V=d4.propose(X,ranks[h])
        del X
        L[h,t]=U
        R[-h,t]=V
        p=max(p,y)
        note('factor',s,h,t,'rank',ranks[h],'p',y)
    return p,L,R

def run(a):
    z=z12 if a.dimension==12 else z14
    root=z.folder(a.label)
    b=Layout(z.g.JS)
    ranks=tuple(map(int,a.ranks.split(',')))
    assert len(ranks)==3 and min(ranks)>=2 and max(ranks)<=128
    assert sum(len(b.raw[h])*ranks[abs(h)] for h in CH)<=4906
    note('sources',*[sha(Path(x.__file__)) for x in (z,z.g,d4,sys.modules['blocks14'])],sha(Path(__file__)))
    Z,s,W,m=z.load(root)
    B=b.build(z.g.openket(Z,s,15),W,s,float(z.g.ALPHA))
    prices=[]
    for sw in ([a.sweep] if a.sweep!=None else (0,1)):
        p,L,R=factors(B,sw,ranks)
        o1=z.g.ORD[sw][:2]
        o2=tuple(i for i in range(4) if i not in o1)
        for ax in (0,1):
            j=ax+2
            H,J,front,back=(L,R,o1,o2) if j in o1 else (R,L,o2,o1)
            vals=[]
            for t in PAR:
                X=combine(b,H,J,front,back,j,t)
                val=search(X,p,colbounds(b,H,t),colbounds(b,J,t))
                note('center',sw,ax,t,'order',len(X),'bound',val)
                vals.append(val)
                del X
            cap=max(vals)+9*MASS
            prices.append([sw,ax,15,15,cap])
            note('direct44',sw,ax,cap)
        del L,R,H,J
        gc.collect()
    assert len(prices)==(2 if a.sweep!=None else 4)
    rec=dict(metadata=m,ranks=list(ranks),records=prices)
    path=root/('pairs44'+('' if a.sweep is None else '-%d'%a.sweep)+'.json')
    if not path.exists():
        with path.open('x') as f:print(json.dumps(rec,indent=2,allow_nan=False),file=f)
    assert json.loads(path.read_text())==rec
    note('PASS',len(prices),'four-four contacts',path.name,sha(path))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('dimension',type=int,choices=(12,14))
    p.add_argument('label')
    p.add_argument('--sweep',type=int,choices=(0,1))
    p.add_argument('--ranks',default='24,18,9')
    run(p.parse_args())
