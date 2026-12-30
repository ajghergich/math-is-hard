"""Estimate all ordinary prices by subspace iteration. No upper bound is claimed."""
import json
from math import sqrt,log
from types import SimpleNamespace
from action20 import *
from four17 import combine as overlap44,arm
from sites17 import c

def compress(b,width):
    dim={j:min(b.dim[j],width) for j in b.r}
    a=SimpleNamespace(dim=dim,r=b.r,J=b.J,pair={},size={})
    for J in a.J:
        n=0
        q=a.pair[J]={}
        for i,j in b.pair[J]:
            k=dim[i]*dim[j]
            q[i,j]=slice(n,n+k)
            n+=k
        a.size[J]=n
    return a

def select(A,a):
    out={}
    for j,v in A.items():
        d=a.dim[j]
        out[j]=np.linalg.eigh(v)[1][:,-d:].T if d<len(v) else np.eye(d)
    return out

def fastsv(A,power=24):
    if min(A.shape)<=60:return sv(A)
    if A.shape[1]>A.shape[0]:A=A.T
    V=np.random.default_rng(564).normal(size=(A.shape[1],3))
    old=0.
    for _ in range(power):
        V=np.linalg.qr(V,mode='reduced')[0]
        U=A@V
        value=sv(U)
        if abs(value-old)<1.e-8 and value>1.e-6:break
        old=value
        V=A.T@U
    return value

def top(H,power=24):
    best=0.
    for Y in H.values():
        if norm(Y)>best:best=max(best,fastsv(Y,power))
    return best

def low_comp(b,a,T,m,w,order):
    ext=tuple(i for i in order if i in legs(m) and i!=w)
    A=d.rearrange(T[m],m,ext+(w,))
    P=select(r.lowmap(A,0),a)
    Q=select(r.lowmap(A,1),a)
    Z={}
    for j in b.r:
        Z[j]=np.empty((a.size[j],b.dim[j]))
        for (x,y),sl in a.pair[j].items():
            U=r.axis(A[x,y,j],P[x],0)
            Z[j][sl]=r.axis(U,Q[y],1).reshape(sl.stop-sl.start,-1)
    return Z

def cross(a,X,Y):
    H={j:(X[j]@Y[j].T)*((-1)**j/r.mult(j)) for j in a.r}
    return d.exchange(a,H)

def balance(b,A,front,p,gate):
    best=0.
    for J,X in A.items():
        Y=np.empty_like(X)
        for i,j,sl,Z in d.changed_rows(b,J,X,front.index(p),gate):
            Y[sl]=Z.reshape(sl.stop-sl.start,-1)
        best=max(best,sv(Y))
    return best

def companion(b,A,front,p):
    B={x:np.zeros((b.dim[x],b.dim[x])) for x in b.r}
    for J,X in A.items():
        for j,k in b.pair[J]:
            x,i=(j,k) if p==front[1] else (k,j)
            Y=arm(b,A,front,p,J,x,i).reshape(b.dim[x],-1)
            B[x]+=(Y@Y.T)*(r.mult(J)/r.mult(x))
    return B

@lru_cache(None)
def join_coeff(x,u,J,w,i,R0):
    # Project x,u against a synthetic spin-J spectator and the low spectator w.
    z=0.
    for m in range(-min(x,u),min(x,u)+1):
        for q in range(-min(J,w),min(J,w)+1):
            h=q-m
            if abs(h)>i:continue
            z+=(-1)**(i+w-h)*cg(x,u,R0,m,-m)*cg(J,w,R0,-q,q)*cg(x,i,J,m,h)*cg(i,u,w,-h,-m)
    return z/sqrt(r.mult(w))

def joined(b,a,A,front,p,T,m):
    k=p^2
    u,=set(front)&set(legs(m))
    t,=set(legs(m))-{k,u}
    B=d.rearrange(T[m],m,(k,u,t))
    P=select(companion(b,A,front,p),a)
    Q=select(r.lowmap(B,1),a)
    G={key:r.axis(Z,Q[key[1]],1) for key,Z in B.items()}
    slices={}
    Y={}
    for R0 in a.J:
        n=0
        for J,X in A.items():
            for w in b.r:
                if r.legal(J,w,R0):
                    count=X.shape[1]*b.dim[w]
                    slices[R0,J,w]=slice(n,n+count)
                    n+=count
        if n:Y[R0]=np.zeros((a.size[R0],n))
    for J,X in A.items():
        for j,k0 in b.pair[J]:
            x,i=(j,k0) if p==front[1] else (k0,j)
            V=r.axis(arm(b,A,front,p,J,x,i),P[x],0)
            for u,w in product(b.r,repeat=2):
                if (i,u,w) not in G:continue
                D=np.einsum('xih,iuw->xuhw',V,G[i,u,w],optimize=True).reshape(a.dim[x]*a.dim[u],-1)
                for R0 in range(max(abs(x-u),abs(J-w)),min(x+u,J+w)+1):
                    v=join_coeff(x,u,J,w,i,R0)
                    if v:Y[R0][a.pair[R0][x,u],slices[R0,J,w]]+=v*D
    return Y
def values(b,a,T,F,t,power=24):
    order=ORD[t]
    front=order[:2]
    u={}
    C={}
    for m,X in T.items():
        s=[j for j in legs(m) if j in front]
        h=[j for j in legs(m) if j not in front]
        if not h or not s:u[m]=r.lowmass(X)
        else:
            pick=(s if len(s)==1 else h)[0]
            u[m]=sqrt(max(np.linalg.eigvalsh(v)[-1] for v in r.lowmap(X,legs(m).index(pick)).values()))
    u[15]=max(top(X) for X in F)
    note('sites',t,u)
    costs={}
    for key in sorted(k for k in c.expected() if type(k)==tuple):
        ax,m,n=key
        kind=d.category(key,order)
        w,l=ax+2,ax
        if kind=='small':v=sqrt(d.direct(T,m,n,w,l,front))
        elif kind=='cross':
            for i,j in ((m,w),(n,l)):
                if (i,j) not in C:C[i,j]=low_comp(b,a,T,i,j,order)
            v=top(cross(a,C[m,w],C[n,l]),power)
        else:
            p,h=(w,n) if m==15 else (l,m)
            side=int(p not in front)
            A=F[side]
            row=order[2*side:2*side+2]
            if kind=='four':
                col=order[2*(1-side):2*(1-side)+2]
                v=0.
                for R0 in range(max(A)+max(b.r)+1):
                    D=overlap44(b,A,F[1-side],row,col,p,R0)
                    if len(D):v=max(v,fastsv(D,power))
                    del D
            elif kind=='dense':
                v=top(joined(b,a,A,row,p,T,h),power)
            elif kind=='root':
                gate=d.root(r.lowmap(T[h],legs(h).index(p^2)))
                v=balance(b,A,row,p,gate)
            else:
                gate=d.gate2(T[h],h,p^2)
                if kind=='balanced':v=balance(b,A,row,p,gate)
                else:
                    assert kind=='bend'
                    v=sqrt(d.bend(b,A,row+tuple(i for i in order if i not in row),p,gate))
        assert np.isfinite(v) and v>0,(t,key,kind,v)
        costs[key]=min(v,u[m]*u[n])
    u.update(costs)
    assert set(u)==c.expected()
    return u

def coefficients():
    s=json.loads((R/'lead/sense.json').read_text())
    w={i:(x,y) for i,x,y in s['sites']}
    w.update({(a,i,j):(x,y) for a,i,j,x,y in s['pairs']})
    assert set(w)==c.expected() and abs(sum(sum(z)*(1 if type(k)==int else 2) for k,z in w.items())-1)<1.e-5
    return w

def groups(k):
    if type(k)==int:return 'site'
    i,j=sorted(bin(v).count('1') for v in k[1:])
    return str(i)+str(j)

def compare(x,y,t):
    w=coefficients()
    sums={}
    for k in c.expected():
        tag=groups(k)
        if type(k)==int:a,b=c.val(x,k,t),c.val(y,k,t)
        else:
            a=min(c.val(x,k,t),c.val(x,k[1],t)*c.val(x,k[2],t))
            b=min(c.val(y,k,t),c.val(y,k[1],t)*c.val(y,k[2],t))
        assert a>0 and b>0
        sums.setdefault(tag,[]).append((a/b,w[k][t]*log(a/b),str(k)))
    return sums

def report(tab,reference,sweeps):
    result={}
    with np.load(reference,allow_pickle=False) as y:
        for t in sweeps:
            for tag,v in compare(tab,y,t).items():result.setdefault(tag,[]).extend(v)
    val=0.
    for tag,z in sorted(result.items()):
        contr=sum(x[1] for x in z)
        val+=contr
        note('relative',reference.name,tag,'count',len(z),'min/max',min(z),max(z),'weighted log',contr)
    note('pressure',reference.name,'weighted log',val,'sweeps',sweeps)

def run(a):
    source=a.input
    wfile=a.gauge or source.with_name(source.stem+'-W.npy')
    ranks=tuple(map(int,a.ranks.split(',')))
    assert 1<=len(ranks)<=5 and min(ranks)>=1 and a.iterations>0 and 1<=a.width<=20
    b,T,K=state(a.js,source,wfile)
    little=compress(b,a.width)
    sweeps=[0,1] if a.sweep is None else [a.sweep]
    table=c.arrs()
    for t in sweeps:
        F=Transfer(b,K,ORD[t])
        A=tops(F,ranks,a.iterations)
        v=values(b,little,T,A,t,a.power)
        for k,z in v.items():
            label,ix=c.loc(k)
            table[label][(t,)+ix]=z
        note('done sweep',t,'entries',len(v))
    c.check_arrays(table,sweeps)
    report(table,R/'methods/k12-native.npz',sweeps)
    if a.reference:report(table,a.reference,sweeps)
    path=HERE/(a.name+'.npz')
    assert path.parent==HERE and not path.exists()
    with path.open('xb') as dst:
        np.savez(dst,**table,js=a.js,input_sha256=g.sha(source),gauge_sha256=g.sha(wfile),
                 heuristic=True,width=a.width,ranks=np.array(ranks),iterations=a.iterations,power=a.power)
    note('ESTIMATES ONLY',path.name,g.sha(path))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('name')
    p.add_argument('--input',type=Path,required=True)
    p.add_argument('--gauge',type=Path)
    p.add_argument('--reference',type=Path)
    p.add_argument('--js',default='01110210',choices=('01110210','0111020','0111010','011100'))
    p.add_argument('--sweep',type=int,choices=(0,1))
    p.add_argument('--ranks',default='16,18,10,3')
    p.add_argument('--iterations',type=int,default=3)
    p.add_argument('--width',type=int,default=9)
    p.add_argument('--power',type=int,default=18)
    run(p.parse_args())
