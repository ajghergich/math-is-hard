"""Exploratory rank >=3 repricing. No tensor, rounding or tail enclosures."""
import sys, resource, hashlib, json, ast, re
from time import monotonic
from pathlib import Path
from itertools import product
from fractions import Fraction as Q
from functools import lru_cache
from lzma import decompress
from base64 import b85decode
import numpy as np

T0=monotonic()
HERE=Path(__file__).resolve().parent
D=HERE.parent
P=D.parent
B=P.parent
A=P/'allow'/'first-k2'
S=B/'sprint6785-20261229'
sys.path.insert(0,str(P/'lead'))
import exact_state as state
src=(S/'candidate'/'run.py').read_text()
assert hashlib.sha256(src.encode()).hexdigest()=='8bc7f1c80bfcecf55df01d912b3cf7b36926af406b7e67de7a11ea925d8dcfd8'
env={'decompress':decompress,'b85decode':b85decode,'np':np,'Q':Q,'product':product}
exec(src[src.index('chart_numerators='):src.index('def decode(W,chart):')],env)
exec(src[src.index('def restore_ports('):src.index('def nucost(')],env)
exec(src[src.index('def fin_graphs('):src.index('def small_cases(')],env)
data=env['fin_data']()
SCALE=1<<60
sweeps=((0,1),(0,3))
shifts=((-1,0),(0,-1),(1,0),(0,1))
class Stop(Exception):pass
def note(*x):
    print(*x,'t',round(monotonic()-T0,3),'peak',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
def legs(m):return tuple(j for j in range(4) if m>>j&1)
def near(p,k):return tuple(x+y for x,y in zip(p,shifts[k]))
def key(p,k):return (p,k) if k>=2 else (near(p,k),k^2)
def move(X,g,i):
    z=np.moveaxis(X,i,0)
    Y=g@z.reshape(len(z),-1)
    return np.moveaxis(Y.reshape((len(g),)+z.shape[1:]),0,i)
def matrix(X,i):return np.moveaxis(X,i,0).reshape(X.shape[i],-1)
def dirnorm(X,L,s):
    t=[j in s for j in L]
    if not t or all(t) or not any(t):return float(np.linalg.norm(X))
    ix=[j for j,v in enumerate(t) if v]+[j for j,v in enumerate(t) if not v]
    Y=X.transpose(ix).reshape(int(np.prod([X.shape[j] for j,v in enumerate(t) if v])),-1)
    if len(Y)>Y.shape[1]:Y=Y.T
    return float(np.sqrt(np.linalg.eigvalsh(Y@Y.T)[-1]))
def raw_state(name):
    alpha=Q(16777215,16777216)
    if name=='k2':
        z=json.loads((A/'state.json').read_text())
        W,s,*_=state.raw(A/'input.npy',(0,1,1,1,0),z)
        expected=z['state_sha256']
        G=np.load(P/'lead'/'k2-W.npy')
        G=np.broadcast_to(G,(2,4,121,121))
        g=float(Q(z['g']))
    else:
        W=env['recover']()
        s=list(map(Q,env['CHART']))
        expected=env['STATE']
        G=np.broadcast_to(np.eye(121),(2,4,121,121))
        g=.6785
    assert state.log_context.state_id(W,s,alpha)==expected
    assert np.linalg.norm(G[:,2:].swapaxes(2,3)@G[:,:2]-np.eye(121))<1e-7
    note(name,'state',expected,'cyclic',np.array_equal(env['rotate'](W),W))
    K=W.astype(float)*2.**(-(state.T.BITS if name=="k2" else 61))
    for j in range(4):np.moveaxis(K,j+1,-1)[:]*=np.sqrt(env['B'])
    assert abs(np.linalg.norm(K)-1)<1e-8
    return g,K,np.array(s,float),G,float(alpha)
def ops(g):
    spin=np.array([[.5-(p>>(3-j)&1) for p in range(16)] for j in range(4)])
    Z=np.stack([np.diag(v) for v in spin])
    H=-np.eye(16)
    for i,j in ((0,1),(2,3),(0,2),(1,3)):
        p=np.arange(16)
        q=p^(((p>>(3-i)^p>>(3-j))&1)*((1<<(3-i))+(1<<(3-j))))
        H+=.5*np.eye(16)[q]
    J=np.zeros((4,4,4))
    for ax,bonds in enumerate((((1,0),(3,2),(3,0)),((2,0),(3,1),(2,1)))):
        for l,(a,b) in enumerate(bonds):J[2+ax,a,b]=3*(g if l<2 else 1)
        J[ax]=J[2+ax].T
    return spin,Z,H*g,J
def build(name,r):
    g,K,s,G,alpha=raw_state(name)
    spin,Z,H,J=ops(g)
    e=np.diag(s).ravel()
    P0=np.eye(121)-np.outer(e,e)
    def trace(L,O=None):
        n=len(L)
        A=K.transpose([j+1 for j in L]+[0]+[j+1 for j in range(4) if j not in L])
        A=A.reshape(11**n,16,-1)
        F=A if O is None else O@A
        Y=(F.reshape(11**n,-1)@A.reshape(11**n,-1).T)*alpha
        Y=Y.reshape((11,)*(2*n)).transpose([k for j in range(n) for k in (j,n+j)]).reshape((121,)*n)
        for j in range(n):np.moveaxis(Y,j,-1)[:]*=np.outer(s,s).ravel()**(-.5)
        return Y
    one=np.stack([[trace((j,),z) for z in Z] for j in range(4)])
    msg=J@one[[2,3,0,1]]
    edge=(one*msg).sum((1,2))
    base=float(trace((),H))
    M=np.eye(484).reshape(4,121,4,121)
    V=np.stack([trace((i,),H) for i in range(4)])
    C=np.zeros((2,121,121))
    for i,j in product(range(4),repeat=2):
        if j==i:continue
        T=P0@trace((i,j))@P0
        C[i%2]+=T@T.T
        M[i,:,j^2,:]-=T
        for a in np.flatnonzero(J[j].any(axis=1)):V[i]+=trace((i,j),Z[a])@msg[j,a]
    dm=np.linalg.solve(M.reshape(484,484),(V@P0).ravel()).reshape(4,121)
    assert np.linalg.norm(dm@e)<1e-10
    note(name,r,'excess',1e6*(base+.5*sum(edge)+1.5),'field',np.linalg.norm(dm))
    if name=='k2':assert abs(1e6*(base+.5*sum(edge)+1.5)-1633.43046)<.001
    U=[]
    for i in range(2):
        w,u=np.linalg.eigh(P0@C[i]@P0)
        U.append(u[:,-r:])
        note('project',i,r,'active mass',w[-r:].sum()/w.sum(),'last',w[-r],'next',w[-r-1])
    U=U+U
    for j in range(4):assert np.linalg.norm(U[j].T@e)<1e-8
    R=np.stack([[np.linalg.cholesky((Y@u).T@(Y@u)).T for Y,u in zip(Ys,U)] for Ys in G])
    W=np.empty((4,r+4,121))
    active=[]
    for j in range(4):
        a=np.flatnonzero(J[j].any(axis=1)).tolist()
        active.append(a)
        W[j]=np.vstack([e,U[j].T,dm[j^2],msg[j,a]])
    # Each row acts on a C-order double leg. Keep the vacuum and three exact field modes.
    W=W.reshape(4,-1,11,11)*np.outer(s,s)**(-.5)
    n=r+4
    def double(i,j):
        return np.einsum('aik,bjl->abijkl',W[i],W[j]).reshape(n*n,121,121)
    L=double(0,1)
    Z2=double(2,3).reshape(n*n,-1).T
    F=K.reshape(16,121,121)
    O=((H-base*np.eye(16))@K.reshape(16,-1)).reshape(16,121,121)
    packed=np.zeros((6,n*n,n*n))
    for i in range(0,n*n,40):
        B1=L[i:i+40]
        X=np.zeros((6,len(B1),121,121))
        for p in range(16):
            Y=F[p].T@B1
            Q1=Y@F[p]
            X[0]+=Q1
            X[1]+=Y@O[p]
            for a in range(4):X[2+a]+=spin[a,p]*Q1
        packed[:,i:i+len(B1)]=alpha*(X.reshape(6*len(B1),-1)@Z2).reshape(6,len(B1),-1)
    packed=packed.reshape((6,)+(n,)*4)
    assert abs(packed[0,0,0,0,0]-alpha)<1e-8
    L=Z2=None
    leaf={}
    for m in range(3,16):
        if m.bit_count()<2:continue
        d=legs(m)
        ind=[slice(1,1+r) if j in d else 0 for j in range(4)]
        def pick(a=0,k=None,b=None):
            ix=ind.copy()
            if k is not None:ix[k]=b
            return packed[(a,*ix)].copy()
        X=pick()
        if len(d)==2:assert np.linalg.norm(X-U[d[0]].T@trace(d)@U[d[1]])<1e-11
        Y=pick(1)
        for j in legs(15^m):
            Y+=pick(0,j,r+1)-edge[j]*X
            for t,a in enumerate(active[j]):Y+=pick(2+a,j,r+2+t)
        F={}
        for i,j in enumerate(d):
            sub=pick(0,j,slice(0,1))
            if len(d)==2:sub*=0
            F[j,-3]=sub
            F[j,-4]=np.expand_dims(np.tensordot(dm[j^2]@U[j],X,(0,i)),i)
            for a in active[j]:
                p=pick(2+a,j,slice(0,r+1))
                p-=sub*np.reshape(np.r_[e@one[j,a],one[j,a]@U[j]],[1 if l!=i else r+1 for l in range(len(d))])
                F[j,a]=p
        leaf[m]=X,Y,F
    return Model(leaf,edge,J,R)

def geometry(t,ms):
    if t==1:return ((0,0),)
    h=2 if t<6 else 3
    c=[(i,0) for i in range(h)]+[(i,1) for i in reversed(range(h))]
    if t==7:c=[(v,u) for u,v in c]
    if t==5:
        p,=[near(z,k) for z,m in zip(c,ms) for k in legs(m) if near(z,k) not in c]
        c.append(p)
    return tuple(c)

def network(c,ms):
    parts=[]
    for p,m in zip(c,ms):
        L=[key(p,d) for d in legs(m)]
        parts.append((m,tuple(L),dict(zip(L,legs(m)))))
    return parts

class Model:
    def __init__(self,leaf,edge,J,R):
        self.leaf,self.edge,self.J,self.R=leaf,edge,J,R
        self.terms={}
        for k in range(4):
            self.terms[k]=[(-3,-4,-1.),(-4,-3,-1.)]+[(a,b,J[k,a,b]) for a,b in zip(*np.nonzero(J[k]))]
    def group(self,c,ms,closed=False):
        parts=network(c,ms)
        tree={}
        info={}
        for j,(m,L,ds) in enumerate(parts):
            tree[j]=None
            info[j]=L,ds
        alive=list(tree)
        while len(alive)>1:
            best=None
            for x,i in enumerate(alive):
                for j in alive[:x]:
                    L=info[i][0]
                    R=info[j][0]
                    a=set(L)&set(R)
                    if a:
                        z=len(L)+len(R)-2*len(a)
                        score=(z,z+len(a),-len(a),i,j)
                        if best is None or score<best:best=score
            if best is None:raise ArithmeticError('disconnected')
            z,work,_,i,j=best
            if z>4 or work>6:raise Stop()
            L,F=info[i]
            R,H=info[j]
            mid=[k for k in L if k in H]
            out=tuple(k for k in L+R if k not in mid)
            q=len(tree)
            tree[q]=i,j,mid
            info[q]=out,{k:(F if k in F else H)[k] for k in out}
            alive.remove(i)
            alive.remove(j)
            alive.append(q)
        root,=alive
        L,ds=info[root]
        assert len(L)<=3 and (len(L)==0)==closed
        @lru_cache(None)
        def calc(t,w=None):
            if tree[t] is None:
                m,_,d=parts[t]
                X,Y,F=self.leaf[m]
                if w is None:return X
                if w==-1:return Y
                q,z=w
                return F[d[q],z]
            i,j,mid=tree[t]
            u,a=info[i]
            v,b=info[j]
            axes=([u.index(q) for q in mid],[v.index(q) for q in mid])
            def mul(l=None,r=None):return np.tensordot(calc(i,l),calc(j,r),axes=axes)
            if w is None:return mul()
            if w!=-1:return mul(w,None) if w[0] in a else mul(None,w)
            ans=mul(-1,None)+mul(None,-1)-sum(self.edge[a[q]] for q in mid)*calc(t)
            for q in mid:
                k=a[q]
                assert b[q]==k^2
                for z,h,f in self.terms[k]:ans+=f*mul((q,z),(q,h))
            return ans
        try:
            X=calc(root)
            Y=calc(root,-1)
            if closed:return float(X),float(Y)
            ext={q: (next(i for i,(_,W,_) in enumerate(parts) if q in W),ds[q]) for q in L}
            F={}
            for q in L:
                k=ds[q]
                for z in [-3,-4]+np.flatnonzero(self.J[k].any(axis=1)).tolist():
                    F[L.index(q),z]=calc(root,(q,z))
            return X,Y,F,list(ext.values())
        finally:calc.cache_clear()
    def transformed(self,X,D,s,skip=None):
        for j,k in enumerate(D):
            if j!=skip:X=move(X,self.R[s,k],j)
        return X
    def group_prices(self,t,ms):
        if t==1:
            m,=ms
            X,Y,F=self.leaf[m]
            D=legs(m)
            F={(D.index(k),z):v for (k,z),v in F.items()}
            p=[(0,k) for k in D]
        else:
            X,Y,F,p=self.group(geometry(t,ms),ms)
            D=[k for i,k in p]
        def price(X,i=None):
            a=[]
            for s,orient in enumerate(sweeps):
                A=self.transformed(X,D,s,i)
                if len(D)>3:a.append(float(np.linalg.norm(A)))
                else:a.append(dirnorm(A,D,orient))
            return a
        f={e:[0.]*12 for e in p}
        for (i,z),V in F.items():
            # Crossing spin keeps the original vacuum and active coordinates.
            x=0 if z==-3 else 2 if z==-4 else 4+2*z
            f[p[i]][x:x+2]=price(V,i)
        return price(X)+price(Y),f
    def pair(self,d,m,n):
        k=d+2
        D=[i for i in legs(m) if i!=k]+[i for i in legs(n) if i!=d]
        ans=[]
        for s,orient in enumerate(sweeps):
            def cols(m,k):
                X,Y,F=self.leaf[m]
                L=legs(m)
                i=L.index(k)
                def a(z):return matrix(self.transformed(z,L,s,i),i).T
                return {-1:a(X),-2:a(Y),**{z:a(v) for (j,z),v in F.items() if j==k}}
            A,B=cols(m,k),cols(n,d)
            terms=[(-1,-1,-self.edge[k])]+self.terms[k]
            def cost(terms):
                if len(D)<=3:
                    T=sum(c*(A[a]@B[b].T) for a,b,c in terms)
                    return dirnorm(T.reshape((self.R.shape[-1],)*len(D)),D,orient)
                X=np.hstack([c*A[a] for a,b,c in terms])
                Y=np.hstack([B[b] for a,b,c in terms])
                return float(np.sqrt(np.sum((X.T@X)*(Y.T@Y))))
            ans.append([cost(terms),cost(terms+[(-1,-2,1.),(-2,-1,1.)])])
        return np.array(ans).T.ravel().tolist()
    def table(self,base,label):
        rows=[]
        ports={}
        ratios={}
        singles={}
        for row in data:
            tag,*z=row
            if tag=='GROUP':
                i,t,*a=z
                ms=tuple(a[:-4])
                v,f=self.group_prices(t,ms)
                if t==1:
                    v[:2]=base['one'][:,ms[0]].tolist()
                    singles[ms[0]]=v[:2]
                for (j,k),w in f.items():ports[i,j,k]=w
                for h,h0 in enumerate((0,2)):
                    ratios.setdefault((t,h),[]).extend(np.array(v[h0:h0+2])*SCALE/np.array(a[-4:][h0:h0+2]))
                new=[tag,i,t,*ms,*up(v)]
            elif tag=='PAIR':
                m,n,d,*a=z
                u=base[('horizontal','vertical')[d]][:,m,n].tolist()
                v=self.pair(d,m,n)
                new=[tag,m,n,d,*up(u+v)]
                ratios.setdefault((2,0),[]).extend(np.array(u)*SCALE/np.array(a[:2]))
                ratios.setdefault((2,1),[]).extend(np.array(v)*SCALE/np.array(a[2:]))
            elif tag=='PORT':
                i,j,k,*a=z
                v=ports[i,j,k]
                for l in range(12):
                    if l>=4 and not self.J[k,(l-4)//2].any():v[l]=a[l]/SCALE
                    if a[l]>0 and v[l]>0 and a[l]<(7<<60):ratios.setdefault(('port',l//2 if l<4 else 2),[]).append(v[l]*SCALE/a[l])
                new=[tag,i,j,k,*up(v)]
            elif tag=='J':
                k,a,b,_=z
                assert self.J[k,a,b]>0
                new=[tag,k,a,b,*up([self.J[k,a,b]])]
            elif tag=='CENTER':
                k,_=z
                new=[tag,k,*up([abs(self.edge[k])])]
            else:raise ValueError(tag)
            rows.append(new)
        assert len(ports)==1088
        for key,vals in ratios.items():
            note(label,key,'median q10 q90 max',np.round(np.quantile(vals,[.5,.1,.9,1.]),6))
        note(label,'table',len(rows))
        return rows

def up(v):
    assert min(v)>=0 and np.isfinite(v).all()
    return [int(np.ceil(z*SCALE)) for z in v]

def base_prices(name):
    if name=='k2':return dict(np.load(D/'k2-full.npz'))
    ans={'one':np.zeros((2,16)),'horizontal':np.zeros((2,16,16)),'vertical':np.zeros((2,16,16))}
    for tag,*z in data:
        if tag=='GROUP' and z[1]==1:ans['one'][:,z[2]]=np.array(z[-4:-2])/SCALE
        if tag=='PAIR':
            m,n,d,x,y,*_=z
            ans[('horizontal','vertical')[d]][:,m,n]=np.array([x,y])/SCALE
    return ans

def graph_parts(M):
    v,u=np.nonzero(M)
    return [(int(x),int(y)) for y,x in zip(v,u)],[int(M[y,x]) for y,x in zip(v,u)]

def control(model,name):
    c,ms=graph_parts(np.array([[12,9],[6,3]]))
    x,y=model.group(c,ms,True)
    ref=(.0011727636468,-.002203202018) if name=='k2' else (.000749018249,-.001772107164)
    note(name,'square',x,y,'ratios',x/ref[0],y/ref[1])
    # A dropped link must not survive the end-point test.
    try:model.group(c,[8]+ms[1:],True)
    except (AssertionError,KeyError):pass
    else:raise AssertionError('dropped link accepted')
    note('bad square rejected')

def scan_small(label,model,tab,b):
    points=[]
    for w in range(2,5):
        for n,M in env['fin_graphs'](w,11):
            for tr in range(1+(w!=M.shape[1])):
                a,h=env['fin_price'](M,tr,tab)
                for j,m in enumerate(M):
                    T=((m.T&5)<<1)|((m.T&10)>>1) if tr else m
                    points.append((n,T,int(a[j]),int(h[j])))
    assert len(points)==513
    plain=np.zeros(2)
    reduced=np.zeros(2)
    pure=np.zeros(2)
    took=0
    limit=monotonic()+9
    for n,T,a,h in sorted(points,key=lambda t:-t[3]):
        u=np.array([n*b**(n-1),b**n])*1e6
        x,y=a/2**66,h/2**66
        plain+=u*[x,y]
        if model is not None and monotonic()<limit:
            try:
                p,q=model.group(*graph_parts(T),closed=True)
                took+=1
                pure+=u*[abs(p),abs(q)]
                x,y=min(x,abs(p)),min(y,abs(q))
            except Stop:pass
        reduced+=u*[x,y]
    note(label,'small 8-11 count',len(points),'tiles',plain,'direct count',took,'direct abs subset',pure,'minimum',reduced)
    return plain,reduced

def scan(label,rows,model,nmax=17,rate=16,control=False):
    tab=env['fin_prepare'](rows)
    b=625/624
    out={'small':scan_small(label,model,tab,b)}
    rng=np.random.default_rng(67941)
    count=np.zeros(6,int)
    selected=np.zeros(6,int)
    stats=np.zeros((6,2))
    sums2=np.zeros_like(stats)
    nmin=12
    for w in range(2,1+(nmax-2)//2):
        for n,M in env['fin_graphs'](w,nmax):
            i=n-nmin
            for tr in range(1+(w!=M.shape[1])):
                count[i]+=len(M)
                f=1 if n<=15 else rate
                T=M if f==1 else M[rng.integers(0,f,len(M))==0]
                selected[i]+=len(T)
                if not len(T):continue
                a,h=env['fin_price'](T,tr,tab)
                assert (a>0).all() and (h>0).all()
                W=np.array([n*b**(n-1),b**n])*1e6/2**66
                Y=np.stack([a,h],axis=1)*W
                stats[i]+=f*Y.sum(0)
                sums2[i]+=f*(f-1)*(Y**2).sum(0)
        note(label,'w',w,'counts',count.tolist(),'partial',stats.sum(0))
    expected=[1927,6616,28942,100716,406185,1441676]
    assert count[:nmax-11].tolist()==expected[:nmax-11]
    for n in range(12,nmax+1):
        j=n-12
        note(label,'n',n,'drawn',selected[j],'of',count[j],'W,D',stats[j],'estimated SE',np.sqrt(sums2[j]))
    note(label,'all 12-17' if nmax==17 else 'subtotal 12 to '+str(nmax),stats.sum(0),'SE',np.sqrt(sums2.sum(0)))
    out['bills']=stats
    out['var']=sums2
    return out

def reference():
    v=json.loads((S/'lead'/'rotated.json').read_text())['finite']
    t=np.array([[n*(625/624)**(n-1)*a,(625/624)**n*b] for n,(cnt,a,b) in enumerate(v,12)])*1e6/2**66
    note('sprint C4 full caps retitled to b=625/624',t,t.sum(0))
    return t

def run(out,r,rate,mode):
    old=reference()
    allowance=json.loads((A/'rank2'/'compact6.json').read_text())
    room=np.array([float(Q(allowance['remaining'][k])) for k in ('positive_rooted','negative_rooted','energy_per_cell')])*1e6
    note('room after rank two',room)
    diag={}
    for name in ('k2','lp3'):
        label=name+'-r'+str(r)
        model=build(name,r)
        control(model,name)
        prices=model.table(base_prices(name),label)
        path=out/(label+'.json')
        with path.open('x') as f:json.dump(prices,f,separators=(',',':'))
        note('saved',path,hashlib.sha256(path.read_bytes()).hexdigest())
        if mode=='table':continue
        if name=='lp3' and monotonic()-T0>90:
            note('time threshold, stopping before LP3 census')
            return
        nmax=15 if mode=='short' else 17
        diag[name]=scan(label,prices,model,nmax,rate)
        if name=='k2':
            u=diag[name]['bills'].sum(0)+diag[name]['small'][1]
            note(label,'raw 8 to',nmax,u,'remaining',room-u[[0,0,1]])
            if monotonic()-T0>86:
                note('time threshold, stopping before LP3')
                return
    if not diag:return
    a,h=diag['k2'],diag['lp3']
    calibrated=old[:nmax-11]*a['bills'][:nmax-11]/h['bills'][:nmax-11]
    u=calibrated.sum(0)+a['small'][1]
    note('calibrated ratios per n',a['bills'][:nmax-11]/h['bills'][:nmax-11])
    note('calibrated 12 to',nmax,calibrated,'sum',calibrated.sum(0))
    note('calibrated with K2 projected small',u,'remaining',room-u[[0,0,1]])
    note('exploratory estimates only, excludes all n>=',nmax+1,'and boundary')

if __name__=='__main__':
    d=HERE/sys.argv[1]
    assert d.parent==HERE and d.name not in ('.','..')
    d.mkdir()
    run(d,int(sys.argv[2]),int(sys.argv[3]),sys.argv[4])
