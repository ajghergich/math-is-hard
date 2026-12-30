"""Average three rotated representatives of a full-size marked pair."""
from pairwise import *
from lift import rotation
from collections import Counter

class Endpoint:
    def __init__(self,dev,m,j):
        self.m,self.j=m,j
        self.keys=(-1,-2,*spins(dev,j),-3,-4)
        self.base=Gram(dev,j)
        self.cross={k:np.zeros_like(x) for k,x in self.base.Z.items()}
        self.squares=Counter()
        self.dev=dev
        self.R=dev.R
        self.ix=dev.ix
        if m==15:self.high()
        else:self.low()
        self.base.finish()
        for a in self.keys:
            norm0=float(np.trace(self.base.Z[a,a]))
            assert abs(norm0-self.squares[a])<1.e-8,(m,j,a,norm0,self.squares[a])
        if m==15:note('rotated column squares agree',m,j,max(self.squares.values()))
    def add(self,u,A,v,B,mirror):
        # The columns on the two sides may occupy different charges.
        def order(Z,x):
            n=0
            ids={}
            for a in Z:
                t=np.array([0]) if a in (-3,-4) else x
                assert len(t)==Z[a].shape[1]
                ids[a]=(t,slice(n,n+len(t)))
                n+=len(t)
            return n,ids
        m,a=order(A,u)
        n,b=order(B,v)
        X=np.zeros((m,n))
        for k in range(0,len(A[-1]),16384):
            L=np.hstack([y[k:k+16384] for y in A.values()])
            R=np.hstack([y[k:k+16384] for y in B.values()])
            X+=L.T@R
        for f,(i,r) in a.items():
            for g,(l,s) in b.items():
                H=self.cross[f,g]
                H[np.ix_(i,l)]+=X[r,s]
                if mirror:H[np.ix_(self.base.rev[i],self.base.rev[l])]+=X[r,s]
    def low(self):
        dev,m,j=self.dev,self.m,self.j
        L=legs(m)
        t=L.index(j)
        T=columns(dev,m,j)
        pieces=[]
        for k,A in T.items():
            ix=[dev.idx[c*dev.sign[u]] for u,c in zip(L,k)]
            u=ix.pop(t)
            pieces.append((ix,u,A))
            self.base.add(u,A,False)
        for a in self.keys:
            n=1 if a in (-3,-4) else 144
            X=np.zeros((144,)*(len(L)-1)+(n,))
            for ix,u,A in pieces:
                if a not in A:
                    assert n==1
                    continue
                z=np.ix_(*ix,u if n==144 else [0])
                X[z]=A[a].reshape(*(len(x) for x in ix),len(u) if n==144 else 1)
            for i in range(len(L)-(n==1)):X=move(X,self.R,i)
            self.squares[a]=float(np.vdot(X,X))
            v=np.arange(n)
            for ix,u,A in pieces:
                B=X[np.ix_(*ix,v)].reshape(-1,n)
                self.add(u,A,v,{a:B},False)
    def high(self):
        dev,j=self.dev,self.j
        iu=self.R@dev.iu[j^2]
        iz={a:self.R@dev.iz[j,a] for a in spins(dev,j)}
        kt={a:.5*dev.K[np.arange(16)^(8>>a)] for a in iz}
        def rotated(q,A):
            ls,make=blocks(dev,self.ix,q,None)
            v=ls[j]
            B={}
            for a,ket in kt.items():
                Y=make(ket)
                for i,e in enumerate(ls):
                    if i==j:continue
                    if not q[i]:project(Y,dev.e[e],i)
                    Y=move(Y,dev.W[i][np.ix_(e,e)],i)
                U=matrix(Y,j).T
                if -3 in A:U-=A[-3]*iz[a][v]
                B[a]=U
            return v,B
        def count(B,mirror):
            for a,U in B.items():self.squares[a]+=(1+int(mirror))*float(np.vdot(U,U))
        for z in product(range(-2,3),repeat=4):
            if sum(z)!=0 or z<tuple(-a for a in z):continue
            t,A=four_columns(dev,j,self.ix,z)
            self.base.add(t,A,any(z))
            B={-1:A[-1],-2:A[-2],-4:A[-1]@iu[t,None]}
            if -3 in A:B[-3]=A[-3]
            count(B,any(z))
            self.add(t,A,t,B,any(z))
            del B
            for h in (-1,1):
                if abs(z[j]+h)>2:continue
                q=z[:j]+(z[j]+h,)+z[j+1:]
                v,B=rotated(q,A)
                count(B,any(z))
                self.add(t,A,v,B,any(z))
                del B
            del A
        # The missing profiles have no longitudinal rows. Include their
        # transverse squares to check the complete weighted rotations.
        for q in product(range(-2,3),repeat=4):
            if sum(q)==-1 and q[j]==2:
                v,B=rotated(q,{})
                count(B,True)

def evaluate(dev,X,Y,k,twist):
    m,n=X.m,Y.m
    assert X.j==k and Y.j==k-2
    cost={}
    parts=[(-4,-3,-1),(-3,-4,-1),*dev.contact(k)]
    D=[j for j in legs(m) if j!=k]+[j for j in legs(n) if j!=k-2]
    for h in (-2,-1):
        coef=-dev.ib[k]
        if twist:coef=0. if h==-2 else coef-.5*sum(dev.ib[j] for j in D)
        ext=[] if h==-2 else [(-1,-2,1),(-2,-1,1)]
        terms=parts+ext+[(-1,-1,float(coef))]
        p=delta=0.
        eps=9.e-6
        for a,b,c in terms:
            x,y=X.base.f[a]+2.e-5,Y.base.f[b]+2.e-5
            p+=abs(float(c))*x*y
            delta+=abs(float(c))*eps*(x+y+eps)
        delta=1.0001*(delta+1.e-9*p+1.e-17)
        def total(G,H):
            return sum(float(c)*float(z)*float(np.sum(G[a,u]*H[b,v])) for a,b,c in terms for u,v,z in terms)
        v=total(X.base.Z,Y.base.Z)
        q=total(X.cross,Y.cross)
        r=(v+2*q)/3
        assert -1.e-8<r<=v+1.e-8 and v>0
        rnd=4.e-9*p*p+1.e-22
        upper=sqrt(v+rnd)+delta
        estimate=sqrt(max(r,0.)+rnd+2.0001*upper*delta+1.0001*delta**2)+1.e-15
        cost[h]=(sqrt(v),sqrt(max(r,0.)),estimate)
    return cost

def control(dev,m,n,a,y):
    ms=(m,n)
    net=network(((0,0),near((0,0),a+2)),ms)
    ext={q:j for p,l,d in net for q,j in d.items()}
    run=dev.group([list(L) for _,L,_ in net],ms,True)
    peak=0.
    for h in (-2,-1):
        X,f,r,L=run(h)
        D=[ext[q] for q in L]
        Y=dev.apply(X,D)
        v=norms(Y)
        c=norms(dev.scalar(Y,D))
        peak=max(peak,abs(v-y[h][0]),abs(c-y[h][1]))
        assert peak<1.e-8,(m,n,a,h,v,c,y[h])
    return peak

def main(args):
    path=HERE/args.file
    assert path.parent==HERE and path.suffix=='.json' and not path.exists()
    dev=Runtime(16)
    dev.R=rotation(12)
    assert norm(dev.R.T@dev.R-np.eye(144))<1.e-12
    dev.ix=grouped_indices(dev)
    G={}
    def get(m,j):
        if (m,j) not in G:G[m,j]=Endpoint(dev,m,j)
        return G[m,j]
    rows=[]
    for high in (False,True):
        peak=0.
        for m,n,a in PAIRS:
            if (15 in (m,n))!=high:continue
            X,Y=get(m,2+a),get(n,a)
            y=evaluate(dev,X,Y,a+2,False)
            z=evaluate(dev,X,Y,a+2,True)
            if m.bit_count()+n.bit_count()<=5:
                peak=max(peak,control(dev,m,n,a,y))
            else:
                rows.append(dict(m=m,n=n,a=a,raw=[y[h][0] for h in (-2,-1)],adj=[y[h][1] for h in (-2,-1)],
                                 upper=prices([y[h][2] for h in (-2,-1)]),shift=prices([z[h][2] for h in (-2,-1)])))
        if not high:
            note('54 direct Gram controls max discrepancy',peak)
            assert len(rows)==18
            if args.low:break
            dev.clear()
            gc.collect()
    for x in ((2,4),(3,3),(3,4),(4,4)):
        data=[np.array(r['upper'])/SCALE/r['raw'] for r in rows if tuple(sorted((r['m'].bit_count(),r['n'].bit_count())))==x]
        if data:note(x,'count',len(data),'link,whole ratio min median max',np.quantile(data,[0,.5,1],axis=0))
    assert len(rows)==(18 if args.low else 44)
    out=summary(dev,'rotation',dict(rows=rows))
    with path.open('x') as f:json.dump(out,f,separators=(',',':'),allow_nan=False)
    note('wrote',path.name,state.digest(path))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('file')
    p.add_argument('--low',action='store_true')
    main(p.parse_args())
