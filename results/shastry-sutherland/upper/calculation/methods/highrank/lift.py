"""Compare projected charges to exact-size two-leg controls at d=11 and d=12.

Use this module for screening only. It does not enclose floating point error.
"""
from project import *
import tail
import math
import inspect

def active(name):
    if name in ('lp3','k2'):
        g,K,s,G,alpha=raw_state(name)
        base=base_prices(name)
        target=(.0011727636468,-.002203202018) if name=='k2' else (.000749018249,-.001772107164)
    else:
        lead=P/'lead'
        prices=D/(name+'-native.npz')
        if not prices.exists():prices=HERE/prices.name
        base=dict(np.load(prices))
        W=lead/(name+'-W.npy')
        S=lead/(name+'.npy')
        log=lead/(name+'-p.log')
        assert str(base['input_sha256'])==state.digest(S)
        assert str(base['gauge_sha256'])==state.digest(W)
        entries=[json.loads(s) for s in log.read_text().splitlines() if s.startswith('{')]
        first=next(v for v in entries if v['stage']=='source')
        g=float(Q(first['g']))
        square=next(v for v in entries if v['stage']=='full square')
        target=[sum(square[x])*.5 for x in ('ordinary','derivative')]
        code=tuple(first['js'])
        assert code==(0,1,1,1,0,0) and str(base['js'])=='011100'
        Xi,s,*_=state.raw(S,code)
        alpha=Q(first['a'])
        sid=state.log_context.state_id(Xi,s,alpha)
        assert sid==first['identifier'] and first['source']==state.digest(S)
        note(name,'source',state.digest(S),'chart',sid,'g',first['g'],'native',state.digest(prices))
        K=Xi.astype(float)*2.**(-state.T.BITS)
        bins=np.array([1,1,2,1,1,2,1,1,2,1,1,1])
        for j in range(4):np.moveaxis(K,j+1,-1)[:]*=np.sqrt(bins)
        s=np.array(s,float)
        G=np.broadcast_to(np.load(W),(2,4,144,144))
        alpha=float(alpha)
    assert np.linalg.norm(G[:,2:].swapaxes(-1,-2)@G[:,:2]-np.eye(len(s)**2))<1e-7
    return g,K,s,G,alpha,base,np.array(target)

def magnetic(d):
    assert d in (11,12)
    w=np.array([0,1,0,-1,1,0,-1,1,0,-1,0,0][:d])
    return np.subtract.outer(w,w).ravel()

def scalar_channels(e,d):
    eye=np.eye(d*d)
    jj=(0,10) if d==11 else (0,10,11)
    X=np.array([eye[d*a+b] for a,b in product(jj,repeat=2)]+[sum(eye[d*(a+j)+b+j] for j in range(3))/np.sqrt(3) for a,b in product((1,4,7),repeat=2)])
    assert np.linalg.norm(X@X.T-np.eye(len(X)))<1e-12
    z=X@e
    assert abs(z@z-1)<1e-12
    return X.T@np.linalg.qr(z[:,None],mode='complete')[0][:,1:]

def gauge(U,G):
    return np.stack([[np.linalg.cholesky((Y@u).T@(Y@u)).T for Y,u in zip(Ys,U)] for Ys in G])

def wrap(X,d):
    return X.reshape((d,)*4).transpose(0,2,1,3).reshape(d*d,d*d)

class Device:
    def __init__(self,name):
        self.name=name
        g,K,s,G,alpha,prices,target=active(name)
        self.g,self.K,self.s,self.G,self.alpha,self.prices=g,K,s,G,alpha,prices
        spin,Z,H,J=ops(g)
        self.spin,self.Z,self.H,self.J=spin,Z,H,J
        d=self.d=len(s)
        q=self.q=d*d
        e=self.e=np.diag(s).ravel()
        W=self.W=np.outer(s,s)**(-.5)
        P0=self.P0=np.eye(q)-np.outer(e,e)
        one=self.one=np.stack([[self.trace((j,),z) for z in Z] for j in range(4)])
        msg=self.msg=J@one[[2,3,0,1]]
        edge=self.edge=(one*msg).sum((1,2))
        base=self.base=float(self.trace((),H))
        M=np.eye(4*q).reshape(4,q,4,q)
        V=np.stack([self.trace((i,),H) for i in range(4)])
        rot=self.rot={}
        for i in range(4):
            for j in range(i+1,4):
                X=P0@self.trace((i,j))@P0
                S0=np.stack([self.trace((i,j),z) for z in Z])
                rot[i,j]=[X,None,S0]
                M[i,:,j^2,:]-=X
                M[j,:,i^2,:]-=X.T
                V[i]+=(S0@msg[j,:,:,None]).sum(0).ravel()
                V[j]+=(S0.transpose(0,2,1)@msg[i,:,:,None]).sum(0).ravel()
        dm=self.dm=np.linalg.solve(M.reshape(4*q,4*q),(V@P0).ravel()).reshape(4,q)
        assert np.linalg.norm(dm@e)<1e-9
        note(name,'tree excess, field',1e6*(base+.5*sum(edge)+1.5),np.linalg.norm(dm))
        C=self.C=np.zeros((4,4,q,q))
        for (i,j),row in rot.items():
            X,_,S0=row
            a,b=legs(15-(1<<i)-(1<<j))
            F=K.transpose(0,a+1,b+1,i+1,j+1).reshape(16,d,d,q)
            def field(k):return ((spin.T@msg[k]+dm[k^2]).reshape(16,d,d)*W)
            R=(field(a)@F.reshape(16,d,-1)).reshape(F.shape)+(field(b)[:,None]@F)
            H0=alpha*wrap(R.reshape(-1,q).T@F.reshape(-1,q),d)*W.ravel()[:,None]*W.ravel()
            Y=row[1]=P0@(self.trace((i,j),H)+H0)@P0-(base+edge[a]+edge[b])*X
            for t,T in enumerate((X,Y)):
                C[i,t]+=T@T.T
                C[j,t]+=T.T@T
            for A0 in S0:
                C[i,2]+=(P0@A0)@(P0@A0).T
                C[j,2]+=(A0@P0).T@(A0@P0)
        for i in range(4):C[i,3]=np.outer(dm[i^2],dm[i^2])
        u=np.linalg.qr(e[:,None],mode='complete')[0][:,1:]
        self.full=self.two([u]*4)
        self.cases=[graph_parts(np.array(m)) for m in [[[12,9],[6,3]],[[12,5,9],[6,5,3]],[[12,9],[10,10],[6,3]]]]
        self.ref=np.array([self.full.group(*p,closed=True) for p in self.cases])
        note(name,'full native active space square and rectangles',self.ref)
        assert np.max(np.abs(self.ref[0]-target))<1e-9
        inv=self.two([scalar_channels(e,d)]*4)
        mx=np.max([[np.linalg.norm(inv.transformed(Z,legs(m),s),2) for Z in t[:2]] for m,t in inv.leaf.items() for s in range(2)],axis=0)
        self.special=[*mx,max(abs(edge))]
        note(name,'bridge and site mark, center',self.special)
    def trace(self,L,O=None):
        n=len(L)
        d=self.d
        A=self.K.transpose([j+1 for j in L]+[0]+[j+1 for j in range(4) if j not in L])
        A=A.reshape(d**n,16,-1)
        F=A if O is None else O@A
        Y=(F.reshape(d**n,-1)@A.reshape(d**n,-1).T)*self.alpha
        Y=Y.reshape((d,)*(2*n)).transpose([k for j in range(n) for k in (j,n+j)]).reshape((d*d,)*n)
        for j in range(n):np.moveaxis(Y,j,-1)[:]*=self.W.ravel()
        return Y
    def two(self,U):
        J,e,dm=self.J,self.e,self.dm
        leaf={}
        for (i,j),(X,Y,S0) in self.rot.items():
            T,U0=U[i],U[j]
            A=T.T@X@U0
            M=T.T@Y@U0
            F={(i,-3):np.zeros((1,A.shape[1])),(j,-3):np.zeros((A.shape[0],1)),
               (i,-4):(dm[i^2]@U[i^2]@A)[None,:],(j,-4):(A@U[j^2].T@dm[j^2])[:,None]}
            for z,P1 in enumerate(S0):
                if J[i,z].any():F[i,z]=np.column_stack((e,T)).T@P1@U0
                if J[j,z].any():F[j,z]=T.T@P1@np.column_stack((e,U0))
            leaf[(1<<i)+(1<<j)]=A,M,F
        return Model(leaf,self.edge,J,gauge(U[2:]+U[:2],self.G))
    def space(self,kind,r,w,x,h):
        P0=self.P0
        Z=P0@(self.C[:,0]+w*self.C[:,1]+x*self.C[:,2]+h*self.C[:,3])@P0
        U=[None]*4
        if kind=='orthogonal':
            for i in range(2):
                _,F=np.linalg.eigh(Z[i]+Z[i^2])
                U[i]=U[i^2]=F[:,-r:]
        elif kind=='balanced':
            def square_root(B):
                s,u=np.linalg.eigh(B)
                return u*np.sqrt(np.maximum(s,0.))
            for i in range(2):
                A,B=square_root(Z[i]),square_root(Z[i^2])
                F,s,V=np.linalg.svd(A.T@B,full_matrices=False)
                U[i]=(B@V[:r].T)/np.sqrt(s[:r])
                U[i^2]=(A@F[:,:r])/np.sqrt(s[:r])
        else:raise ValueError(kind)
        for i in range(4):
            assert np.linalg.norm(U[i].T@self.e)<1e-8
            assert np.linalg.norm(U[i].T@U[i^2]-np.eye(r))<1.e-8
        return U
    def select(self,rmax=27,method='either'):
        best=None
        for kind in ('orthogonal','balanced'):
            if method not in ('either',kind):continue
            for weights in ((0.,0.,0.),(.35,.1,1.),(.2,.25,.35),(.7,.08,1.)):
                U0=self.space(kind,rmax,*weights)
                trials=[]
                for r in range(rmax-3,rmax+1):
                    U=[u[:,:r] if kind=='balanced' else u[:,-r:] for u in U0]
                    model=self.two(U)
                    y=np.array([model.group(*p,closed=True) for p in self.cases])
                    z=y/self.ref
                    # Use only rank-one controls. Target the leading square and rectangle.
                    err=np.max(abs(z-1)*np.array([[1,1],[.5,.5],[.5,.5]]))+.008*(rmax-r)
                    trials.append((r,err))
                    if best is None or err<best[0]:best=(err,(kind,r,*weights),z,U)
                note(self.name,kind,weights,'rank and score',np.round(trials,4).tolist())
        v,s,z,U=best
        note(self.name,'selected',s,'score',v,'ratios',z)
        self.selection=s
        return U
    def projected(self,U):
        # Keep the original field and active leg order of project.build.
        r=U[0].shape[1]
        V=U[2:]+U[:2]
        d,q=self.d,self.q
        K,s,e,alpha,dm,msg,H,base,edge,spin,J=self.K,self.s,self.e,self.alpha,self.dm,self.msg,self.H,self.base,self.edge,self.spin,self.J
        active=[np.flatnonzero(j.any(axis=1)).tolist() for j in J]
        W=np.stack([np.vstack([e,U[j].T,dm[j^2],msg[j,active[j]]]) for j in range(4)])
        W=W.reshape(4,-1,d,d)*self.W
        n=r+4
        def double(i,j):
            return np.einsum('aik,bjl->abijkl',W[i],W[j]).reshape(n*n,q,q)
        L=double(0,1)
        Z2=double(2,3).reshape(n*n,-1).T
        F=K.reshape(16,q,q)
        O=((H-base*np.eye(16))@K.reshape(16,-1)).reshape(16,q,q)
        packed=np.zeros((6,n*n,n*n))
        for i in range(0,n*n,32):
            B1=L[i:i+32]
            X=np.zeros((6,len(B1),q,q))
            for p in range(16):
                Y=F[p].T@B1
                Q1=Y@F[p]
                X[0]+=Q1
                X[1]+=Y@O[p]
                for a in range(4):X[2+a]+=spin[a,p]*Q1
            packed[:,i:i+len(B1)]=alpha*(X.reshape(6*len(B1),-1)@Z2).reshape(6,len(B1),-1)
        packed=packed.reshape((6,)+(n,)*4)
        assert abs(packed[0,0,0,0,0]-alpha)<1e-8
        del B1,L,Z2
        leaf={}
        two=self.two(U)
        for m in range(3,16):
            if m.bit_count()<2:continue
            dd=legs(m)
            ind=[slice(1,1+r) if j in dd else 0 for j in range(4)]
            def pick(a=0,k=None,b=None):
                ix=ind.copy()
                if k is not None:ix[k]=b
                return packed[(a,*ix)].copy()
            X=pick()
            Y=pick(1)
            for j in legs(15^m):
                Y+=pick(0,j,r+1)-edge[j]*X
                for t,a in enumerate(active[j]):Y+=pick(2+a,j,r+2+t)
            F={}
            for i,j in enumerate(dd):
                sub=pick(0,j,slice(0,1))
                if len(dd)==2:sub*=0
                F[j,-3]=sub
                F[j,-4]=np.expand_dims(np.tensordot(dm[j^2]@V[j],X,(0,i)),i)
                for a in active[j]:
                    p=pick(2+a,j,slice(0,r+1))
                    p-=sub*np.reshape(np.r_[e@self.one[j,a],self.one[j,a]@U[j]],[1 if l!=i else r+1 for l in range(len(dd))])
                    F[j,a]=p
            leaf[m]=X,Y,F
            if len(dd)==2:
                x,y,f=two.leaf[m]
                assert max(np.linalg.norm(x-X),np.linalg.norm(y-Y),max(np.linalg.norm(F[k]-v) for k,v in f.items()))<1.e-9
        return Model(leaf,edge,J,gauge(V,self.G))

def rotation(d):
    r=np.eye(d)
    z=np.sqrt(.5)
    y=np.array([[.5,-z,.5],[z,0.,-z],[.5,z,.5]])
    for j in (1,4,7):r[j:j+3,j:j+3]=y
    return np.kron(r,r)

def two_link(dev,axis,m,n):
    i=axis+2
    j=axis
    a,=[z for z in legs(m) if z!=i]
    b,=[z for z in legs(n) if z!=j]
    def get(a,b):
        if a<b:return dev.rot[a,b]
        X,Y,S=dev.rot[b,a]
        return X.T,Y.T,S.transpose(0,2,1)
    X,Y,S=get(a,i)
    U,V,T=get(j,b)
    H=Y@U+X@V
    F=-dev.edge[i]*(X@U)+dev.P0@sum(dev.J[i,k,l]*(S[k]@T[l]) for k,l in zip(*np.nonzero(dev.J[i])))@dev.P0
    R=rotation(dev.d)
    # The site variation includes two spin-z fields and may have spin two.
    mag=magnetic(dev.d)
    ok=((1-2*(a>=2))*mag[:,None]+(1-2*(b>=2))*mag)==0
    assert np.linalg.norm(F[~ok])<1.e-10
    def scalar(X):
        assert np.linalg.norm(X[~ok])<1.e-9
        Y=(X+2*ok*(R@X@R.T))/3
        assert np.linalg.norm(Y-R@Y@R.T)<1.e-8
        return Y
    def prices(Q):
        return [dirnorm(dev.G[k,a]@Q@dev.G[k,b].T,[a,b],ori) for k,ori in enumerate(sweeps)]
    untwirled=np.array(prices(F)+prices(F+H))
    marked=np.array(prices(scalar(F))+prices(scalar(F+H)))
    chk=dev.full.pair(axis,m,n)
    assert max(abs(untwirled-chk))<1.e-8
    return marked,untwirled

def improve_two(dev,rows,marked=True):
    revised=[]
    group={}
    effects=[]
    for row in rows:
        tag,*z=row
        if tag=='GROUP' and z[1]==1 and z[2].bit_count()==2:
            v,f=dev.full.group_prices(1,(z[2],))
            group[z[0]]=f
            row=row[:-2]+up(v[2:])
        elif tag=='PORT' and z[0] in group:
            v=group[z[0]][z[1],z[2]]
            v=[u if u>0 else x/SCALE for u,x in zip(v,z[3:])]
            row=row[:4]+up(v)
        elif tag=='PAIR' and max(z[0].bit_count(),z[1].bit_count())==2:
            w,u=two_link(dev,z[2],z[0],z[1])
            effects.append(w/u)
            row=row[:-4]+up(w if marked else u)
        revised.append(row)
    assert len(group)==6 and len(effects)==18
    note(dev.name,'twirled/full absolute link and pair median, min, max',np.round(np.quantile(effects,[.5,0.,1.],axis=0),5))
    return revised

def panel(out,name,r,mode='sample'):
    dev=Device(name)
    U=dev.select(r)
    if mode=='screen':
        improve_two(dev,data)
        return
    model=dev.projected(U)
    prices=model.table(dev.prices,name)
    if name!='lp3':
        control=json.loads((out/'lp3-base.json').read_text())
        estimates=tail.adjusted(prices,control)
        # Undo LP3 coefficient changes on sites and pairs. Use the newly measured two-leg marks.
        rows=improve_two(dev,estimates)
    else:
        rows=prices
    path=out/(name+'-base.json')
    with path.open('x') as f:json.dump(prices,f,separators=(',',':'))
    note('base',name,state.digest(path))
    path=out/(name+'-fit.json')
    with path.open('x') as f:json.dump(rows,f,separators=(',',':'))
    note('fit',name,state.digest(path))
    with (out/(name+'-meta.json')).open('x') as f:
        json.dump(dict(name=name,selection=dev.selection,g=dev.g,special=list(map(float,dev.special)),checks=dev.ref.tolist()),f)
    if name=='lp3' or mode=='table':return
    diag=scan(name,rows,model,17,16)
    v=diag['bills'].sum(0)
    note(name,'size 12-17 calibrated by local reference, D with twirling on 2+2',v)
    note(name,'projected 8-17 direct minimum and all-tile',v+diag['small'][1],v+diag['small'][0])
    with (out/(name+'-sums.json')).open('x') as f:
        json.dump({k:np.array(w).tolist() for k,w in diag.items()},f)

if __name__=='__main__':
    out=HERE/sys.argv[1]
    assert out.parent==HERE and out.name not in ('.','..')
    import gc
    out.mkdir(exist_ok=True)
    for name in sys.argv[4:]:
        panel(out,name,int(sys.argv[2]),sys.argv[3])
        gc.collect()
