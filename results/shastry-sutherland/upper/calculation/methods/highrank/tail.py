"""Conditional narrow-strip prices. Precomputed projected block inputs only."""
import inspect,math
from project import *

def invariants(e):
    I=np.eye(121)
    X=np.array([I[11*a+b] for a,b in product((0,10),repeat=2)]+[sum(I[11*(a+j)+b+j] for j in range(3))/np.sqrt(3) for a,b in product((1,4,7),repeat=2)])
    assert np.linalg.norm(X@X.T-np.eye(13))<1.e-12
    z=X@e
    assert abs(z@z-1)<1.e-12
    a=np.linalg.qr(z[:,None],mode='complete')[0][:,1:]
    return X.T@a

def special(name):
    # Recompute invariant-sector prices from the full two-leg state.
    t=inspect.getsource(build)
    assert t.count('U.append(u[:,-r:])')==1
    t=t.replace('U.append(u[:,-r:])','U.append(invariants(e))')
    g=globals().copy()
    exec(t,g)
    model=g['build'](name,12)
    vals=[]
    for m,(X,Y,F) in model.leaf.items():
        if len(legs(m))!=2:continue
        for i in range(2):
            vals.append([np.linalg.norm(model.transformed(V,legs(m),i),ord=2) for V in (X,Y)])
    a,h=np.max(vals,axis=0)
    center=max(abs(model.edge))
    note('invariant sector full two-leg maxima',a,h,'absolute center',center)
    return 1.0001*a,1.0001*h,1.0001*center

def source(a,d,c):
    t=src[src.index('def fin_price('):src.index('def fin_graphs(')]
    swaps=[('Z[:N][special]=-27212','Z[:N][special]=SP_LOG'),
           ('gm(outside[:N][special])*.114','gm(outside[:N][special])*SP_D'),
           ('r0+.2*A[a//n]','r0+CENTER*A[a//n]'),
           ('pay+.1*A*np.bincount','pay+(CENTER/2)*A*np.bincount'),
           ('5*q[-1]<(1<<60)','q[-1]<CENTER*(1<<60)'),
           ('elif sp:a,d=.1,.114','elif sp:a,d=SP_A,SP_D'),
           ('r0**2/(2*a)+.1*a','r0**2/(2*a)+(CENTER/2)*a'),
           ('y.min()>.01 and d.min()>.01','y.min()>0 and d.min()>0')]
    for old,new in swaps:
        assert t.count(old)==1,old
        t=t.replace(old,new)
    assert t.count('b=1000/999')==2
    t=t.replace('b=1000/999','b=625/624')
    gl=env.copy()
    # fin_prepare writes the exponent lookup into the dict that defines it.
    exec(src[src.index('def fin_prepare('):src.index('def fin_price(')],gl)
    gl.update(note=note,SP_LOG=math.ceil(math.log2(a)*8192),SP_A=a,SP_D=d,CENTER=c)
    exec(t,gl)
    return gl

def adjusted(k2,lp3):
    out=[]
    for rec,k,p in zip(data,k2,lp3,strict=True):
        tag=rec[0]
        n={'PAIR':6,'GROUP':4,'PORT':12}.get(tag)
        if n is None:out.append(k);continue
        assert k[:-n]==p[:-n]==rec[:-n]
        # Preserve measured singleton and pair ordinary prices.
        keep=2 if tag=='PAIR' or (tag=='GROUP' and k[2]==1) else 0
        out.append(k[:-n]+[u if (i<keep or v==0 or not t) else (u*t+v-1)//v for i,(u,v,t) in enumerate(zip(k[-n:],p[-n:],rec[-n:]))])
    return out

def batch(prefix,r,mode,K,subset):
    def load(x):return json.loads((HERE/prefix/(x+'-r'+str(r)+'.json')).read_text())
    rows=load('k2')
    if mode=='calibrated':rows=adjusted(rows,load('lp3'))
    if mode=='lp3':rows=data
    g=source(*special('lp3' if mode=='lp3' else 'k2'))
    narrow,gap=g['narrow'],g['gap']
    note('table',prefix,r,mode,'masks at least 3 for finite parts only')
    bank={}
    tot=np.zeros(2)
    if subset in ('all','narrow'):
        for w in (6,5):
            z=narrow(rows,4,w,K,18,bank=bank)
            v=np.array([[float(x),float(y)] for n,x,y in z])
            note('short side',w,'18 to',2*K,'rank>=3',v[:-1].sum(0),'then all ranks',v[-1])
            tot+=v.sum(0)
        note('total widths through six, including lower ranks in tail',tot)
    bank.clear()
    if subset in ('all','mid'):
        for w,k,a,t in [(12,9,11,0),(10,9,10,0)]+[(j,9,j,20) for j in (9,8,7)]+[(j,10,j,0) for j in (9,8,7)]:
            p,c=narrow(rows,4,w,k,18,callback=a,bank=bank)
            z=gap(w,k,a,p,c,0,t)
            if t:z=z.sum(0)
            note('width',w,'end',k,'minimum',a,'through',t or 'infinite','includes lower ranks',z)
            tot+=z
    note('combined subtotal for',subset,'gross W,D with overlap',tot)

if __name__=='__main__':
    batch(sys.argv[1],int(sys.argv[2]),sys.argv[3],int(sys.argv[4]),sys.argv[5])
