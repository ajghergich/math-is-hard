"""Use a streamed fourth moment to certify the discarded part of each contact."""
from dense44 import *

def moment(X):
    # Sum squares of blocks of X*X. Off-diagonal blocks have equal norms in pairs.
    s=0.
    for i in range(0,len(X),384):
        j=min(len(X),i+384)
        A=X[:,i:j].T@X[:,:j]
        s+=norm(A[:,i:])**2+2*norm(A[:,:i])**2
    assert 0.<s<200.
    return s

def certify(X,U,f4):
    n,k=U.shape
    assert n<=12300 and k<=512 and X.shape==(n,n)
    assert norm(U)<24. and norm(U.T@U-np.eye(k))<1.e-9
    eps=1.e-7
    A=X@U
    G=A.T@A
    J=X.T@A-U@G
    assert norm(G)<15.
    tail=sqrt(max(0.,f4-norm(G)**2/(1+eps)**2)+1.e-4)
    v=1.e-5
    t=1.-2.e-6
    gap=t-v-tail
    if gap<1.e-4 or norm(J)**2>1000*gap:return False,tail
    H=((1-eps)*t-v)*np.eye(k)-G-(J.T@J)/gap
    try:L=np.linalg.cholesky(H)
    except np.linalg.LinAlgError:return False,tail
    return norm(L)<30 and norm(H-L@L.T)<1.e-8,tail

def search(X,p,dl,dr,u):
    left=right=np.ones(len(X))
    rng=np.random.default_rng(9347)
    v=u*1.02
    for rep in range(8):
        t=float(v*v)
        a=row_scales(t,p,dl)
        b=row_scales(t,p,dr)
        rescale(X,a/left,b/right)
        left,right=a,b
        f=norm(X)**2
        assert f<400.
        fourth=None
        for k in (16,96,224,448):
            U=rng.normal(size=(len(X),k))
            for i in range(6):
                U=np.linalg.qr(X.T@(X@U),mode='reduced')[0]
                if i%2==0 or i<3:continue
                A=X@U
                r=float(np.linalg.eigvalsh(A.T@A)[-1])
                if r>.997:break
                if k==16:continue
                if fourth is None:
                    fourth=moment(X)
                    note('moments',f,fourth)
                ok,tail=certify(X,U,fourth)
                note('test',k,i+1,'price',v,'Ritz square',r,'spectral tail',tail,'certified',ok)
                if ok:
                    assert v>u*.9
                    return sqrt(t)+9.0*MASS
                if tail>=1.05:break
            if r>.997:break
        note('compression retry',rep,'price',v,'Ritz square',r)
        v*=max(1.002,1.003*sqrt(r))
    raise ArithmeticError('no fourth-moment certificate')

def run(a):
    s=a.sweep
    ranks=tuple(map(int,a.ranks.split(',')))
    assert len(ranks)==3 and sum(n*k for n,k in zip((54,72,18),ranks))<=12300
    note('inputs',*[sha(HERE/p) for p in ('gauge.py','checker.py','dense34.py','dense44.py','power44.py','coeff.npz','W.npy')])
    W=load()
    Z,chart=state()
    B=assemble(Z,chart,W)
    o1=ORD[s][:2]
    o2=tuple(i for i in range(4) if i not in o1)
    # Materialize only the three needed matrices, then release every raw block.
    X=[maps(B,o1,h) for h in range(3)]
    del B
    gc.collect()
    L,R={},{}
    p=0.
    for h in (2,1,0):
        z,U,V=propose(X.pop(),ranks[h])
        note('Gram tail',s,h,'rank',ranks[h],'p',z)
        L[h]=U
        R[-h]=V
        p=max(p,z)
    old=native()
    records=[]
    for ax in range(2):
        j=ax+2
        H,J,front,back=(L,R,o1,o2) if j in o1 else (R,L,o2,o1)
        K=combine(H,J,front,back,j)
        u=clip_native(old,(ax,15,15),s)
        note('coupled cross',s,ax,'dimension',len(K),'native',u,'p',p)
        v=search(K,p,colbounds(H),colbounds(J),u)
        del K
        note('bound',s,ax,15,15,'cap',v,'native',u,'ratio',v/u)
        records.append([s,ax,15,15,v])
    rec=dict(state=STATE,coeff=sha(HERE/'coeff.npz'),records=records)
    with (HERE/(a.label+'.json')).open('x') as f:
        print(json.dumps(rec,indent=2,allow_nan=False),file=f)
    note('PASS',len(records),'four-four pairs')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--sweep',type=int,choices=(0,1),required=True)
    p.add_argument('--ranks',default='96,72,48')
    p.add_argument('--label',required=True)
    run(p.parse_args())
