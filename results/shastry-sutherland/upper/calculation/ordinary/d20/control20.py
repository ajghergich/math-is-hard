"""Compare the fast CP action, Gram projections and folded overlap with dense tensors."""
from screen20 import *
import test17 as t
import testcontacts as u

def test(js):
    b,K,s,W,z=t.model(js,499)
    T={m:r.low(b,K,legs(m),z) for m in MASKS if m!=15}
    a=compress(b,128)
    rng=np.random.default_rng(1337)
    for i,order in enumerate(ORD):
        H=r.high(b,K,order,z,False)
        D=Transfer(b,K,order,z)
        for J,X in H.items():
            V=rng.normal(size=(len(X),3))
            t.match(D.apply(J,V),X@V)
            t.match(D.apply(J,V,True),X.T@V)
        c.wrong(lambda:t.match(D.apply(0,np.eye(len(H[0]))),.995*H[0]))
        note('PASS direct and adjoint of every spin, rejected 0.5 percent decrease',js,order)
        if js==(0,2):
            for side in range(2):
                P=d.sidegram(b,H,side)
                key,p,m=next(d.cases(order,side))
                test_join(b,a,H,P,order,side,key,p,m,T)
            continue
        for side in range(2):
            P=d.sidegram(b,H,side)
            for key,p,m in d.cases(order,side):test_join(b,a,H,P,order,side,key,p,m,T)
        for key in c.expected():
            if type(key)==int or d.category(key,order)!='cross':continue
            ax,m,n=key
            L=low_comp(b,a,T,m,ax+2,order)
            V=low_comp(b,a,T,n,ax,order)
            G=cross(a,L,V)
            F=d.cross(b,T,m,n,ax+2,ax,order)
            for R0,Y in G.items():t.match(F[R0],Y)
        exact=values(b,a,T,(H,{J:X.T for J,X in H.items()}),i,45)
        X=t.raw(K,tuple(range(4)),s,W,z)
        A=X.transpose(order).reshape(b.q**2,b.q**2)
        t.match(exact[15],np.linalg.svd(A,compute_uv=False)[0])
        for key in c.expected():
            if type(key)==int or d.category(key,order)=='four':continue
            kind=d.category(key,order)
            if kind=='dense':continue
            v=d.pair(b,T,H,order,key)
            assert exact[key]-1.e-8<=v<=exact[key]+.0002,(key,v,exact[key])
        note('PASS uncompressed estimates and dense pair identities',js,order)
    note('PASS control',js)
def test_join(b,a,H,P,order,side,key,p,m,T):
    A=H if not side else {J:X.T for J,X in H.items()}
    front=order[2*side:2*side+2]
    G=d.dense(b,P,front,p,T,m)
    Y=joined(b,a,A,front,p,T,m)
    for R0,X in G.items():t.match(((-1)**R0)*X,Y[R0]@Y[R0].T)
    c.wrong(lambda:t.match(.99*G[0],Y[0]@Y[0].T))
if __name__=='__main__':
    for js in ((0,1),(0,2)):test(js)
