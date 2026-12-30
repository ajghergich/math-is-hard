"""Compare the signed contact kernels to the separate unsplit calculations."""
import four20 as f
import four17 as whole
import test17 as t
from sign_check import rotation
from contact20 import *
def compare(B,Y,ref):
    for s in SIG:
        for j,X in ref.items():
            M=rotation(B,s,j)
            if len(M):t.match(M@X@M.T,Y[s][j])
            else:assert j not in Y[s]
    t.c.wrong(lambda:t.match(Y[1][0],.99*Y[1][0]))

def test(js):
    b,K,q,W,z=t.model(js,424)
    swap=np.arange(b.q).reshape(b.d,b.d).T.ravel()
    Z=.5*(W[:2]+W[:2,swap][:,:,swap])
    G=np.concatenate((Z,np.linalg.inv(Z).swapaxes(1,2)))
    b=r.Frame(b.space,q,G)
    B=Signed(b)
    T={m:r.low(b,K,g.legs(m),z) for m in g.MASKS if m!=15}
    V={m:B.low(X) for m,X in T.items()}
    for sw,order in enumerate(g.ORD):
        H=r.high(b,K,order,z,False)
        signed={s:B.high(K,order,s,z,2) for s in SIG}
        compare(B,signed,H)
        L=lowcases(B,T,V,sw)
        terms={}
        for s in SIG:
            A,Z=gates(B,signed[s],V,sw,s)
            terms[s]=Z
            for k,v in A.items():L[k]=max(L.get(k,0),v)
        L.update(finish_bends(terms))
        assert len(L)==99
        for side in range(2):
            old=d.sidegram(b,H,side)
            P={s:{j:(-1)**j*((Y.T@Y) if side else (Y@Y.T)) for j,Y in signed[s].items()} for s in SIG}
            exchange(B,P)
            compare(B,P,old)
            front=order[side*2:side*2+2]
            for k,p,m in d.cases(order,side):
                D=dense(B,P,front,p,V,m)
                E=d.dense(b,old,front,p,T,m)
                compare(B,D,E)
                L[k]=sqrt(take_max(D)+1.5e-8)+6.1*MASS
                assert abs(L[k]-d.dense_price(E))<1.e-4
        assert len(L)==107
        for k in L:
            if type(k)==int or d.category(k,order)=='dense':continue
            u=d.pair(b,T,H,order,k)
            assert abs(u-L[k])<1.e-4,(k,u,L[k])
        g.note('PASS signed small, balanced, root, bent, crossed and dense pairs',js,sw)
        if js!=(0,1):continue
        U0,U1=H,{j:X.T for j,X in H.items()}
        X0=signed
        X1={s:{j:X.T for j,X in F.items()} for s,F in signed.items()}
        for p in (2,3):
            a,h=order[:2],order[2:]
            U,V1=U0,U1
            X,Y=X0,X1
            if p not in a:a,h,U,V1,X,Y=h,a,V1,U,Y,X
            for J in range(max(b.J)+max(b.r)+1):
                D=whole.combine(b,U,V1,a,h,p,J)
                P=[f.combine(B,X,Y,a,h,p,J,s) for s in SIG]
                t.match(sum(g.norm(Q)**2 for Q in P),g.norm(D)**2)
                vals=[np.linalg.svd(Q,compute_uv=False) for Q in P if len(Q)]
                t.match(np.sort(np.concatenate(vals))[::-1],np.linalg.svd(D,compute_uv=False))
        g.note('PASS all uncompressed four-four angular sign spectra',js,sw)
if __name__=='__main__':
    for js in ((0,1),(0,2)):test(js)
