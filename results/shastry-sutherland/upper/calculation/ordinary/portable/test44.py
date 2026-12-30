"""Compare the two sign blocks with a full contraction of adjacent four-leg maps."""
from pair44 import *
import fixtures as f

def rows(b,legs,t):
    indices=[]
    W=np.arange(b.q**3).reshape((b.q,)*3)
    for a in product(b.groups,repeat=3):
        if sum(SG[i]*x[0] for i,x in zip(legs,a)) or np.prod([x[1] for x in a])!=t:continue
        indices.extend(W[tuple(b.outer[x] for x in a)].ravel())
    return np.array(indices)
def full(b,F,j,front):
    O=tuple(i for i in f.L if i!=j)+tuple(i for i in f.L if i!=j^2)
    axes=[i for i,d in enumerate(O) if d in front]+[i for i,d in enumerate(O) if d not in front]
    D=tuple(O[k] for k in axes)
    Z=np.tensordot(F,F,axes=(j,j^2)).transpose(axes)
    for t in PAR:
        u,v=rows(b,D[:3],t),rows(b,D[3:],t)
        a=np.unravel_index(u,(b.q,)*3)
        c=np.unravel_index(v,(b.q,)*3)
        yield t,Z[tuple(i[:,None] for i in a)+tuple(i[None,:] for i in c)]

def controls():
    b=Layout((0,1))
    B,F=f.setup(b)
    n=0
    for sw in (0,1):
        front=d4.ORD[sw][:2]
        back=tuple(i for i in f.L if i not in front)
        L,R={},{}
        for h,t in product((0,1,2),PAR):
            X=maps(B,front,h,t)
            L[h,t]=X
            R[-h,t]=X.T
        for j in (2,3):
            H,J,o1,o2=(L,R,front,back) if j in front else (R,L,back,front)
            for t,Y in full(b,F,j,o1):
                X=combine(b,H,J,o1,o2,j,t)
                u,v=f.sv(X),f.sv(Y)
                f.equal(u,v)
                d4.wrong(lambda:f.equal(u,.99*v))
                n+=1
    assert n==8
    p=.001
    d=np.full(41,.04)
    X=.04*np.eye(len(d))
    assert not capcheck(X,p,d,d,.040)
    assert capcheck(X,p,d,d,.0411)
    v=search(X,p,d,d)
    assert .041<v<.042
    note('PASS eight sign comparisons for adjacent 4+4, rejected reduced values, scalar model .041 bound',v)
if __name__=='__main__':controls()
