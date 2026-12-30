"""Compare angular four-four overlaps with raw magnetic columns and spectators."""
import numpy as np
from test15 import g,r,c,coupled,match,model
from four15 import layout,combine,p44,d4
from itertools import product

def modes(F):
    sl={}
    n=0
    for J,A in F.items():
        for M in range(-J,J+1):
            k=A.shape[1]
            sl[J,M]=slice(n,n+k)
            n+=k
    return sl,n

def raw_arms(b,F,order,p):
    sl,n=modes(F)
    A=np.zeros((b.q*b.q,n))
    for (J,M),s in sl.items():A[:,s]=coupled(b,*order,J,M)@F[J]
    A=A.reshape(b.q,b.q,n)
    return A if p==order[1] else A.transpose(1,0,2)

def exterior(b,F,spectator,R,h,left):
    sl,n=modes(F)
    z,m=layout(b,F,R)
    P=np.zeros((n*b.q,m))
    for (J,y),s in z.items():
        for M in range(-J,J+1):
            a=M-h if left else M+h
            if abs(a)>y:continue
            C=b.space.C[y,a] if spectator<2 else (-1)**(y-a)*b.space.C[y,-a]
            u=sl[J,M]
            f=(-1)**(y-a)*r.cg(J,y,R,M,-a) if left else (-1)**(J-M)*r.cg(J,y,R,-M,a)
            P[u.start*b.q:u.stop*b.q,s]=f*np.kron(np.eye(u.stop-u.start),C)
    match(P.T@P,np.eye(m))
    return P

def test():
    b=model((0,1),226)[0]
    rng=np.random.default_rng(447)
    L,V=[{J:rng.normal(size=(b.size[J],min(2,b.size[J])))/8 for J in b.J} for t in range(2)]
    for order,p in product(g.ORD,(2,3)):
        a,h=order[:2],order[2:]
        if p not in a:a,h=h,a
        x,=set(a)-{p}
        y,=set(h)-{p^2}
        A=raw_arms(b,L,a,p)
        B=raw_arms(b,V,h,p^2)
        X=np.einsum('cia,dib->adbc',A,B,optimize=True).reshape(A.shape[2]*b.q,-1)
        f=0.
        for R in range(max(L)+max(b.r)+1):
            Z=combine(b,L,V,a,h,p,R)
            f+=r.mult(R)*g.norm(Z)**2
            for w in range(-R,R+1):
                U=exterior(b,L,y,R,w,True)
                D=exterior(b,V,x,R,w,False)
                match((U.T@X)@D,Z)
        match(f,g.norm(X)**2)
        c.wrong(lambda:match(f*.99,g.norm(X)**2))
        g.note('PASS four-four raw angular sectors',order,p,len(X),'rejected 1 percent mass cut')
    x=np.array([[.18,.023,.004],[.005,.09,.02],[.003,.02,.01]])
    p,U,V=d4.propose(x,2)
    c.wrong(lambda:d4.factor_check(x,U,p*.3))
    X=.04*np.eye(41)
    dl=np.full(41,.04)
    v=p44.search(X,.001,dl,dl)
    assert .041<v<.042
    assert not p44.capcheck(X,.001,dl,dl,.040)
    g.note('PASS positive shifts and failed low controls',p,v)
if __name__=='__main__':test()
