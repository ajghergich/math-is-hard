"""Extract all bridge coefficients, using stored scalar transfer blocks."""
from context import *
from itertools import product
from common import q
from local_checker import link_entries
from certified_cycles import spin_basis
from certify_paths import spectral_upper
from certify_sparse import sqrt_upper

def compute(C,B):
    V=C.V
    M,A,H=B[0]
    force={}
    m,a,b,J,e,f=[F(0)]*6
    for j,x in product(range(4),repeat=2):
        if j^2==x:continue
        t,y=j^2,x^2
        p,r=map(q,spectral_upper(Ball.stack([M[t,y],A[t,y]])))
        m=max(m,p)
        a=max(a,r)
        for z in range(4):
            if z!=x^2:
                b=max(b,q(spectral_upper(Ball.stack([H[t,y,z^2]]))[0]))
        W=Ball(np.zeros((4,4)))
        for i,k,l in link_entries(j):
            E=np.zeros((4,4))
            E[i,k]=1.
            W+=Ball(E)*l
        J=max(J,q(spectral_upper(Ball.stack([W]))[0]))
        e=max(e,q(C.b[j].absolute_upper()))
        L=spin_basis(1)[j//2][1]
        R=V.Q@spin_basis(0)[y//2][0]
        blocks=[]
        for i in range(4):
            h=sum(L.T@V.value((t,x),k)@R*l for o,k,l in link_entries(j) if o==i)
            blocks.append(h if isinstance(h,Ball) else Ball(np.zeros((49,26))))
        Z=Ball.stack(blocks).reshape(-1,26)
        force[j,x]=(Z,M[t,y],C.b[j])
        g=spectral_upper(Ball.stack([Z.T@Z]))[0]
        f=max(f,q(sqrt_upper(Ball(g))))
    return (m,a,b,J,e,f),force
