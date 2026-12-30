"""Compare the signed slab construction with the full angular matrices."""
from block20 import *
import test17 as t

def rotation(b,s,J):
    a=b.b
    sec=b.sector[s]
    O=np.zeros((sec.size[J],a.size[J]))
    for (i,j),sl in sec.pair[J].items():
        O[sl,a.pair[J][i[0],j[0]]]=np.kron(b.rot[i],b.rot[j])
    return O
def verify(js):
    base,K,q,W,z=t.model(js,424)
    swap=np.arange(base.q).reshape(base.d,base.d).T.ravel()
    G=.5*(W[:2]+W[:2,swap][:,:,swap])
    G=np.concatenate((G,np.linalg.inv(G).swapaxes(1,2)))
    a=r.Frame(base.space,q,G)
    B=Signed(a)
    for mask in MASKS:
        if mask==15:continue
        T=r.low(a,K,legs(mask),z)
        t.match(r.lowmass(B.low(T)),r.lowmass(T))
    for order in ORD:
        ref=r.high(a,K,order,z,False)
        for s in SIG:
            H=B.high(K,order,s,z,2)
            for J,A in ref.items():
                U=rotation(B,s,J)
                V=rotation(B,-s,J)
                t.match(U@A@V.T,np.zeros((len(U),len(V))))
                if len(U):t.match(U@A@U.T,H[J])
                else:assert J not in H
            t.c.wrong(lambda:t.match(H[0],.99*H[0]))
        note('PASS signed sectors, rejected one-percent cut',js,order)
if __name__=='__main__':
    for js in ((0,1),(0,2)):verify(js)
