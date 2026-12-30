"""Measure one signed D20 block and compare its action with an independent contraction."""
from block20 import *
from sites17 import maximum

def embed(B,s,J,Y):
    b=B.b
    X=np.zeros((b.size[J],Y.shape[1]))
    for (x,y),sl in B.sector[s].pair[J].items():
        V=Y[sl].reshape(B.dim[x],B.dim[y],-1)
        W=r.axis(r.axis(V,B.rot[x].T,0),B.rot[y].T,1)
        dest=b.pair[J][x[0],y[0]]
        X[dest]+=W.reshape(dest.stop-dest.start,-1)
    return X

def run(a):
    b,T,K=state('01110210',a.input,a.gauge or a.input.with_name(a.input.stem+'-W.npy'))
    del T
    B=Signed(b)
    order=ORD[a.sweep]
    H=B.high(K,order,a.sign,block=a.block,report=True)
    D=Transfer(b,K,order)
    rng=np.random.default_rng(6124)
    worst=0.
    for J,Z in H.items():
        v=rng.standard_normal((len(Z),2))
        X=embed(B,a.sign,J,v)
        for trans in (False,True):
            U=D.apply(J,X,trans)
            V=embed(B,a.sign,J,(Z.T if trans else Z)@v)
            diff=norm(U-V)
            assert diff<2.e-9*max(1.,norm(V)),(J,trans,diff)
            worst=max(diff,worst)
    note('signed matrix action matches both directions',a.sweep,a.sign,worst)
    v=maximum(H,False,True)
    note('ESTIMATE ONLY signed sector',a.sweep,a.sign,v)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--input',type=Path,required=True)
    p.add_argument('--gauge',type=Path)
    p.add_argument('--sign',type=int,choices=SIG,required=True)
    p.add_argument('--sweep',type=int,choices=(0,1),default=0)
    p.add_argument('--block',type=int,default=6)
    run(p.parse_args())
