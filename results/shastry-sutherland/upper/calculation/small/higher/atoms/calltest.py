"""Exercise the generated fused loop against an integer ring without a chart."""
import numpy as np
from testfused import tensors,half,direct,fused,pay
from blocks import project
s=fused.source(dict(js='01110210',g='3389/5000'))
start=s.index('      def spokes(')
boundary=s.index('      def apply0(',start)
loop=s.index('      def calc0(',boundary)
end=s.index('      stats=[',loop)
test='if True:\n'+s[start:boundary]+s[loop:end]

def run():
    # Use a zero vector to make the projector act as the identity in
    # this test. Test the actual projectors separately in testcharges.py.
    T,H=tensors(2)
    X,Y=half(*T[:2]),half(*T[2:])
    exact=sum(direct(X,Y,H).values())
    T=[{q:{k:v.astype(float) for k,v in y.items()} for q,y in x.items()} for x in T]
    target=[pay(X,X),pay(Y,Y)]
    caps=fused.LocalCaps.__new__(fused.LocalCaps)
    caps.qmax=1
    cap=np.zeros((3,)*4)
    for key,v in H.items():cap[tuple(1-j for j in key)]=np.linalg.norm(v)
    caps.f={None:cap,-1:cap,(0,2):cap}
    def half0(j,t,u):
        v=T[j]
        return v,T[j+1],42.,0.,42.,7.,target[j//2],{q:next(iter(A.values())).shape[-1] for q,A in v.items()}
    def plan(x,y,f,e):return x,y,sum(x.values())*sum(y.values()),0,0.
    def apply0(F,G,p,op):
        val=0.
        for (a,k),A in F.items():
            for (t,j),B in G.items():
                assert a+k==-p and t+j==p
                val+=np.einsum('rak,rtj,atjk->',A,B,H[a,t,j,k])
        return float(val)*op[0,0]
    eye=np.eye(2)
    stats=[0]*6
    z=dict(np=np,idx={0:np.arange(2)},e=np.zeros(2),iI=eye,iH=3*eye,
           isp=np.full((4,2),2.),iz=np.zeros((4,4,2)),
           project=project,half0=half0,plan=plan,Caps=caps,apply0=apply0,
           estimate=fused.estimate,fused=fused.fused,cap4=lambda z:200.,memory=lambda:None,
           Z=list(range(4)),c=0,inc=[list(range(4))],stats=stats)
    exec(compile(test,'<fused-unit-test>','exec'),z)
    for mark,w in [(None,1),(-1,3),((0,2),2)]:
        val,r=z['calc0']([None]*4+[mark])
        assert val==w*exact and 0<r<.01
    print('PASS generated ordinary, insertion and spin calls',exact,'total / evaluated / packets',stats[0],stats[4],stats[5])
if __name__=='__main__':run()
