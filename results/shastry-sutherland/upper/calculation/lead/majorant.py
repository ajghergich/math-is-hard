"""Test the unrestricted-size ordinary contour sum. No rounding enclosure."""
from pathlib import Path
import sys,argparse,numpy as np
study=Path(__file__).resolve().parents[2]/'test6785'
sys.path[:0]=[str(study/'lead')]
from chooser import Choice,D,wires,report
def archived(name):
    a,b=[np.load(study/'dense'/(name+'_'+label+'_tight.npz')) for label in ('ws','wn')]
    return {j:np.array([a[j],b[j]]) for j in ('one','horizontal','vertical')}
def data(raw,drop4=False,growth=1.):
    o=raw['one']
    W=np.zeros(16);W[0]=1.
    W[D>=2]=np.sqrt(np.prod(o[:,D>=2],axis=0))*growth
    assert np.all(np.isfinite(W)) and np.all(W[D>=2]>0.)
    R=[]
    for d,k in enumerate(('horizontal','vertical')):
        J=raw[k]
        T=np.ones((16,16))
        for i in wires(d+2):
            for j in wires(d):
                if drop4 and max(i,j)==15:continue
                if not np.isfinite(J[:,i,j]).all():
                    assert max(i,j)==15
                    continue
                z=J[:,i,j]/(o[:,i]*o[:,j])
                assert min(z)>0
                T[i,j]=np.prod(np.minimum(1.,z))**(.5/max(D[i],D[j]))
        R.append(T)
    return W,*R
def run():
    p=argparse.ArgumentParser()
    p.add_argument('inputs',nargs='+')
    p.add_argument('--width',type=int,default=5)
    p.add_argument('--iters',type=int,default=9)
    p.add_argument('--drop4',action='store_true')
    p.add_argument('--ratio',type=float,default=1.)
    p.add_argument('--improve',type=int,default=0)
    p.add_argument('--save',type=Path)
    p.add_argument('--z',type=float,default=1.007)
    p.add_argument('--lo',type=float,default=.9)
    p.add_argument('--hi',type=float,default=1.07)
    p.add_argument('--inflate',type=float,default=1.)
    a=p.parse_args()
    for name in a.inputs:
        raw=np.load(name) if name.endswith('.npz') else archived(name)
        T=data(raw,a.drop4,a.inflate)
        print('table',name,'site',T[0],'active',np.sum(T[1]<1),np.sum(T[2]<1),flush=True)
        c=Choice(a.width,T)
        u=np.load(study/'lead'/'tie5lp3.npz')['u']
        u=c.gauges(u,a.ratio)
        print('target value',a.z,c.analyze(u,a.z,False,eps=1.e-9,limit=125),flush=True)
        if a.improve:
            u=c.improve(u,a.z,steps=a.improve)
            u=c.gauges(u)
        if a.iters:
            z=c.find(u,a.lo,a.hi,iters=a.iters,chat=False)
            print('diagnostic critical z',name,z,flush=True)
        if a.save:
            assert not a.save.exists() and len(a.inputs)==1
            np.savez(a.save,u=u,W=T[0],H=T[1],V=T[2])
if __name__=='__main__':run()
