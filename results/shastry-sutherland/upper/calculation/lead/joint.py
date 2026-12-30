"""Optimize the physical ket and reciprocal virtual gauges together.

Every score is a search diagnostic. Recheck all operator caps, markings
and graph estimates for the selected physical state.
"""
from train import *
from prices import Prices,gauge,ungauge,ORD,ALL,MASK,refcaps
from optimize import lbfgs

class Joint:
    def __init__(self,a):
        self.a=a
        self.t=monotonic()
        self.y0=y0=np.load(a.source)
        self.m=m=Fitter(y0,tuple(map(int,a.js)),a.g,a.order,a.rate,a.mu,a.penalty)
        self.y0=m.centre
        self.b=b=Chart(m,y0,a.pre)
        if a.gauge:
            aa=np.load(a.gauge)
            self.aa=aa[...,:2,:,:]-np.eye(m.d**2)
            if self.aa.ndim==3 and not a.common:self.aa=np.stack((self.aa,self.aa))
            assert self.aa.ndim==(3 if a.common else 4)
        else:
            self.aa=np.zeros(((2,) if a.common else (2,2))+(m.d**2,m.d**2))
        self.gr=a.gr
        W=np.array([a.weights[len(L)-2] for L in ALL])
        self.p=Prices(m,a.cost*W,mode=a.mode,beta=a.beta,limit=a.limit,separate=not a.common)
        self.n=len(y0)
        self.evals=0
    def start(self):
        y=self.y0 if not self.a.begin else np.load(self.a.begin)
        return np.r_[y/self.b.scale,self.aa.ravel()/self.gr]
    def params(self,x):
        return x[:self.n]*self.b.scale,x[self.n:].reshape(self.aa.shape)*self.gr
    def retract(self,x):
        t=retract(self.b,x[:self.n],tol=5.e-14)
        if t is None:return None
        return np.r_[t,x[self.n:]]
    def proj(self,x):
        _,u=orth(self.b,x[:self.n])
        def fn(g):
            gy=u(g[:self.n]) if not self.a.gonly else np.zeros(self.n)
            ga=g[self.n:] if not self.a.yonly else np.zeros(len(x)-self.n)
            return np.r_[gy,ga]
        return fn
    def value(self,x,detail=False):
        a=self.a
        y,g=self.params(x)
        W=gauge(g)
        h,dy,dW=self.p.evaluate(y,W,full=a.power,extra=detail)
        dA=ungauge(W,dW)
        en,grad=self.m.value(y)
        E=h+en+a.reg*(g.ravel()@g.ravel())
        d=np.r_[(dy+grad)*self.b.scale, (dA+2*a.reg*g).ravel()*self.gr]
        assert np.all(np.isfinite(d)) and np.isfinite(E)
        self.evals+=1
        self.last=(en,h,self.p.mean.copy(),max(self.p.res))
        if self.evals%8==1 or detail:
            print('step cost',self.evals,'objective',E,'energy+regularizer',en,'single penalty',h,'mean',np.round(self.p.mean,4),'worst',np.max(self.p.ratio),'q4 residual',max(self.p.res),'gauge l2',np.linalg.norm(g),'time',round(monotonic()-self.t,2),flush=True)
        return E,d
    def run(self):
        a=self.a
        x=self.retract(self.start())
        E,d=self.value(x)
        proj=self.proj(x)
        g=proj(d)
        hist=[]
        for it in range(a.steps):
            if monotonic()-self.t>a.wall or np.linalg.norm(g)<a.tol:break
            dv=-proj(lbfgs(g,hist))
            if g@dv>=-1.e-6*np.linalg.norm(dv)*np.linalg.norm(g):
                dv=-.1*g
                hist=[]
            alpha=min(1.,a.tr/np.linalg.norm(dv))
            while alpha>1.e-6:
                z=self.retract(x+alpha*dv)
                if z is not None:
                    Ez,dz=self.value(z)
                    if Ez<E+1.e-4*alpha*(dv@g):break
                alpha*=.5
                if monotonic()-self.t>a.wall:
                    alpha=0.
            if alpha<=1.e-6:break
            pz=self.proj(z)
            gz=pz(dz)
            ds=z-x;dg=gz-g
            gd=ds@dg
            if gd>1.e-6*np.linalg.norm(ds)*np.linalg.norm(dg):
                hist.append((ds,dg,1./gd));hist=hist[-32:]
            x,E,g,proj=z,Ez,gz,pz
            if it%10==9:
                print('iter',it+1,'obj',E,'grad',np.linalg.norm(g),'time',monotonic()-self.t,flush=True)
        y,ga=self.params(x)
        y=retract(self.m,y,tol=1.e-14)
        assert y is not None
        W=gauge(ga)
        p=a.out.with_name(a.out.stem+'-W.npy')
        assert not a.out.exists() and not p.exists()
        np.save(a.out,y)
        np.save(p,W)
        print('final',E,'grad',np.linalg.norm(g),'time',monotonic()-self.t,'max condition',np.max(np.linalg.cond(W)))
        self.p.evaluate(y,W,reset=True,full=42,extra=True)
        diagnose(self.m,y,a.out,partial=a.small)
        return y,W

def parser():
    p=parse()
    p.add_argument('--common',action='store_true')
    p.add_argument('--gonly',action='store_true')
    p.add_argument('--yonly',action='store_true')
    p.add_argument('--gauge',type=Path)
    p.add_argument('--power',type=int,default=7)
    p.add_argument('--gr',type=float,default=65.)
    p.add_argument('--tol',type=float,default=2e-5)
    p.add_argument('--tr',type=float,default=.007)
    p.add_argument('--beta',type=float,default=450.)
    p.add_argument('--limit',type=float,default=-.01)
    p.add_argument('--mode',choices=['mean','sep','linear'],default='mean')
    p.add_argument('--cost',type=float,default=.01)
    p.add_argument('--weights',nargs=3,type=float,default=[1.,1.,1.])
    p.add_argument('--reg',type=float,default=5.e-6)
    p.set_defaults(penalty=[.00016,.000075,.00005],pre=3.,order=6,steps=65,wall=90)
    return p
if __name__=='__main__':
    a=parser().parse_args()
    print(a,flush=True)
    m=Joint(a)
    m.run()
