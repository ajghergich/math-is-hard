"""Collect the charge traces of the axis-averaged four-leg Gram."""
from polar import *
import polar
def altered(fn,pairs,extra):
    import inspect,textwrap
    src=inspect.getsource(fn)
    for a,b in pairs:
        assert src.count(a)==1,(fn.__name__,a)
        src=src.replace(a,b)
    e=fn.__globals__.copy()
    e.update(extra)
    exec(compile(textwrap.dedent(src),fn.__name__+'#polar15','exec'),e)
    return e[fn.__name__]
extra={}
def addmass(self,q,B,mirror,x):
    k=self.j
    charges=[]
    for side in sweeps:
        charges.append(sum(a for i,a in enumerate(q) if (i in side)!=(k in side)))
    def put(tag,b,z):
        self.traces.setdefault(tag,np.zeros((2,9)))
        for s,a in enumerate(charges):
            self.traces[tag][s,4+a]+=b*z
            if mirror:self.traces[tag][s,4-a]+=b*z
    for i in spins(self.dev,k):put(i,2./3 if x else 1./3,float(np.vdot(B[i],B[i])))
    if not x:
        t=self.ix[q[k]*self.dev.sign[k]][0]
        W=self.dev.W[k][np.ix_(t,t)]
        Y=B[-2]
        put(-2,1.,float(np.sum((W.T@W)*(Y.T@Y))))

def cut(self):
    tab={}
    for key,rows in sorted(self.traces.items()):
        caps=[]
        eps=4.e-5 if key==-2 else 8.e-6
        for r in rows:
            assert norm(r-r[::-1])<1.e-8
            if key!=-2:assert abs(r.sum()-self.squares[key])<1.e-8
            f=math.sqrt(r.sum())
            assert .1<f<3.
            t=r[4:]-np.r_[r[5:],0.]
            assert min(t)>-1.e-8
            v=math.sqrt(max(t)+2.e-6+2.01*(f+eps)*eps)
            caps.append(v)
        tab[key]=prices(caps)
        note('charge cap',self.j,key,'old',f,'new',caps)
    extra[self.j]=tab

def inject():
    polar.Endpoint.high=altered(polar.Endpoint.high,[
        ('        dev,j=self.dev,self.j','        dev,j=self.dev,self.j\n        self.traces={}'),
        ('            self.base.add(t,A,any(z))','            self.base.add(t,A,any(z))\n            addmass(self,z,A,any(z),False)'),
        ('                v,B=rotated(q,A)','                v,B=rotated(q,A)\n                addmass(self,q,B,any(z),True)'),
        ('                count(B,True)','                count(B,True)\n                addmass(self,q,B,True,True)\n        cut(self)')],dict(cut=cut,addmass=addmass))
    return altered(polar.main,[
        ("    out=summary(dev,'rotation',dict(rows=rows))","""    assert args.low or len(extra)==4
    out=summary(dev,'rotation',dict(rows=rows,four=extra))""")],dict(extra=extra))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('file')
    p.add_argument('--low',action='store_true')
    inject()(p.parse_args())
