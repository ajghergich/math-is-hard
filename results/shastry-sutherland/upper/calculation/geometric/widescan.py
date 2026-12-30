"""Apply the original strip transfer to a weighted table. Run under the solver guard."""
from extend import *
import resource
import inspect
sys.path.insert(0,str(R/'g20'))
import wide
def run(k):
    root=Path(__file__).resolve().parent
    for path in [source,R/'g20/wide.py',R/'g20/band.py',*(root/label for label in ['widescan.py','extend.py','weighted2.py','caps.py'])]:
        print('input',path.name,sha(path))
    W,H,V,rates=panel(k)
    h=wide.base()
    assert set(rates)<=set(h['rates'])
    h.update(W=W,H=H,V=V,rates=rates)
    h['price'],h['suffix']=h['transition']()
    lr=(7550,9300)
    step=7
    # Drop a further lower mask to reduce peak resident memory.
    f=wide.middle(h,SimpleNamespace(width=step,levels=(6,4,4),lr=lr))
    assert 0<f[0]<D and max(sum(f[1:4]),sum(f[4:7]))<D
    def memory():
        assert resource.getrusage(resource.RUSAGE_SELF).ru_maxrss<1650000000
    memory()
    t={}
    for w in [6,7]:
        Z=wide.op(h,'t',w,(7,5,5) if w==7 else None)
        c=up(D*F(35,10000))
        for _ in range(6):
            x=h['sweepers'](Z,'t',params=lr,budget=c)
            h['note']('terminal',w,x,'budget',c)
            if 0<x[0]<=x[1]<=c:
                t[w]=x
                if c*100<101*x[1]:break
            c=(1001*x[1]+999)//1000
        assert w in t
        del Z
        memory()
    o={}
    for w in [6,8,9,10,11]:
        o[w]=h['sweepers'](wide.op(h,'a',w),'a',params=lr)
        h['note']('opening',w,o[w])
        memory()
    h['note']('verified sweeps',json.dumps(dict(fields=f,terminals=t,openings=o)))
    from close2 import unfold
    z=min(unfold(f,t,o,step,23,c)[0] for c in (199,251))
    print('weighted wide raw marked per million',k,float(z*10**6*k*F(368,1000)))
if __name__=='__main__':run(int(sys.argv[1]))
