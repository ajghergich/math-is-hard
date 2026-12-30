"""Compute the crossing prices of pure two-valent paths at lengths 2..6."""
from price import *
import inspect,spin
from collections import defaultdict
def runtime():
    import runtime as r
    assert Path(r.__file__).resolve()==H/'runtime.py'
    src=inspect.getsource(r.Runtime)
    # The path contractions never use any degree-three or degree-four array.
    assert src.count('for m in og.MASKS[:-1]:')==1
    src=src.replace('for m in og.MASKS[:-1]:','for m in og.MASKS[:-1]:\n            if m.bit_count()>2:continue')
    src=src[:src.index('        G=self.K@self.K.T')]+src[src.index('        self.group,self.leaf'):]
    env=dict(vars(r))
    exec(src,env)
    t=env['Runtime'](12)
    assert len(t.T)==6
    for h,(lo,hi) in zip([False,True],t.check_square):
        x,err=g.closed(t,4,(12,9,3,6),h)
        assert lo<=x+err and x-err<=hi and abs(x-(lo+hi)/2)<1.e-8
        assert not (lo<=-x+err and -x-err<=hi)
    t.tests=defaultdict(list)
    t.xpeak=0
    t.basis=g.og.basis()
    return t
def occurrence(dev,d):
    pts=geometry(d)[1:-1]
    ms=masks(d)
    assert all(x.bit_count()==2 for x in ms)
    inc=g.network(pts,ms)
    wires=[list(L) for m,L,h in inc]
    ext={g.key(pts[0],d[0]^2):d[0]^2,g.key(pts[-1],d[-1]):d[-1]}
    assert len(ext)==2
    run=dev.group(wires,ms,True)
    X,f,r,L=run(None)
    assert len(L)==2 and set(L)==set(ext)
    D=[ext[q] for q in L]
    res=[]
    for q,k in ext.items():
        j=L.index(q)
        C={a[:j]+a[j+1:]:g.np.einsum('i,i...->...',dev.iu[k^2,dev.idx[0]],g.np.moveaxis(B,j,0)) for a,B in X.items() if a[j]==0}
        rc=1.00001*(r*(g.norm(dev.iu[k^2])+5.e-9)+f*5.001e-9)
        resp=dev.caps(C,1.000001*g.norms(C),rc,D[:j]+D[j+1:])
        sp=[31<<58]*8
        for z in sorted(set(a for a,_,_ in dev.contact(k))):
            U,h,c,N=run((q,z))
            assert L==N
            sp[2*z:2*z+2]=g.prices(dev.caps(U,h,c,D,skip=j))
            # For two open legs only the twirl of the spectator is needed.
            W=dev.apply(U,D,j)
            t=g.norms(W)
            if t<=1.e-16:continue
            rad=1.00002*(c*dev.wn[D[1-j]]+1.e-8*h+1.e-17)
            for s,side in enumerate(g.sweeps):
                if sum(hh in side for hh in D)!=1:continue
                cap=spin.twirl(dev,W,D,1-j,t)+1.00001*rad+2.e-9*t
                sp[2*z+s]=min(sp[2*z+s],g.prices([cap])[0])
        res.append([k,0,0,*g.prices(resp),*sp])
    return [list(d),*res]
def main():
    import price
    dev=runtime()
    price.dev=dev
    assert g.og.STATE=='25834bfce345d71c7a6c66c3a3c1cc96cf4e5531ac3529728ae43051ef89e780'
    assert g.og.G==g.Q(3389,5000)
    path=F/'chain6.jsonl'
    assert hashlib.sha256(path.read_bytes()).hexdigest()=='1f5fb93a08c9a7d33fcba3bea39e8231f3276fdb728afa5a4af55d6c49aed05d'
    known={tuple(a[0]):a for a in map(json.loads,path.read_text().splitlines())}
    out=F/sys.argv[3]
    assert out.parent==F and not out.exists()
    with out.open('x') as fp:
        for k in range(2,7):
            count=0
            for d in words(k):
                if k>2 and (count==0 or count%128==0):
                    assert price.check(d)==known[d]
                a=occurrence(dev,d)
                if count%128==0:
                    z=occurrence(dev,rev(d))
                    for q,u in zip(a[1:],z[:0:-1]):
                        assert q[0]==u[0] and all(abs(x-y)<(1<<60)*1.e-7 for x,y in zip(q[1:],u[1:]))
                print(json.dumps(a,separators=(',',':')),file=fp,flush=True)
                count+=1
                if count%200==0:g.note('progress',k,count)
                assert resource.getrusage(resource.RUSAGE_SELF).ru_maxrss<1150000000
            g.note('validated',k,count)
    g.note('sha',hashlib.sha256(out.read_bytes()).hexdigest())
if __name__=='__main__':main()
