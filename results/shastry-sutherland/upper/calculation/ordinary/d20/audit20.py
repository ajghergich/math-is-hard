"""Check signed table accounting and all bent Gram inequalities over rationals."""
import argparse,hashlib,json,re,sys
from pathlib import Path
from fractions import Fraction as Q
from itertools import product
import numpy as np
if not __debug__:raise RuntimeError('Enable assertions')
F=Path(__file__).resolve().parent
O=F.parent
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
for name,key in [('provenance.py','c166a75ca9c70503a6fdf74b3bdea38b5a6e9a07f5fef01057827f915d58ad16'),
                 ('verify_caps.py','12507652d2d88424f76dff831189903134dfa14264aecf897ef883324e49bef2'),
                 ('integer_gauge.py','51217aaf75df21cb34dbf8e0bde893a94dbe14e093e8ee51d4fc0ff59189642b')]:
    assert sha(O/'portable'/name)==key
sys.path.insert(0,str(O/'portable'))
from provenance import EXPECTED
from verify_caps import output,verify,log
from integer_gauge import positive
assert len(EXPECTED)==218
D={(0,1):17,(0,-1):9,(1,1):22,(1,-1):27,(2,1):18,(2,-1):13,(3,1):4,(3,-1):5,(4,1):1}
RANKS=(20,24,11,3)
MASS=Q(125,10**8)
def key(x):
    z=tuple(map(int,x.split('.')))
    assert len(z) in (1,3)
    return z[0] if len(z)==1 else z
def distinct(rows):
    d=dict(rows)
    assert len(d)==len(rows)
    return d
def nu(Z):
    return json.loads(Z,object_pairs_hook=distinct)
def rejected(fn):
    try:fn()
    except AssertionError:return
    raise AssertionError('bad control')
def gram_check(A,B,u):
    assert A.shape==B.shape==(len(A),len(A)) and 0<len(A)<=27
    assert A.dtype==B.dtype==np.float64 and np.isfinite(A).all() and np.isfinite(B).all()
    assert Q(u)>6*MASS
    y=(Q(u)-6*MASS)**2-Q(12,10**9)
    X=[[Q(float(a))+Q(float(b)) for a,b in zip(v,w)] for v,w in zip(A,B)]
    den=y.denominator*max(v.denominator for row in X for v in row)
    def integer(z):
        q,r=divmod(den*z.numerator,z.denominator)
        assert not r
        return q
    H=[[2*int(i==j)*integer(y)-integer(X[i][j])-integer(X[j][i]) for j in range(len(A))] for i in range(len(A))]
    positive(H)
def classify(t,k):
    v=EXPECTED[t,k]
    if v in ('site','direct','cross'):return 'low'
    if v in ('site-big','balanced-gate','root-gate'):return 'signs'
    if v=='dense':
        ax,i,j=k
        p=ax+2 if i==15 else ax
        return 'side'+str(int(p not in {0,1 if t==0 else 3}))
    assert v in ('bend','product')
    return v
def readpiece(root,m,t,phase,join):
    f=root/('%s-%d.npz'%(phase,t))
    stamp=' selected piece %s %d %s\n'%(phase,t,sha(f))
    assert join.count(stamp)==1
    with np.load(f,allow_pickle=False) as z:
        h=nu(str(z['header']))
        assert h['manifest']==m and h['phase']==phase and h['sweep']==t
        if phase in ('plus','minus'):assert h['ranks']==list(RANKS)
        code=h['code']
        assert ' '+code+'\n' in join and re.fullmatch('[0-9a-f]{64}',code)
        V=distinct([(key(k),float.fromhex(v)) for k,v in h['prices'].items()])
    kind='signs' if phase in ('plus','minus') else phase
    assert set(V)=={k for j,k in EXPECTED if t==j and classify(t,k)==kind}
    return V

def bend(root,t,k,v):
    axis,i,j=k
    names=['bend_%d.%d.%d_%d_%d'%(axis,i,j,u,s) for u,s in D]
    with np.load(root/('plus-%d.npz'%t),allow_pickle=False) as A,np.load(root/('minus-%d.npz'%t),allow_pickle=False) as B:
        for z,name in zip(D,names):
            assert A[name].shape==(D[z],D[z])
            gram_check(A[name],B[name],v)
        rejected(lambda:gram_check(A[names[0]],B[names[0]],1.e-8))
        def smaller():
            for name in names:gram_check(A[name],B[name],.99*v)
        rejected(smaller)

def check(a):
    import dimensions20
    widths=dimensions20.verify(D,RANKS)
    assert re.fullmatch('[A-Za-z0-9][A-Za-z0-9_-]*',a.label)
    root=F/a.label
    m=nu((root/'manifest.json').read_text())
    assert m['js']=='01110210'
    for v,k in [('input.npy','input'),('state.json','chart'),('W.npy','gauge'),('coeff.npz','coeff')]:
        assert m[k+'_sha256']==sha(root/v)
    chart=nu((root/'state.json').read_text())
    assert chart['source_sha256']==m['input_sha256'] and chart['state_sha256']==m['state_sha256']
    assert Q(chart['g'])==Q(m['g']) and chart['js']==m['js'] and Q(chart['a'])==Q(16777215,16777216)
    path=a.log or (F/('products-%s.log'%a.label if a.products else 'join-%s-both.log'%a.label))
    text=log(path,m)
    out=root/('caps.npz' if a.products else 'caps44.npz')
    assert ' verified '+out.name+' '+sha(out)+' ' in text
    assert ' aggregator '+sha(F/'join20.py')+' ' in text
    assert ' PASS 218 signed angular prices' in text
    prices=distinct([((int(t),key(k)),(float(v),float(u))) for t,k,v,u in re.findall(
        r'^time [\d.]+ rss \d+ selected (\d) ([0-9.]+) (\S+) direct (\S+)$',text,re.M)])
    assert set(prices)==set(EXPECTED)
    T={}
    sectors=re.findall(r'^time [\d.]+ rss \d+ four-four (\d) (\d) (-?\d) width (\d+) bound (\S+)$',text,re.M)
    assert len(sectors)==(0 if a.products else 64)
    for t in (0,1):
        V={phase:readpiece(root,m,t,phase,text) for phase in ('plus','minus','low','side0','side1')}
        B={}
        if not a.products:
            for ax,j,s,n,x in sectors[32*t:32*(t+1)]:
                z=int(ax),int(j),int(s)
                width=sum(k*v for h,k in enumerate(RANKS) for (i,f),v in D.items() if abs(h-i)<=int(j)<=h+i)
                assert z not in B and width==int(n)==widths[int(j),int(s)]<=4906 and 0<float(x)<1
                B[z]=float(x)
            assert set(B)==set(product((0,1),range(8),(1,-1)))
        for h,k in EXPECTED:
            if h!=t:continue
            kind=classify(t,k)
            v,u=prices[t,k]
            if kind=='signs':assert u==max(V['plus'][k],V['minus'][k])
            elif kind=='bend':bend(root,t,k,u)
            elif kind=='product':
                if a.products:assert u==1.
                else:
                    top=max(Q(x) for (ax,j,s),x in B.items() if ax==k[0])
                    assert Q('8.95')*MASS<Q(u)-top<Q('9.05')*MASS
            else:assert V[kind][k]==u
            if type(k)==int:assert v==u
            else:
                x=Q(prices[t,k[1]][0])*Q(prices[t,k[2]][0])
                upper=float(np.nextafter(float(x),np.inf))
                assert Q(upper)>=x and v==min(u,upper)
            T[t,k]=v
    verify(out,output(m,T))
    print('PASS 218 prices and integers, all eight exact symmetric bend Gram inequalities',sha(out))
    for k in ((0,5),(1,(0,15,7)),(0,(1,15,15))):
        U=T.copy()
        U[k]*=.999
        rejected(lambda:verify(out,output(m,U)))
    U=T.copy()
    del U[0,5]
    rejected(lambda:verify(out,output(m,U)))
    print('PASS rejected missing and 0.1 percent decreased prices, and 1 percent decreased bend bounds')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('label')
    p.add_argument('--products',action='store_true')
    p.add_argument('--log',type=Path)
    check(p.parse_args())
