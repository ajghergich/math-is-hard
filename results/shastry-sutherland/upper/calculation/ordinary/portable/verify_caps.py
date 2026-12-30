"""Reconcile all portable K12 log entries and arrays before adding any 4+4 prices."""
from pathlib import Path
from ast import literal_eval
from math import ceil,isnan
from fractions import Fraction as Q
from itertools import product
import argparse,json,re
import numpy as np
from provenance import EXPECTED,digest,O,parse
P=O/'portable'
CLASSES={'direct':'small','balanced-gate':'balanced','root-gate':'root','bend':'bend',
         'cross':'cross','dense':'product','product':'product'}

def log(path,m):
    text=path.read_text()
    assert text.count('\nexit 0\n')==1
    assert ' checked state '+m['state_sha256']+' coupling '+m['g']+' ' in text
    assert ' checked gauge '+m['coeff_sha256']+' '+m['gauge_sha256']+'\n' in text
    return text
def ordinary(root,m,run,stage):
    out={}
    text=log(P/(stage+'-'+run+'.log'),m)
    stamp=' source hashes '+' '.join(digest(f) for f in (P/'freeze.py',P/'check.py',root/'manifest.json'))
    assert stamp+'\n' in text
    assert ' PASS 22 sites, 196 contacts, rejected missing and decreased caps '+stage+'\n' in text
    file='caps.npz' if stage=='dense' else 'base.npz'
    assert ' '+file+' '+digest(root/file)+'\n' in text
    if stage=='base':
        for s,vals in re.findall(r'^time [\d.]+ rss \d+ sites ([01]) (\{.*?\}) rejected ',text,re.M):
            for i,v in literal_eval(vals).items():
                k=int(s),i
                assert k not in out and EXPECTED[k].startswith('site')
                out[k]=v
        for s,a,i,j,tag,val in re.findall(r'^time [\d.]+ rss \d+ contact (\d) (\d) (\d+) (\d+) (\S+) (\S+)$',text,re.M):
            k=int(s),(int(a),int(i),int(j))
            assert k not in out and CLASSES[EXPECTED[k]]==tag
            out[k]=float(val)
        assert set(out)==set(EXPECTED)
        for k,t in EXPECTED.items():
            if t in ('dense','product'):
                s,(_,i,j)=k
                assert Q(out[k])>=Q(out[s,i])*Q(out[s,j])
    else:
        for s,ij,val in re.findall(r'^time [\d.]+ rss \d+ direct34 (\d) (\(.*?\)) (\S+) \d+$',text,re.M):
            k=int(s),parse(ij)
            assert k not in out and EXPECTED[k]=='dense'
            out[k]=float(val)
        assert set(out)=={k for k,v in EXPECTED.items() if v=='dense'}
    return out

def output(m,t):
    assert set(t)==set(EXPECTED)
    z={**m,'checked_sweeps':np.array([0,1])}
    for a,key in enumerate(('one','horizontal','vertical')):
        dims=(2,16) if not a else (2,16,16)
        x=np.full(dims,np.nan)
        y=np.zeros(dims,dtype=np.int64)
        for ix in np.ndindex(dims):
            k=(ix[0],ix[1] if not a else (a-1,*ix[1:]))
            if k in t:
                u=t[k]
                assert type(u)==float and 0<u<1
                x[ix]=u
                y[ix]=ceil(Q(u)*(1<<60))
        z[key]=x
        z[key+'_i']=y
    return z
def verify(f,data):
    with np.load(f,allow_pickle=False) as z:
        assert len(z.files)==len(data) and set(z.files)==set(data)
        for k,v in data.items():
            assert z[k].dtype==np.asarray(v).dtype
            if z[k].dtype==np.float64:assert np.array_equal(z[k],v,equal_nan=True),k
            else:assert np.array_equal(z[k],v),k
def four(root,m,path):
    text=log(path,m)
    stamp=' sources '+' '.join(digest(f) for f in (P/'freeze.py',O/'gauge.py',O/'dense44.py',O/'d14'/'blocks14.py',P/'pair44.py'))
    assert stamp+'\n' in text
    src=root/'pairs44.json'
    assert ' PASS 4 four-four contacts pairs44.json '+digest(src)+'\n' in text
    r=json.loads(src.read_text())
    assert r['metadata']==m and len(r['records'])==4
    assert len(r['ranks'])==3 and all(type(v)==int and 2<=v<=128 for v in r['ranks'])
    f={}
    for s,h,t,k,p in re.findall(r'^time [\d.]+ rss \d+ factor (\d) (\d) (-?\d) rank (\d+) p (\S+)$',text,re.M):
        key=int(s),int(h),int(t)
        assert key not in f and r['ranks'][int(h)]==int(k) and 0<float(p)<.02
        f[key]=float(p)
    assert set(f)==set(product((0,1),(0,1,2),(1,-1)))
    B={}
    for s,a,t,n,v in re.findall(r'^time [\d.]+ rss \d+ center (\d) (\d) (-?\d) order (\d+) bound (\S+)$',text,re.M):
        k=int(s),int(a),int(t)
        assert k not in B and 0<int(n)<=4906 and 0<float(v)<1
        B[k]=float(v)
    assert set(B)==set(product((0,1),(0,1),(1,-1)))
    out={}
    for s,a,i,j,v in r['records']:
        k=s,(a,i,j)
        assert EXPECTED[k]=='product' and k not in out and type(v)==float
        upper=max(Q(B[s,a,t]) for t in (1,-1))
        assert upper+Q(89,10)*Q(4,10**7)<Q(v)<upper+Q(91,10)*Q(4,10**7)
        out[k]=v
    return out
def run(a):
    root=P/a.label
    m=json.loads((root/'manifest.json').read_text())
    assert m['js']=='011100'
    for name,key in [('input.npy','input'),('state.json','chart'),('W.npy','gauge'),('coeff.npz','coeff')]:
        assert m[key+'_sha256']==digest(root/name)
    run=a.run or a.label
    T=ordinary(root,m,run,'base')
    verify(root/'base.npz',output(m,T))
    X=ordinary(root,m,run,'dense')
    for k,v in X.items():T[k]=min(T[k],v)
    verify(root/'caps.npz',output(m,T))
    print('PASS all 218 log entries and integers, 20 upward products, 16 direct three-four contacts',digest(root/'caps.npz'))
    if a.pairs:
        U=four(root,m,P/('pairs-'+run+'.log'))
        for k,v in U.items():
            print('price',k,'product',T[k],'replacement',v,'ratio',v/T[k])
            T[k]=min(T[k],v)
        dst=root/'caps44.npz'
        d=output(m,T)
        if not dst.exists():
            with dst.open('xb') as f:np.savez(f,**d)
        verify(dst,d)
        print('PASS four direct four-four contacts',digest(dst))
    else:dst=root/'caps.npz'
    control=T.copy()
    controls=0
    for k in [(0,(1,15,15)),(1,(0,15,11)),(1,5)]:
        control[k]*=.99
        try:verify(dst,output(m,control))
        except AssertionError:controls+=1
        control[k]=T[k]
    assert controls==3
    print('PASS rejected decreased site, dense three-four and four-four contact values')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('label')
    p.add_argument('--run')
    p.add_argument('--pairs',action='store_true')
    run(p.parse_args())
