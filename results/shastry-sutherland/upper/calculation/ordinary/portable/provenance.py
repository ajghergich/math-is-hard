"""Check the selected K12 prices against the two complete numerical run logs."""
from ast import literal_eval
from collections import Counter
from fractions import Fraction as Q
import hashlib
from itertools import product
import json
from math import isfinite,isnan,ceil
from pathlib import Path
import re
import numpy as np

if not __debug__:raise RuntimeError('Enable assertions')
O=Path(__file__).resolve().parent.parent
META={'js':'011100','input_sha256':'a9dff0c7210e1b044686d2364b6091904f40e0198b8db43d7cc9b2d0f2458f5e',
      'gauge_sha256':'423e6e6331d494edc0da7455d1199dbd2faf2b1f229c99202e2b2a28cf7a926c',
      'coeff_sha256':'ed5727ba52e2c754f930bfa99078c4b4d706f47d0bb65c8c5e8c9da6a12d929c',
      'state_sha256':'991eca0684aed0988361145425dbf69f6a9afae6f5f729f17a77a6bfc1bd35c4','g':'13563/20000'}
BASIS={s for s in range(16) if bin(s).count('1')>=2}
PRICES={s:('site-big' if s==15 else 'site') for s in BASIS}
def kind(s,a,u,v):
    front={0,1 if s==0 else 3}
    L={j for j in range(4) if u>>j&1}
    R={j for j in range(4) if v>>j&1}
    if a+2 not in L or a not in R:return
    L.remove(a+2)
    R.remove(a)
    if len(L)==len(R)==3:return 'product'
    if max(len(L),len(R))==3:
        p,G=(a+2,R) if len(L)==3 else (a,L)
        if len(G)==2:return 'dense' if len(G&front)==1 else 'root-gate'
        return 'balanced-gate' if bool(G&front)==(p in front) else 'bend'
    if len(L)==len(R)==2 and len(L&front)==len(R&front)==1:return 'cross'
    return 'direct'
EXPECTED={(s,k):t for s in (0,1) for k,t in PRICES.items()}
for s,a,u,v in product(range(2),range(2),BASIS,BASIS):
    t=kind(s,a,u,v)
    if t:EXPECTED[s,(a,u,v)]=t
assert len(EXPECTED)==218

def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def parse(key):
    k=literal_eval(key)
    if type(k)!=int:assert type(k)==tuple and len(k)==3 and all(type(i)==int for i in k)
    return k
def logs():
    out={}
    for name,dense in [('full',False),('full34',True)]:
        text=(O/(name+'.log')).read_text()
        assert text.count('\nexit 0\n')==1
        hashes=['gauge.py','checker.py']+(['dense34.py'] if dense else [])+['coeff.npz','W.npy']
        assert ' inputs '+' '.join(digest(O/k) for k in hashes)+'\n' in text
        assert ' state '+META['state_sha256']+' g '+META['g']+' ' in text
        assert (' PASS 16 three-four pairs\n' if dense else ' PASS 218 caps complete\n') in text
        if dense:
            for s,key,value in re.findall(r'^time [\d.]+ rss \d+ bound (\d) (\(.*?\)) (\S+) native ',text,re.M):
                k=int(s),parse(key)
                assert EXPECTED[k]=='dense' and k not in out
                out[k]=float(value)
        else:
            for s,key,tag,value in re.findall(r'^time [\d.]+ rss \d+ cost (\d) (.*?) (\S+) cap (\S+) vs native ',text,re.M):
                k=int(s),parse(key)
                t=EXPECTED[k]
                assert tag==('reversed' if t in ('product','dense') else t) and k not in out
                out[k]=float(value)
            assert set(out)==set(EXPECTED)
            yield out
            out={}
    assert set(out)=={k for k,t in EXPECTED.items() if t=='dense'}
    yield out
def read(path):
    out={}
    with np.load(path,allow_pickle=False) as z:
        assert set(z.files)==set(META)|{'checked_sweeps','one','horizontal','vertical','one_i','horizontal_i','vertical_i'}
        assert np.array_equal(z['checked_sweeps'],[0,1])
        for k,v in META.items():assert z[k].shape==() and str(z[k])==v
        for a,key in enumerate(('one','horizontal','vertical')):
            X,Z=z[key],z[key+'_i']
            assert X.shape==Z.shape==((2,16) if not a else (2,16,16))
            assert X.dtype==np.float64 and Z.dtype==np.int64
            for ix in np.ndindex(X.shape):
                k=(ix[0],ix[1] if not a else (a-1,*ix[1:]))
                f=float(X[ix])
                if k not in EXPECTED:
                    assert isnan(f) and Z[ix]==0
                    continue
                assert 0<f<1 and int(Z[ix])==ceil(Q(f)*(1<<60)) and k not in out
                out[k]=f
    assert set(out)==set(EXPECTED)
    return out
def check(base,dense,table):
    assert set(EXPECTED)==set(base)==set(table)
    assert set(dense)=={k for k,t in EXPECTED.items() if t=='dense'}
    for k,t in EXPECTED.items():
        s,key=k
        if t in ('product','dense'):
            a,u,v=key
            assert Q(base[k])>=Q(base[s,u])*Q(base[s,v]),('understated product',k)
        if t=='dense':assert 0<dense[k]<base[k]
        assert table[k]==dense.get(k,base[k]),('wrong selected value',k)
def main():
    for path,h in (('coeff.npz',META['coeff_sha256']),('W.npy',META['gauge_sha256']),
                   ('base.npz','8295139e6b9250c53565cb5a3547f1a78a4007fb8e92f8bcde1aa4805f90e0a8'),
                   ('full34.json','e81d55569b00dc740bfca0cb9ec0003e0d09186d74d554d8b289e366763d5006'),
                   ('caps34.npz','c8f7c043ec2a0ae0047d109bf86bd5737fd800dc38f686f41815429855e6b986')):
        assert digest(O/path)==h
    raw,dense=logs()
    assert read(O/'base.npz')==raw
    extra=json.loads((O/'full34.json').read_text())
    assert extra['state']==META['state_sha256'] and extra['coeff']==META['coeff_sha256']
    assert len(extra['records'])==16 and {(s,(a,i,j)):v for s,a,i,j,v in extra['records']}==dense
    tab=read(O/'caps34.npz')
    check(raw,dense,tab)
    print('selected',dict(Counter(EXPECTED.values())))
    print('PASS 218 exact binary64 entries and upward integers match run logs, all 20 reversed entries covered by exact products in base, 16 dense replacements')
    tests=0
    for h in ('dense','product','direct'):
        k=next(k for k,t in EXPECTED.items() if t==h)
        bad=tab.copy()
        bad[k]*=.999
        try:check(raw,dense,bad)
        except AssertionError:tests+=1
    try:check(raw,{},tab)
    except AssertionError:tests+=1
    assert tests==4
    print('PASS rejected 0.1 percent reductions in dense, product and direct prices, plus missing replacements')
if __name__=='__main__':main()
