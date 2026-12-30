"""Compare the angular logs with each stored price and all 2^-60 integers."""
import argparse,hashlib,json,re,sys
from ast import literal_eval
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import numpy as np
if not __debug__:raise RuntimeError('Enable assertions')
O=Path(__file__).resolve().parents[1]
def digest(f):return hashlib.sha256(f.read_bytes()).hexdigest()
assert digest(O/'portable/provenance.py')=='c166a75ca9c70503a6fdf74b3bdea38b5a6e9a07f5fef01057827f915d58ad16'
assert digest(O/'portable/verify_caps.py')=='12507652d2d88424f76dff831189903134dfa14264aecf897ef883324e49bef2'
sys.path.insert(0,str(O/'portable'))
from provenance import EXPECTED
from verify_caps import output,verify,log
assert len(EXPECTED)==218
CLASSES={'direct':'small','balanced-gate':'balanced','root-gate':'root','bend':'bend',
         'cross':'cross','dense':'dense','product':'four'}
def read(path):
    def pairs(lst):
        d=dict(lst)
        assert len(lst)==len(d)
        return d
    return json.loads(path.read_text(),object_pairs_hook=pairs)
def reject(fn):
    try:fn()
    except AssertionError:return
    raise AssertionError('control accepted')
def idkey(k):return str(k) if type(k)==int else '.'.join(map(str,k))
def stamp(dim):
    S=O/('d%d'%dim)
    names=['angles']+(['bounds15'] if dim==15 else [])+[k+str(dim) for k in ('gauge','exact','freeze','radial','sites','contacts','engine')]
    return hashlib.sha256(''.join(digest(S/(f+'.py')) for f in names).encode()).hexdigest()
def manifest(root,dimension):
    m=read(root/'manifest.json')
    chart=read(root/'state.json')
    js={15:'0111010',17:'0111020'}[dimension]
    expected={k+'_sha256':digest(root/v) for k,v in [('input','input.npy'),('chart','state.json'),('gauge','W.npy'),('coeff','coeff.npz')]}
    assert chart['source_sha256']==expected['input_sha256'] and Q(chart['a'])==Q(16777215,16777216)
    assert chart['js']==js and 0<Q(chart['g'])<1
    assert m==dict(expected,js=js,state_sha256=chart['state_sha256'],g=str(Q(chart['g'])))
    return m
def one(text,pattern):
    matches=re.findall(pattern,text,re.M)
    assert len(matches)==1,(pattern,len(matches))
    return matches[0]
def side_of(s,k):
    ax,i,j=k
    p=ax+2 if i==15 else ax
    return int(p not in {0,1 if s==0 else 3})
def records(s,phase,m,f,code,path):
    text=log(path,m)
    assert ' code '+code+' phase '+phase+' '+str(s)+'\n' in text
    rec=read(f)
    t={}
    if phase=='base':
        values=literal_eval(one(text,r'^time [\d.]+ rss \d+ sites '+str(s)+r' (\{.*?\})$'))
        for k,v in values.items():
            assert type(k)==int and type(v)==float and EXPECTED[s,k].startswith('site')
            t[k]=v
        for a,i,j,tag,v,u in re.findall(r'^time [\d.]+ rss \d+ base '+str(s)+r' ([01])\.(\d+)\.(\d+) (\w+) (\S+) direct or default (\S+)$',text,re.M):
            k=tuple(map(int,(a,i,j)))
            assert k not in t and CLASSES[EXPECTED[s,k]]==tag,k
            x=Q(t[k[1]])*Q(t[k[2]])
            up=float(np.nextafter(float(x),np.inf))
            assert Q(up)>=x and 0<float(u)<100 and float(v)==min(float(u),up)
            if tag in ('dense','four'):assert float(u)==up
            t[k]=float(v)
        assert set(t)=={k for h,k in EXPECTED if h==s}
    else:
        side=int(phase[-1])
        for a,i,j,v in re.findall(r'^time [\d.]+ rss \d+ dense '+str(s)+' '+str(side)+r' ([01])\.(\d+)\.(\d+) (\S+)$',text,re.M):
            k=tuple(map(int,(a,i,j)))
            assert (s,k) in EXPECTED and k not in t
            t[k]=float(v)
        assert set(t)=={k for (h,k),v in EXPECTED.items() if h==s and v=='dense' and side_of(h,k)==side}
    assert len(t)==(109 if phase=='base' else 4)
    assert all(.0001<v<1 for v in t.values())
    assert rec==dict(sweep=s,phase=phase,meta=m,code=code,prices={idkey(k):float(v).hex() for k,v in t.items()})
    assert ' PASS partial %s %d entries %d shape and reduced-price controls %s %s\n'%(phase,s,len(t),f.name,digest(f)) in text
    return t
def four(s,f,dim,m,code,path):
    text=log(path,m)
    rec=read(f)
    ranks=rec['ranks']
    assert len(ranks)==4 and all(type(x)==int and 2<=x<=128 for x in ranks)
    wire={15:(25,40,16),17:(19,34,22,7,1)}[dim]
    support={}
    for J,k,p in re.findall(r'^time [\d.]+ rss \d+ checked side factors (\d+) rank (\d+) shift (\S+)$',text,re.M):
        J=int(J)
        assert J not in support and int(k)==(ranks[J] if J<len(ranks) else 0) and 0<float(p)<.02
        support[J]=int(k)
    assert set(support)==set(range(2*len(wire)-1))
    sectors={}
    for a,R,n,v in re.findall(r'^time [\d.]+ rss \d+ four-four Gram (\d+) spin (\d+) size (\d+) bound (\S+)$',text,re.M):
        k=int(a),int(R)
        width=sum(x*y for j,x in enumerate(ranks) for i,y in enumerate(wire) if abs(i-j)<=int(R)<=i+j)
        assert k not in sectors and 0<int(n)==width<=4906 and 0<float(v)<1
        sectors[k]=float(v)
    assert set(sectors)==set(product((0,1),range(len(ranks)+len(wire)-1)))
    values=literal_eval(one(text,r'^time [\d.]+ rss \d+ PASS direct four-four '+str(s)+r' (\[.*?\]) '+re.escape(f.name)+' '+digest(f)+'$'))
    assert len(values)==2
    for ax,v in enumerate(values):
        u=max(Q(x) for (h,R),x in sectors.items() if h==ax)
        assert type(v)==float and Q(760,10**8)<Q(v)-u<Q(765,10**8)
    assert rec==dict(meta=m,code=code,four_source=digest(f.parents[1]/('four%d.py'%dim)),sweep=s,ranks=ranks,prices=[v.hex() for v in values])
    return {(ax,15,15):v for ax,v in enumerate(values)}
def run(a):
    assert re.fullmatch('[A-Za-z0-9][A-Za-z0-9_-]*',a.label)
    root=O/('d%d'%a.dim)/a.label
    m=manifest(root,a.dim)
    code=stamp(a.dim)
    T={}
    overrides={}
    for item in a.log:
        phase,t,path=item.split(':',2)
        assert (phase,t) not in overrides
        overrides[phase,t]=Path(path)
    for t in (0,1):
        def inp(phase):
            path=overrides.pop((phase,str(t)),root.parent/('%s-%s-%d.log'%(phase,a.label,t)))
            return root/('%s-%d.json'%(phase,t)),path
        f,path=inp('base')
        V=records(t,'base',m,f,code,path)
        for phase in (() if a.table=='base' else ('side0','side1')):
            f,path=inp(phase)
            for k,u in records(t,phase,m,f,code,path).items():V[k]=min(V[k],u)
        if a.table=='caps44':
            f,path=inp('four')
            for k,u in four(t,f,a.dim,m,code,path).items():V[k]=min(V[k],u)
        for k,u in V.items():T[t,k]=u
    assert not overrides
    f=root/(a.table+'.npz')
    verify(f,output(m,T))
    print('PASS',f.name,digest(f),'218 prices and integers on',m['state_sha256'],m['g'])
    for key in ((0,5),(0,(0,15,7)),(1,(1,15,15))):
        w=T.copy()
        w[key]*=.999
        reject(lambda:verify(f,output(m,w)))
    w=T.copy()
    del w[1,5]
    reject(lambda:verify(f,output(m,w)))
    print('PASS rejected missing and 0.1 percent reduced site, three-four and four-four prices')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('dim',type=int,choices=(15,17))
    p.add_argument('label')
    p.add_argument('--table',choices=('base','caps','caps44'),default='caps44')
    p.add_argument('--log',action='append',default=[],help='Override one worker log as phase:sweep:path')
    run(p.parse_args())
