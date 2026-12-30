"""Use the invariant two-leg transfer on a physical bridge path inside the census."""
from pathlib import Path
from types import FunctionType
from fractions import Fraction as Q
from math import ceil
import json,sys,inspect
import numpy as np
import cuts20 as cm
from cuts20 import st,ROOT,sha
assert sha(Path(cm.__file__))=='671e48a55b24bd2aa51afc7b27fb1120369fd9b7e91eb908cc9926f769e960d2'
if not __debug__:raise RuntimeError('enable assertions')
def brute(m):
    h,w=m.shape
    original=set(zip(*np.nonzero(m)))
    out=np.zeros_like(m,dtype=bool)
    for y,x in original:
        if int(m[y,x]).bit_count()!=2:continue
        live=original-{(y,x)}
        stack=[next(iter(live))]
        while stack:
            j,i=stack.pop()
            if (j,i) in live:
                live.remove((j,i))
                for d,(a,b) in enumerate(((0,-1),(-1,0),(0,1),(1,0))):
                    if m[j,i]>>d&1:stack.append((j+a,i+b))
        out[y,x]=bool(live)
    return out
def bridges(M,n):
    B,h,w=M.shape
    # Labels of unit faces, with the outer face labelled zero.
    z=np.zeros((B,h+1,w+1),np.int16)
    z[:,1:h,1:w]=np.arange(1,(h-1)*(w-1)+1).reshape(h-1,w-1)
    pairs=[(z[:,1:h,:w],z[:,1:h,1:],(M[:,:h-1,:]&8)==0),
           (z[:,:h,1:w],z[:,1:,1:w],(M[:,:,:w-1]&4)==0)]
    for i in range(h*w):
        old=z.copy()
        for a,b,k in pairs:
            low=np.minimum(a,b)
            np.copyto(a,low,where=k)
            np.minimum(b,low,out=b,where=k)
        if np.array_equal(z,old):break
    else:raise AssertionError('face recurrence')
    u=z[:,:h,:w]
    pick=(u==z[:,1:,:w])&(u==z[:,:h,1:])&(u==z[:,1:,1:])&(np.bitwise_count(M)==2)
    if n<=11:
        assert all(np.array_equal(brute(m),q) for m,q in zip(M,pick))
    else:assert np.array_equal(brute(M[0]),pick[0])
    return pick[M!=0]
def special(c):
    label='j15' if c.G==Q(339,500) else 'g20'
    table=st.ref(label,sys.argv[2])
    meta=st.read(table.parent/'minimum-meta.json')
    file=table.parent.parent/('special2.json' if label=='j15' else 'special.json')
    spec=st.read(file)
    assert all(spec[k]==meta[k] for k in ('state','coeff','g','special'))
    assert spec['name']=='invariant' and Q(meta['g'])==c.G
    print('bridge schedule',file,sha(file),spec['special'])
    return spec
def lift(encode,spec):
    single=np.zeros((16,2),np.int32)
    link=np.zeros((2,16,16),np.int32)
    assert len(spec['singles'])==6 and len(spec['links'])==18
    for m,u,v in spec['singles']:
        assert m.bit_count()==2 and not single[m].any() and 0<u<1 and 0<v<1
        single[m]=[encode(ceil(Q(z)*(1<<60))) for z in (u,v)]
    for m,k,d,x in spec['links']:
        assert m.bit_count()==k.bit_count()==2 and d in (0,1) and m&(4<<d) and k&(1<<d)
        assert not link[d,m,k] and 0<x<1
        link[d,m,k]=encode(ceil(Q(x)*(1<<60)))
    assert np.sum(single<0)==12 and np.sum(link<0)==18
    return single,link
def attach(c,t,out):
    spec=special(c) if '--static' not in sys.argv else None
    text=inspect.getsource(cm.enhance)
    old="    exec(compile(prepare+t,'sprint#cuts','exec'),out)"
    assert text.count(old)==1
    text=text.replace(old,'    add_bridge(prepare,t,out,spec)')
    g=dict(vars(cm),add_bridge=add_bridge,spec=spec)
    exec(text,g)
    return g['enhance'](c,t,out)
def add_bridge(prepare,t,out,spec):
    out.update(lift=lift,spec=spec,bridges=bridges)
    pattern='  portlogs=channels(port,J,encode)'
    assert prepare.count(pattern)==1
    prepare=prepare.replace(pattern,pattern+'''
  global low_s,low_l
  low_s,low_l=lift(encode,spec)''')
    def replace(old,new):
        nonlocal t
        assert t.count(old)==1
        t=t.replace(old,new)
    replace('  Z=g[idx,:2]','''  Z=g[idx,:2]
  ispath=bridges(M,n)
  assert len(ispath)==N
  where=np.flatnonzero(ispath)
  code=low_s[v[where]]
  assert np.all(code<0)
  Z[where]=np.minimum(Z[where],code[:,:1])
  both=np.flatnonzero(ispath[a]&ispath[b])
  Z[N+both]=np.minimum(Z[N+both],(low_s[v[a[both]],0]+low_s[v[b[both]],0])[:,None])''')
    replace('  marked=decode((outside[:L]+g[idx,2:]).min(1))','''  fixed=g[idx,2:]
  fixed[where]=np.minimum(fixed[where],code[:,1:])
  marked=decode((outside[:L]+fixed).min(1))''')
    replace('  seam=decode((outside[N:N+E]+link[D]).min(1))','''  contact=link[D]
  left,right=v[a[both]],v[b[both]]
  fine=low_l[d[both],left,right]
  assert np.all(fine<0)
  contact[both]=np.minimum(contact[both],fine[:,None])
  seam=decode((outside[N:N+E]+contact).min(1))
  if len(both):
    rest=outside[N+both].min(1)
    combined=decode(rest+fine)+decode(rest+low_s[left,0]+low_s[right,1])+decode(rest+low_s[left,1]+low_s[right,0])
    marked[N+both]=np.minimum(marked[N+both],combined)''')
    exec(compile(prepare+t,'sprint#bridges','exec'),out)
def linked(c):
    g=cm.modified
    return FunctionType(g.__code__,dict(g.__globals__,enhance=attach))(c)
if __name__=='__main__':
    for flag in ('--nosplit','--noext'):
        if flag in sys.argv:sys.argv.remove(flag)
    original=st.main
    call=FunctionType(original.__code__,dict(original.__globals__,engine=linked,**{'__file__':__file__}))
    call()
