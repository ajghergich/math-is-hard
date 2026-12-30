"""Resolve the shorter-side estimate into the two physical orientations.

One run covers only one placement rule. Combine the two runs explicitly.
"""
import argparse
import hashlib
import json
import sys
from fractions import Fraction as Q
from pathlib import Path
from types import SimpleNamespace as ns
A=Path(__file__).resolve().parent
R=A.parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_bytes())
# The two sweeps exchange places on a quarter turn. Recover the other
# end by a half turn. Every port keeps its physical opposite.
RHO="""  def quarter(q):
    gg,ll,bb=q
    z=bb.copy()
    for d in (2,3):
      x,y=[np.flatnonzero(dl==j) for j in (d,d-2)]
      ids=np.ix_(pj[x],pj[y]) if d==2 else np.ix_(pj[y],pj[x])
      h=bb[ids]
      if d==3:h=h.transpose(1,0,2)
      z[np.ix_(x,y)]=h[:,:,::-1]
    return gg[pi][:,[1,0,3,2]],ll[pi[:99],::-1],z
  prices=(g,link,bridge)
  z=[prices]
  for j in range(4):z.append(quarter(z[-1]))
  assert all(np.array_equal(u,v) for u,v in zip(z[0],z[4]))
  old=[np.maximum.reduce(v) for v in zip(*z[:4])]
  for j,t in enumerate(prices):
    subset=(0,1,2,3) if COARSE else (AXIS,AXIS+2)
    t[:]=np.maximum.reduce([z[i][j] for i in subset])
    assert (t<=old[j]).all()
  assert all(np.array_equal(u,v) for u,v in zip(prices,quarter(quarter(prices))))
  for j in range(1,99):
    assert np.all(link[j]<=g[j,2:]+16384)
  del z,old
"""
def adapt(text):
    # Replace only the maxima and placement multiplicities. End generation,
    # admissible cuts, the contact comparisons and cost propagation are fixed.
    start=text.index('  for _ in range(3):\n    g[:]=np.maximum')
    stop=text.index('  port=[]\n',start)
    assert text[start:stop].count('np.maximum(')==3
    text=text[:start]+RHO+text[stop:]
    repl=[
      ('mult=(dh>=0).astype(int)+(dh>0)','mult=(dh>=AXIS).astype(int)'),
      ('for g in (a,a+1):','for g in (a+AXIS,):'),
      ('m=1+(h>w).astype(float)','m=(h>w).astype(float) if AXIS else np.ones_like(h,dtype=float)'),
      ('for H in ((0,6) if W==5 else (W,W+1)):','for H in ((6*AXIS if W==5 else W+AXIS),):')]
    for x,y in repl:
        assert text.count(x)==1,x
        text=text.replace(x,y)
    return text
def build(o):
    path=R/o.case
    assert path.is_dir() and path.parent==R
    sys.path.insert(0,str(path))
    import shortside as s
    assert Path(s.__file__).resolve()==path/'shortside.py'
    t=adapt(s.code)
    print('source change',hashlib.sha256(t.encode()).hexdigest(),o.axis,o.coarse)
    s.code=t
    base=s.environment
    def alt():
        z=base()
        z.update(AXIS=o.axis,COARSE=o.coarse)
        return z
    s.environment=alt
    return s
def run(o):
    s=build(o)
    s.run(o)
def merge(o):
    target=R/o.case
    end=read(o.ref)
    tabs=[]
    for fn,j in zip((o.h0,o.h1),(0,1)):
        t=read(fn)
        log=fn.with_suffix('.log').read_text().splitlines()
        assert log[-2]=='exit 0'
        stamp,=[l.split()[2:] for l in log if l.startswith('source change ')]
        assert stamp[1:]==[str(j),str(o.coarse)]
        if j==0:check=stamp[0]
        else:assert stamp[0]==check
        assert all(t[k]==end[k] for k in ('data_sha','special_sha','g','b','K'))
        pairs={(k,int(n)):(Q(x),Q(y)) for k,n,x,y in t['items']}
        assert len(pairs)==len(t['items']) and all(min(a)>=0 for a in pairs.values())
        tabs.append(pairs)
    assert set(tabs[0])==set(tabs[1]) and tabs[0]
    seen=set();table=[]
    for k,n,x,y in end['items']:
        assert (k,n) not in seen
        seen.add((k,n))
        old=Q(x),Q(y)
        if (k,n) in tabs[0]:
            new=tuple(u+v for u,v in zip(*(p[k,n] for p in tabs)))
            print('class',k,'energy',float(old[1]),'to',float(new[1]))
            if o.coarse:
                assert all(abs(x-y)<=Q(1,25000) for x,y in zip(old,new))
            best=list(map(min,old,new))
        else:best=old
        table.append([k,n,*map(str,best)])
    assert set(tabs[0])<=seen and len(seen)==25
    print('new totals',*[float(sum(Q(row[k]) for row in table)) for k in (2,3)])
    if o.save:
        e=dict(end,items=table,verification={str(f.relative_to(R)):sha(f) for f in (o.ref,o.h0,o.h1,o.h0.with_suffix('.log'),o.h1.with_suffix('.log'))})
        assert not o.save.exists()
        o.save.write_text(json.dumps(e,indent=2)+'\n')
        assert read(o.save)==e
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('case')
    p.add_argument('--coarse',action='store_true')
    cmd=p.add_subparsers(dest='task',required=True)
    q=cmd.add_parser('part')
    q.add_argument('axis',type=int,choices=(0,1))
    q.add_argument('table')
    q.add_argument('special')
    q.add_argument('--end',type=int,default=12,choices=[12])
    q.add_argument('--join',type=int,default=11,choices=[11])
    q.add_argument('--spans',nargs='+',default=['5','6','7','8','9','10','12','15'])
    q.add_argument('--save',type=Path)
    z=cmd.add_parser('merge')
    for k in ('h0','h1','ref'):z.add_argument(k,type=Path)
    z.add_argument('--save',type=Path)
    o=p.parse_args()
    assert __debug__
    (run if o.task=='part' else merge)(o)
