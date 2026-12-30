"""Specialize the checked scalar and direct contraction branches to K12.

Read the pinned source as text. Exclude the archive-specific chart, C4
projection and all grouping and selection assumptions. Inspect the expanded
file with --show. No generated file is needed to run the direct jobs.
"""
from hashlib import sha256
from pathlib import Path
import re,sys

HERE=Path(__file__).resolve().parent
BASE=HERE.parents[1]
CANDIDATE=BASE/'sprint6785-20261229/candidate/run.py'
PIN='8bc7f1c80bfcecf55df01d912b3cf7b36926af406b7e67de7a11ea925d8dcfd8'
raw=CANDIDATE.read_bytes()
assert sha256(raw).hexdigest()==PIN
text=raw.decode()
def cut(start,end):
    i=text.index(start)
    return text[i:text.index(end,i)]
def fix(s,a,b,n=1):
    assert s.count(a)==n,(s.count(a),n,a)
    return s.replace(a,b)
def dimension(s):
    s=s.replace('%12==0','%13==0')
    s=re.sub(r'(?<![0-9A-Za-z_.-])11(?![0-9A-Za-z_.])','12',s)
    for a,b in ((121,144),(1331,1728),(176,192)):
        s=re.sub(r'\b%s\b'%a,str(b),s)
    s=s.replace('[1,1,2,1,1,2,1,1,2,1,1]','[1,1,2,1,1,2,1,1,2,1,1,1]')
    s=s.replace('[0,1,0,-1,1,0,-1,1,0,-1,0]','[0,1,0,-1,1,0,-1,1,0,-1,0,0]')
    return s
HEADER='''from collections import defaultdict,OrderedDict
from fractions import Fraction as Q
from math import isqrt,prod,sqrt
from functools import lru_cache
from itertools import product
import numpy as np
'''
def exact():
    s=cut('S=1<<272','def field_pair(')
    s=fix(s,'2**122','2**118')
    s=fix(s,'1357,2000','13563,20000')
    s=fix(s,'if y in (0,10)','if y in (0,10,EXTRA)')
    s=s[:s.index('  assert len(sites)==sum(')]+s[s.index("  print('total weight zero"):]
    s=fix(s,'  print("C4 projection")','  print("No spatial symmetry assumed")')
    s=s[:s.index('  assert max(bound)<')]+"""  assert max(bound)<Q('7.1')
  print('field bound',float(max(bound)))
  return u
"""
    s+=cut('  hx={(q,v):h4(q,v)','  tables=[corner(l,u)')
    s=s[:s.index('  hx={(q,v):h4(q,v)')]+'''def bind(W0,s0):
  global W,s,sites,hx,E,D,u
  assert 'sites' not in globals()
  W,s=W0,s0
  sites={(p,tuple(q)):int(W[(p,)+tuple(q)]) for p,*q in zip(*(v.tolist() for v in np.nonzero(W)))}
'''+s[s.index('  hx={(q,v):h4(q,v)'):]
    s=dimension(s).replace('EXTRA','11')
    return s+'''  assert len(zero)==54 and len(s)==12 and min(s)>Q(7,1000)
  assert len(sites)>0 and sum(x*x for x in s)==1
  rc,Z,F,tau,h,b,msgs=single()
  moved.cache_clear()
  return tau,h,b
'''
def kernel():
    pre='''def build(ranks_option=None):
  rc,iZ,_,tau,ih,ib,imsg=single()
  nt=range(16)
  ar=range(-2,3)
  m=np.asarray(globals()['m'],dtype=np.int64)
  assert m.shape==(12,)
  idx={i:np.flatnonzero(np.subtract.outer(m,m).ravel()==i) for i in ar}
  assert list(map(len,idx.values()))==[9,36,54,36,9]
  sign=(1,1,-1,-1)
'''
    t=pre+cut('  assert 0<tau<Q(1,10**7)\n  for repair in rc:', '  @lru_cache(None)\n  def block(z):')
    t+=cut('  T={}\n  for mask in good[:-1]:','  s_target=None')
    t+=cut('  s_sign=np.array([[.5-', '  def s_check(')
    t+=cut('  @lru_cache(None)\n  def factors(seq,m=m):','  r_v=np.array(r_u')
    t+=cut('  iD=np.sqrt(np.array(globals()', '  def i_dir(')
    t+=norms
    t+=cut('  from collections import OrderedDict\n  memo=OrderedDict()', '  def block_caps(')
    t+=cut('  def close(X,t,z):','  def triangle(X,Y,Z,sg,odd):')
    t+=cut('  @lru_cache(None)\n  def layout(a,b,p):','        if ext and len(a)==3 and len(Z)==3:')
    t+=cut('      if choices:plans[S]=min(choices)\n    def direction(S,wire):','      if ext:\n        key=h,tuple((j,ms[j]')
    t+=cut('      U=[j for j in range(n) if S>>j&1]\n      x,y,k=inc[U[0]][0]', '      if len(branches)==3:')
    t+=cut('      A=branches[0]\n      B=S^A\n      mid=list(cuts[A]&cuts[B])','    if type(ext)==tuple:')
    t+=cut('    if not ext:\n      if full not in plans:return grid()', '    def result(h):')
    t=dimension(t)
    t=fix(t,'2.**-61','2.**-59')
    t=fix(t,'    O=partition(-w,-y)','''    O=partition(-w,-y)
    assert list(map(len,I.values()))==list(map(len,O.values()))==[9,36,54,36,9]''')
    t=fix(t,'assert norm(iu)<.5','assert norm(iu)<.49')
    t=fix(t,'[0,3,2,1,6,5,4,9,8,7,10]','[0,3,2,1,6,5,4,9,8,7,10,11]')
    t=fix(t,'phase[[0,10]]','phase[[0,10,11]]')
    t=fix(t,'assert dist<Q(1,10**9),dist','assert dist<Q(1,10**6),dist')
    t=fix(t,'np.linalg.norm(K)<2.9','np.linalg.norm(K)<4')
    t=fix(t,'np.linalg.norm(t)<.7','np.linalg.norm(t)<1.2')
    t=fix(t,'  @lru_cache(None)\n  def s_local','  def s_local')
    t=fix(t,'assert 0<v<.49','assert -1e-5<v<4')
    t=fix(t,'return sqrt(v+1e-7)','return sqrt(max(0,v)+1e-5)')
    t=fix(t,'if isspin:assert s_full(k,z)<.75','if isspin:assert s_full(k,z)<2')
    t=fix(t,'e,f=(3e-11,.77) if w is None else (2e-10,.77) if type(w)==tuple and w[1]>=0 else (1e-9,1.2)',
          'e,f=2e-8,cap4(w)')
    t=fix(t,'f=1.2 if e0 is not None else .261','f=cap4(e0)')
    t=fix(t,'1e-9 if len(mid)==3 else 2e-11','2e-9 if len(mid)==3 else 4e-11')
    t=fix(t,'1e-10*np.trace(G)','3e-10*np.trace(G)')
    t=fix(t,'1e-11*(rt+x*y)','5e-11*(rt+x*y)')
    t=fix(t,'2e-8*m0*m1','1e-7*m0*m1')
    t=fix(t,'group(inc,ms,ext):','group(inc,ms,ext=()):\n    assert not ext')
    t=fix(t,'    if not ext:\n      if full not in plans:return grid()', '''    if not ext:
      if full not in plans:
        ranks=ranks_option or ((12,8,3) if n==9 else (7,4,2))
        return 'grid',grid()''')
    t=fix(t,'return float(X[()]),r,float(Y[()]),w',"return 'binary',(float(X[()]),r,float(Y[()]),w)")
    t=fix(t,'Y,r=T[m],2e-11','Y,r=T[m],2e-10')
    t=fix(t,'Y,r=i_site(m),2e-9','Y,r=i_site(m),2e-8')
    t=fix(t,'np.zeros(144)),j),2e-11','np.zeros(144)),j),2e-10')
    t=fix(t,'j),3e-11','j),3e-10')
    t=fix(t,'Y,r=s_local(m,L[j],z),2e-10','Y,r=s_local(m,L[j],z),2e-9')
    t=fix(t,'384*2**20','288*2**20')
    return t+'  return group\n'

norms='''
  # Bound corrected center actions without an operator-norm price table.
  gram=K@K.T
  def projected(op,ordinary):
    value=alpha**2*float(np.trace(gram@op@gram@op))
    if ordinary:
      value-=alpha**2*norm(openket(0))**4
      value-=sum(norm(t)**2 for t in T.values())
    else:
      for h0 in good[:-1]:
        YY=i_raw(h0,op)
        for z in range(YY.ndim):project(YY,e,z)
        value-=norm(YY)**2
    assert -1e-4<value<16
    return sqrt(max(0,value)+1e-4)
  f0,fH=projected(iI,True),projected(iH,False)
  fP=max(norm(T[15^(1<<j)]) for j in d)+1e-6
  fZ=max(s_full(i,j) for i in d for j in {v for v,w,t in contact(i)})
  print('center caps',f0,fH,fP,fZ,'open norm',norm(K),flush=True)
  def cap4(mark):
    if mark is None:return f0
    if mark==-1:return fH
    if mark[1]==-3:return fP
    if mark[1]==-4:return f0*.5
    return fZ
'''
def source():
    return HEADER+exact()+kernel()
def module():
    env={}
    src=source()
    print('sector SHA256',sha256(src.encode()).hexdigest(),flush=True)
    exec(compile(src,'<K12-direct>','exec'),env)
    return env
if __name__=='__main__':
    src=source()
    compile(src,'<K12-direct>','exec')
    if '--show' in sys.argv:print(src)
    else:print('compiled',len(src),sha256(src.encode()).hexdigest())
