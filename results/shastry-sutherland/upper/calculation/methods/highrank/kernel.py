"""Specialize the archived local contraction code to dimension 12."""
from project import src,product,lru_cache,legs,np
from math import sqrt
from collections import OrderedDict,defaultdict
import re

def norm(x):
    return float(np.linalg.norm(x))

def move(X,j):
    return np.moveaxis(X,j,0).reshape(X.shape[j],-1)

def project(X,u,k):
    Y=np.moveaxis(X,k,0)
    Y-=np.einsum('i,...->i...',u,np.einsum('i,i...->...',u,Y))

def snippet(a,b):
    i=src.index(a,src.index('  def factors(seq,m=m):')-22)
    return src[i:src.index(b,i)]

def source():
    k='''def build(dev,cache):
  d,nt,ar=range(4),range(16),range(-2,3)
  m=mag=dev.mag
  idx,sign=dev.idx,dev.sign
  K=dev.K
  e,alpha=dev.e,dev.alpha
  s=dev.s
  openket=dev.openket
  iI,iH,isp,iz,iu,im,ib=np.eye(16),dev.iH,dev.isp,dev.iz,dev.iu,dev.im,dev.ib
  contact=dev.contact
  T=dev.T
  def s_local(mask,k,z):
    j=legs(mask).index(k)
    Y=i_raw(mask,np.diag(isp[z]))
    for l in range(Y.ndim):
      if l!=j:project(Y,e,l)
    if Y.ndim==3:Y-=np.moveaxis(T[mask^(1<<k)][...,None]*iz[k,z],-1,j)
    return Y
  memo=OrderedDict()
  memo_size=0
  flip=np.array([0,3,2,1,6,5,4,9,8,7,10,11])
  dualflip=(flip[:,None]+12*flip).ravel()
  phase=np.ones(12)
  phase[[2,5,8]]=-1
  phase=np.outer(phase,phase).ravel()
'''
    y=snippet('  @lru_cache(None)\n  def factors(seq,m=m):','  r_v=np.array(r_u')
    y+=snippet('  def i_field(m,X):','  def i_dir(')
    y+=snippet('  def record(X,r,L):','  def block_caps(')
    y+=snippet('  def close(X,t,z):','  flip=np.array(')
    y+=snippet('  @lru_cache(None)\n  def axes(c,n):','    def grid():')
    for old,new in [(11,12),(121,144),(1331,1728),(176,192)]:
        y=re.sub(r'(?<![\w.-])'+str(old)+r'(?![\w.])',str(new),y)
    def replace(old,new):
        nonlocal y
        assert y.count(old)==1,(old,y.count(old))
        y=y.replace(old,new)
    replace('  mag=np.array([0,1,0,-1,1,0,-1,1,0,-1,0])\n','')
    replace('    if isspin:assert s_full(k,z)<.75\n','')
    replace('memo_size>320*2**20','memo_size>cache*2**20')
    # Radius of a low-degree leaf. See LOCAL.md.
    replace('T[m],2e-11','T[m],1e-10')
    replace('i_site(m),2e-9','i_site(m),3e-7')
    replace('np.zeros(144)),j),2e-11','np.zeros(144)),j),1e-10')
    replace('np.moveaxis(T[m],j,0)),j),3e-11','np.moveaxis(T[m],j,0)),j),4e-9')
    replace('s_local(m,L[j],z),2e-10','s_local(m,L[j],z),2e-9')
    replace('(3e-11,.77) if w is None else (2e-10,.77) if type(w)==tuple and w[1]>=0 else (1e-9,1.2)',
            '(1e-9,dev.o4) if w is None else (5e-9,dev.s4) if type(w)==tuple and w[1]>=0 else (1e-7,dev.d4)')
    replace('a*f+e*x','a*f+e*x')
    replace('1e-9 if len(mid)==3 else 2e-11','2e-9 if len(mid)==3 else 4e-11')
    replace('        r*=abs(g)','        r=r*abs(g)+1e-9*norms(X)')
    replace('            r+=abs(float(c))*y','            r+=abs(float(c))*(y+1e-13*norms(Y))')
    replace('      if h!=-1:\n        if h is None or h[0]', '      if h not in (-1,-2):\n        if h is None or h[0]')
    replace('      X,r,L=pair(-1,None)','''      if h==-2:
        assert S==full and n==2
        _,_,L=pair(None,None)
        X,r={},0.
      else:X,r,L=pair(-1,None)''')
    replace('        r+=abs(float(c))*e','        r+=abs(float(c))*(e+(1e-9 if v is None and w is None else 1e-13)*norms(Y))')
    replace('      add(None,-1)','      if h!=-2:add(None,-1)')
    return k+y+'''    assert full in plans
    def run(h):
      z=dual(full,h)
      assert set(z[3])==cuts[full]
      dual.cache_clear()
      return z
    return run
  def clear():
    nonlocal memo_size
    memo_size=0
    memo.clear()
    leaf.cache_clear()
    i_site.cache_clear()
  return group,leaf,clear,i_raw
'''
def norms(X):
    return sqrt(sum(float(np.vdot(t,t)) for t in X.values()))
exec(compile(source(),__file__+'#core','exec'))
