"""Use the pinned binary and guarded grid recurrences with sector inputs."""
from model import adapt,guard,chart,emit,sha,BASE,R
import re,math,sys,resource,hashlib

LIMIT={'input':100,'proposal':10**6,'factor':2**30,'difference':3*10**14,
       'rows':17012,'columns':84}
STAT={}
def test(name,v):
    v=float(v)
    assert 0<=v<LIMIT[name],(name,v)
    top,n=STAT.get(name,(0.,0))
    STAT[name]=(max(v,top),n+1)
def check_stat(s,nq):
    assert set(s)==set(LIMIT)
    for name,(x,n) in s.items():
        assert 0<=x<LIMIT[name] and type(n)==int and n>0
    assert s['factor'][1]==6*s['proposal'][1]
    assert all(s[name][1]==s['proposal'][1] for name in ('rows','columns','difference'))
    assert s['input'][1]<=s['proposal'][1]<=nq*s['input'][1]
def memory():
    peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if sys.platform!='darwin':peak*=1024
    if peak>1_720_000_000:raise MemoryError(('peak guard',peak))

HEAD=adapt.HEADER+'''from kernel import test as guard_test,memory
from blocks import project,norm,legs,sign
def build(dev,ranks_option):
  K,iH,iI,isp,alpha=dev.K,dev.iH,dev.iI,dev.isp,dev.a
  iu,iz,ib,e=dev.iu,dev.iz,dev.ib,dev.e
  m,idx,ar,nt=dev.m,dev.idx,dev.ar,range(16)
  dim,dim2=dev.d,dev.d**2
  cap4,leaf,contact=dev.cap4,dev.leaf,dev.contact
'''
def source(m):
    src=guard.patch(chart.code(m))
    def cut(a,b):
        j=src.index(a)
        return src[j:src.index(b,j)]
    s=HEAD+cut('  @lru_cache(None)\n  def factors(seq,m=m):','  iD=np.sqrt')
    s+=cut('  from collections import OrderedDict\n  memo=OrderedDict()', '  def split(A,sg):')
    s+=src[src.index('  def rotate(X,L,M):'):]
    def edit(a,b,n=1):
        nonlocal s
        s=adapt.fix(s,a,b,n)
    edit('==[9,36,54,36,9]','==[len(idx[q]) for q in ar]')
    edit('for g in ar:','for g in range(-2,3):',3)
    edit('  mag=np.array([0,1,0,-1,1,0,-1,1,0,-1,0,0])','  mag=m')
    s=s[:s.index('  flip=np.array(')]+'''  flip=dev.flip
  dualflip=(flip[:,None]+dim*flip).ravel()
  phase=dev.phase
'''+s[s.index('  phase=np.outer(phase,phase)'):]
    edit('range(3 if sp else 1)','range((max(ar)+1) if sp else 1)')
    edit('    if isspin:assert s_full(k,z)<2\n','')
    a=s.index('      F=K.reshape(',s.index('    if len(mid)==1:'))
    s=s[:a]+'''      Y=dev.single_input(seq,op,H[0,])
'''+s[s.index('    else:\n      if old and H',a):]
    edit('ranks=ranks_option or ((12,8,3) if n==9 else (7,4,2))','ranks=ranks_option')
    s=re.sub(r'\b144\b','dim2',s)
    s=re.sub(r'\b12\b','dim',s)
    for name,size,indent in [('factors',4,2),('layout',24,2),('dual',4,4),('side',2,6),('half0',8,6)]:
        tag='\n'+' '*indent+'def '+name+'('
        edit('@lru_cache(None)'+tag,'@lru_cache('+str(size)+')'+tag)
    edit('288*2**20','80*2**20')
    edit('2e-8,cap4(w)','4e-8,cap4(w)')
    edit('1e-7*m0*m1','5e-7*m0*m1')
    edit('      def calc0(h):\n','      def calc0(h):\n        memory()\n')
    edit('    def calc(S,h):\n','    def calc(S,h):\n      memory()\n')
    assert all(tag not in s for tag in ('np.zeros(144)','s_full(','i_field(','split(A','globals()'))
    compile(s,'<higher-kernel>','exec')
    return s

def make(m,dev,ranks):
    h={}
    exec(compile(source(m),'<higher-kernel>','exec'),h)
    return h['build'](dev,ranks)
