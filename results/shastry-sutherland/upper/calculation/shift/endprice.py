"""Price cap words by directional switches and nonnegative incident terms.

Do not change the middle transfer or the finite and infinite joining rules.
"""
from pathlib import Path
import inspect,sys,hashlib,json,argparse
from fractions import Fraction as Q
import numpy as np
import turns2 as turns
R=turns.R
BASE=turns.adapt

def local_bills(c,p,link,a,b,d,ed):
  # Every internal edge is paid by its original source. At a singleton
  # source expose at most one of its two outgoing links for cancellation.
  seam=np.minimum(link,p+c[a]+c[b])
  other=ed[a,3-d]
  rest=np.zeros_like(seam)
  ok=other>=0
  rest[ok]=seam[other[ok]]
  bill=np.zeros_like(c)
  np.add.at(bill,a,seam)
  sites=c+bill
  np.minimum.at(sites,a,p+c[b]+rest)
  pairs=p+rest+bill[b]
  assert min(sites.min(initial=0),pairs.min(initial=0),seam.min(initial=0))>=0
  return sites,pairs,seam

def adapt(code,enabled=True):
  if not enabled:return BASE(code,False)
  code=BASE(code,True)
  lo=code.index('def fin_price(')
  hi=code.index('def fin_dag(',lo)
  s=code[lo:hi]
  # Only replace the floating end-cap charges. Keep the finite integer census intact.
  old="""      bill=np.zeros(N)
      np.add.at(bill,a,seam)
      marked[:N]+=bill
      marked[N:N+E]+=bill[a]+bill[b]-seam"""
  new="""      marked[:N],marked[N:N+E],seam=local_bills(marked[:N],marked[N:N+E],seam,a,b,d,ed)"""
  assert s.count(old)==1
  out=code[:lo]+s.replace(old,new)+inspect.getsource(local_bills)+code[hi:]
  tail=code.index("def fin_mark(")
  assert out.endswith(code[tail:])
  return out

def checks():
  c=np.array([10.,2.,2.,1.]);p=np.array([5.,6.,3.]);L=np.array([4.,4.,7.])
  ed=np.full((4,4),-1,np.int32);a=np.array([0,0,1]);b=np.array([1,2,3])
  d=np.array([0,1,1]);ed[a,d+2]=ed[b,d]=np.arange(3)
  sites,pairs,seam=local_bills(c,p,L,a,b,d,ed)
  # Clip the last seam to 3+2+1. The source has two different exits.
  assert seam.tolist()==[4,4,6]
  assert sites.tolist()==[11,4,2,1]
  assert pairs.tolist()==[15,10,3]
  empty=np.array([],int)
  u,v,w=local_bills(c,p[:0],L[:0],empty,empty,empty,ed)
  assert np.array_equal(c,u) and not len(v) and not len(w)
  assert (p[0]+L[1])<sites[0]  # an invalid cancellation misses the target site
  print("PASS source cancellation, both exits, shared pair link, clipping and empty word links")

def build(a):
  sys.path.insert(0,str(R/'aggregate'))
  import half
  a.coarse=False
  a.end=12;a.join=11
  h=half.build(a)
  assert Path(h.__file__).resolve()==R/a.case/'shortside.py'
  out=adapt(h.code)
  if a.case=='g20':
    assert h.G==Q(3389,5000) and h.BETA==Q(500,499)
  elif a.case=='j15':
    assert h.G==Q(339,500) and h.BETA==Q(400,399)
  else:raise ValueError(a.case)
  print("end price",a.case,hashlib.sha256(out.encode()).hexdigest(),a.axis,turns.sha(Path(__file__)),turns.sha(Path(turns.__file__)))
  h.code=out
  return h

if __name__=='__main__':
  assert __debug__
  p=argparse.ArgumentParser()
  p.add_argument('case',choices=('g20','j15'))
  p.add_argument('axis',type=int,choices=(0,1))
  p.add_argument('table')
  p.add_argument('special')
  p.add_argument('--spans',nargs='+',default=['5','6','7','8','9','10','12','15'])
  p.add_argument('--save',type=Path,required=True)
  a=p.parse_args()
  assert not a.save.exists()
  turns.tests()
  checks()
  h=build(a)
  meta=h.read(a.special)
  assert Q(meta['g'])==h.G and meta['native'] is False
  assert meta["coeff"]==turns.sha(R/'ordinary'/('d20' if a.case=='g20' else 'd15')/a.case/'coeff.npz')
  assert meta['state']==h.read(R/'allow'/('first-'+a.case)/'allowance.json')['state_sha256']
  h.run(a)
