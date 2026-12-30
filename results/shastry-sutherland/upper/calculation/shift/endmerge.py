"""Join all 25 disjoint short-side classes by exact addition of both axes."""
from pathlib import Path
from fractions import Fraction as Q
import hashlib,json,argparse
R=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):return json.loads(Path(p).read_text())
CASES={'g20':('3389/5000','500/499','d20'),'j15':('339/500','400/399','d15')}
def labels():
  need={f'width{w}-{n}':n for w in (6,5) for n in range(18,25)}
  need.update({f'width{w}-tail':25 for w in (6,5)})
  for a,w,k,stop in [(13,15,8,0),(11,12,9,0),(10,10,9,0)]+[(j,j,k,s) for j in (9,8,7) for k,s in ((9,22),(11,0))]:
    need[f'width{a}-{w}-end{k}-stop{stop}']=max(18,2*k,2*a+2)
  assert len(need)==25
  return need
def checked(z,identity):
  assert all(z[k]==v for k,v in identity.items())
  e=labels()
  out={}
  for k,n,a,d in z['items']:
    assert k in e and type(n)==int and n==e.pop(k)
    x,y=Q(a),Q(d)
    assert min(x,y)>0
    out[k]=(n,x,y)
  assert not e and len(out)==25
  return out
def combine(axis0,axis1,identity,verbose=False):
  left=checked(axis0,identity)
  right=checked(axis1,identity)
  items=[]
  for k,(n,a,d) in left.items():
    m,c,f=right[k]
    assert m==n
    items.append([k,n,str(a+c),str(d+f)])
    if verbose:print("class",k,n,"ordinary, marked",float(a+c),float(d+f))
  z=dict(identity,items=items)
  checked(z,identity)
  return z
def from_log(log,identity):
  table=[]
  for line in log:
    if not line.startswith('charge '):continue
    q=line.split()
    assert q[2:4]==['n','>='] and q[5:9]==['root,','mark','in','millionths']
    assert q[11]=='elapsed' and q[13]=='peak'
    n=int(q[4])
    x,y=Q(q[9]),Q(q[10])
    scale=10**7 if q[1].startswith(('width5-','width6-')) else 10**5
    assert all((k*scale).denominator==1 for k in (x,y))
    table.append([q[1],n,str(x),str(y)])
  z=dict(identity,items=table)
  checked(z,identity)
  return z
def independent(logs,identity):
  # Read the displayed rounded charges again, independently of their JSON files.
  # These are the same two runs, not a second analytic bound.
  orders=[from_log(t,identity)['items'] for t in logs]
  assert len(orders)==2
  rows=[]
  for s,t in zip(*orders):
    assert s[:2]==t[:2]
    rows.append(s[:2]+[str(Q(s[k])+Q(t[k])) for k in (2,3)])
  both=dict(identity,items=rows,interpretation='Independent addition from the same two rounded charge logs')
  checked(both,identity)
  return both

def test():
  from copy import deepcopy
  a,b,old,reference=[read(R/'j15'/(x+'.json')) for x in ('half0','half1','short1','both')]
  identity={k:old[k] for k in ('data_sha','special_sha','g','b','K')}
  t=combine(a,b,identity)
  logs=[(R/'j15'/('half'+str(k)+'.log')).read_text().splitlines() for k in (0,1)]
  g=independent(logs,identity)
  assert g['items']==t['items']
  try:independent([[l for l in logs[0] if not l.startswith('charge width5-18 ')],logs[1]],identity)
  except AssertionError:pass
  else:raise ValueError('accepted missing log row')
  print('PASS independent log sum equals the original rational J15 axis sum. Missing log row rejected.')
  x,y,z=[checked(h,identity) for h in (old,t,reference)]
  for k,(_,u,v) in z.items():
    assert u==min(x[k][1],y[k][1]) and v==min(x[k][2],y[k][2])
  def reject(r):
    try:combine(a,r,identity)
    except AssertionError:return
    raise ValueError('accepted broken axis')
  r=deepcopy(b);r['items'][0]=r['items'][1];reject(r)
  r=deepcopy(b);r['items'].pop();reject(r)
  r=deepcopy(b);r['items'][0][1]+=1;reject(r)
  r=deepcopy(b);r['items'][0][3]='-1';reject(r)
  r=deepcopy(b);r['b']='500/499';reject(r)
  print('PASS all 25 J15 classes reproduce half.py with the same optional minimum')
  print('PASS rejected repeated, missing, wrong floor, negative and misbound axes')
def one(log,prefix):
  q,=[line[len(prefix):] for line in log if line.startswith(prefix)]
  return q
def run(o):
  g,b,d=CASES[o.case]
  info=read(o.special)
  assert info['native'] is False and Q(info['g'])==Q(g)
  coeff=R/'ordinary'/d/o.case/'coeff.npz'
  allowance=R/'allow'/('first-'+o.case)/'allowance.json'
  assert info['coeff']==sha(coeff)
  assert info['state']==read(allowance)['state_sha256']
  identity=dict(g=g,b=b,K=12,data_sha=sha(o.table),special_sha=sha(o.special))
  root=Path(__file__).resolve().parent
  files=[o.table,o.special,coeff,allowance,root/'endprice.py',root/'turns2.py',
         root/'endmerge.py',R/'aggregate/half.py',R/o.case/'shortside.py',
         R/o.case/'census.py',R/o.case/'wide.py']
  records=[];logs=[]
  for ix,p in enumerate((o.h0,o.h1)):
    logpath=p.with_suffix('.log')
    log=logpath.read_text().splitlines()
    assert log[-2]=='exit 0'
    h,s,c=one(log,'source change ').split()
    assert (s,c)==(str(ix),'False')
    k,x,y,e,t=one(log,'end price ').split()
    assert k==o.case and y==str(ix) and e==sha(root/'endprice.py') and t==sha(root/'turns2.py')
    assert 'PASS source cancellation, both exits, shared pair link, clipping and empty word links' in log
    sign=one(log,'replaced constants ').split(' source ')[1].split()[0]
    for mark in ('table ','saved '):
      values=one(log,mark).split(' elapsed ')[0].split()
      assert values[-1]==(identity['special_sha'] if mark=='table ' else sha(p))
      if mark=='table ':assert values[-2]==identity['data_sha']
    assert all(len(s)==64 for s in (h,x,sign))
    if ix==0:keys=(h,x,sign)
    else:assert keys==(h,x,sign)
    files.extend([p,logpath])
    one_axis=read(p)
    assert one_axis['items']==from_log(log,identity)['items']
    logs.append(log)
    records.append(one_axis)
  z=combine(*records,identity,True)
  ref=independent(logs,identity)
  assert ref['items']==z['items']
  z['input_hashes']={str(Path(f).resolve().relative_to(R)):sha(f) for f in files}
  z['sources']=dict(half=keys[0],end=keys[1],generated=keys[2])
  print("new totals",*[float(sum(Q(q[k]) for q in z['items'])) for k in (2,3)])
  if o.save:
    assert o.save.name=='both.json'
    o.save.parent.mkdir(exist_ok=True)
    receipt=o.save.with_name('logged-sum.json')
    assert not o.save.exists() and not receipt.exists()
    with receipt.open('x') as f:json.dump(ref,f,indent=2);f.write('\n')
    assert read(receipt)==ref
    bundle=(receipt,o.h0,o.h1,o.h0.with_suffix('.log'),o.h1.with_suffix('.log'))
    z['verification']={str(f.resolve().relative_to(R)):sha(f) for f in bundle}
    print('independent addition from same two logs',receipt,sha(receipt))
    with o.save.open('x') as out:json.dump(z,out,indent=2);out.write('\n')
    assert read(o.save)==z
    print('saved',o.save,sha(o.save))
if __name__=='__main__':
  assert __debug__
  p=argparse.ArgumentParser()
  p.add_argument('case',choices=CASES)
  for key in ('table','special','h0','h1'):p.add_argument(key,type=Path)
  p.add_argument('--save',type=Path)
  run(p.parse_args())
