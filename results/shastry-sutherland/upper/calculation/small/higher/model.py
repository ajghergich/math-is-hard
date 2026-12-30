"""Rebuild a pinned repaired state and its closed magnetic response exactly."""
from pathlib import Path
import hashlib, re, sys, gc
from fractions import Fraction as F
from math import comb
BASE=Path(__file__).resolve().parent
SMALL=BASE.parent
R=SMALL.parent
sys.path[:0]=[str(SMALL/'underflow'),str(R/'lead')]
import guard
from guard import chart,worker,graph,adapt,sha,emit
from chart import ALPHA
if not __debug__:raise RuntimeError('enable assertions')

SPECS={
    'a12':('portable/a12','011100','339/500','3/2500','1/200',
           'ef9f5efd6fec1add3718cd3b66ada55fafff7d2828259e944315aa739206c94e'),
    'j15':('d15/j15','0111010','339/500','1/400','2/125',
           'd6e3f1590ec8c2642584b8ce8f91a530017dbd31ac72b601969784bf7789f688'),
    'f17':('d17/f17','0111020','13559/20000','3/2500','1/200',
           '0dc614e63a087d3323dee4b5dabbf0964e4a15143f370b199b27d43da79986c5')}
PINS={'underflow/guard.py':'0f44ff648ae2926d4fba3076951a2478484b42b22ce9dc6f20811718a5927f81',
      'variants/worker.py':'2c64f7a2305235897f83adae53690c292723ff1f171916fe2e603c102ea6bdd8',
      'variants/chart.py':'08c3cfd14e2db97846df0438a667cd8ebaf5c738cc3b640769cbb954f954f663',
      **chart.PARENT}
def bind(label):
    rel,js,g,down,up,pin=SPECS[label]
    assert all(sha(SMALL/j)==tag for j,tag in PINS.items())
    root=R/'ordinary'/rel
    assert sha(root/'manifest.json')==pin
    ch,m=(chart.read(root/f) for f in ('state.json','manifest.json'))
    assert m['js']==ch['js']==js and m['g']==ch['g']==g
    assert ch['bits']==59 and F(ch['a'])==ALPHA
    assert sha(root/'input.npy')==ch['source_sha256']==m['input_sha256']
    assert sha(root/'state.json')==m['chart_sha256'] and m['state_sha256']==ch['state_sha256']
    assert sha(root/'W.npy')==m['gauge_sha256'] and sha(root/'coeff.npz')==m['coeff_sha256']
    assert min(map(F,ch['s']))>F(3,1000)
    assert sha(R/'lead/exact_state.py')=='e3b4b0c72fbbbcd1292bce0fd2022e8dc2723289ede5255a65a4685c5559729b'
    return root,ch,m

def levels(js):
    mag=[j-k for j in js for k in range(2*j+1)]
    bins=[comb(2*j,k) for j in js for k in range(2*j+1)]
    flip=[]
    phase=[]
    for j in js:
        base=len(flip)
        flip.extend(base+2*j-k for k in range(2*j+1))
        phase.extend((-1)**k for k in range(2*j+1))
    return mag,bins,flip,phase

def check_rep(Z,js):
    import numpy as np
    m,bins,flip,phase=map(np.array,levels(js))
    assert Z.dtype==np.int64 and Z.shape==(16,)+(len(m),)*4
    assert int(Z.min())>-(1<<62) and int(np.max(abs(Z)))*max(12,4+8*max(js))<1<<63
    wt=m[:,None,None,None]+m[:,None,None]-m[:,None]-m
    ph=phase[:,None,None,None]*phase[:,None,None]*phase[:,None]*phase
    for i in range(16):
        assert not Z[i,wt!=2-i.bit_count()].any(),'magnetic support'
        assert np.array_equal(Z[15-i][np.ix_(flip,flip,flip,flip)],Z[i]*(-1)**i.bit_count()*ph),'spin reversal'
    a=np.zeros_like(Z)
    t=np.arange(16)
    for bit in (1,2,4,8):
        u=t[t&bit==0]
        a[u]+=Z[u+bit]
    for j in range(4):
        x,y=(np.moveaxis(v,1+j,0) for v in (Z,a))
        i=0
        for spin in js:
            for k in range(2*spin):
                if j<2:y[i+k+1]-=(k+1)*x[i+k]
                else:y[i+k]+=(2*spin-k)*x[i+k+1]
            i+=2*spin+1
    assert not a.any(),'raising identity'

def exact_source(m):
    js=tuple(map(int,m['js']))
    mag,bins,_,_=levels(js)
    dim=len(mag)
    s=chart.code(m).split('def build(')[0]
    def edit(a,b):
        nonlocal s
        s=adapt.fix(s,a,b)
    edit('B=[1,1,2,1,1,2,1,1,2,1,1,1]',f'B={bins!r}')
    edit('m=[0,1,0,-1,1,0,-1,1,0,-1,0,0]',f'm={mag!r}')
    s=s[:s.index('def invcheck():')]+s[s.index('def floor(z)'):]
    edit("  invcheck()","  print('magnetic support, raising and spin reversal checked in model.py')")
    edit("  for (q,v),w in sites.items():\n    table[q,v[k],v[l]].append((v[i],v[j],w,hx[q,v]))",
         """  for q,v,w,hw in table0:
    table[q,v[k],v[l],m[v[i]]].append((v[i],v[j],w,hw))""")
    edit('for (q,a,b),block in table.items():','for (q,a,b,t0),block in table.items():')
    edit('      for xx,yy,v,_ in block:\n','      for xx,yy,v,_ in block:\n        assert m[y]==m[yy]\n')
    s=adapt.fix(s,'for (q,v),w in sites.items())','for q,v,w,hw in table0)',2)
    edit('w*hx[q,v]','w*hw')
    edit('  global W,s,sites,hx,E,D,u','  global W,s,table0,E,D,u')
    s=s[:s.index("  assert 'sites' not in globals()")]+"""  assert 'table0' not in globals()
  W,s=W0,s0
  HW=-4*W
  for a,b in ((0,1),(2,3),(0,2),(1,3)):
    HW+=2*W[[swap(q,a,b) for q in p]]
  table0=[(q,tuple(v),int(W[(q,*v)]),int(HW[(q,*v)]))
          for q,*v in zip(*(v.tolist() for v in np.nonzero((W!=0)|(HW!=0))))]
  del HW
"""+s[s.index('  E=[s[i//12]'):]
    edit('max(D)<2**16','max(D)<2**24')
    edit('assert max(map(abs,sites.values()))<1<<62','assert len(table0)>0')
    edit("max(bound)<Q('7.1')","max(bound)<Q(12)")
    edit('assert len(zero)==54 and len(s)==12 and min(s)>Q(7,1000)',
         f'assert len(zero)=={sum(mag.count(x) for x in mag)} and len(s)==12 and min(s)>Q(3,1000)')
    edit('assert len(sites)>0 and sum(x*x for x in s)==1','assert sum(x*x for x in s)==1')
    edit('  moved.cache_clear()','  moved.cache_clear()\n  del table0')
    s=re.sub(r'\b12\b',str(dim),s)
    s=s.replace('max(bound)<Q('+str(dim)+')','max(bound)<Q(12)')
    s=s.replace('%13==0','%'+str(dim+1)+'==0')
    s=s.replace('range(144)','range('+str(dim*dim)+')')
    compile(s,'<higher-exact>','exec')
    return s

def prepare(label):
    root,ch,m=bind(label)
    import exact_state as es
    assert sha(es.SRC/'SHA256SUMS')=='671d4ee164a8329eadb7619f29e602b35a984ed3e481ea8fee966050e92c3cf9'
    es.check_inputs()
    js=tuple(map(int,m['js']))
    Z,s,norm,h0,_,source=es.raw(root/'input.npy',js,ch)
    check_rep(Z,js)
    sid=es.log_context.state_id(Z,s,ALPHA)
    assert source==m['input_sha256'] and sid==m['state_sha256'] and es.T.BITS==59
    assert F(ch['norm'])==norm and F(ch['H0'])==h0 and F(ch['tau'])==1-ALPHA*norm
    margins,(d,r),_,_=es.gram(Z,js,norm,ALPHA,s,False)
    assert min(margins)>0
    emit('input',state=sid,source=source,g=m['g'],spin=m['js'])
    env={}
    exec(compile(exact_source(m),'<higher-exact>','exec'),env)
    g=F(m['g'])
    assert env['g']==g and env['A']==ALPHA and env['c']==ALPHA/2**118
    tau,h,links=env['bind'](Z,s)
    assert tau==1-ALPHA*norm and h==g*ALPHA*h0 and links[2]+links[3]==d+g*r
    assert F(ch['tree_plus_three_halves'])==h+d+g*r+F(3,2)
    emit('state',state=sid,source=source,g=m['g'],spin=m['js'],tree=str(h+d+g*r),repair=str(tau))
    gc.collect()
    return env
