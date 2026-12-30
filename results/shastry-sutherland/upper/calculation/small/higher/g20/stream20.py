"""Stream the charged direct recurrence with bounded tensor caches."""
from pathlib import Path
from fractions import Fraction as F
import sys,inspect,gc
HERE=Path(__file__).resolve().parent
PARENT=HERE.parent
sys.path.insert(0,str(PARENT))
import run,model,kernel,boost
from model import R,SMALL,chart,sha,adapt,graph,emit,worker,ALPHA
from run import digest
PINS={'blocks.py':'e60f8298951ec91726235c3f641710b285305b04a51cc385e334abc99fafb309',
      'kernel.py':'7337efe442d72bd1b2297063aa0c2730cc3f6f7a9619195844e1e062a5537f08',
      'model.py':'56daeb5a3ab4249a8d4a8f2961f63035f6cb7df012dfaf4156d79c5123a8ff9e',
      'run.py':'460fc3e2d1ae3f4c8c449eaa93ecdab259509f166ae8ee1205070c6d4ca7a1f5',
      'boost.py':'153644ca7810ca604e657341b88ab614dc42053b9805831a2a3bd4f09f3c7a33'}
G20='e557128a2d258e5954b8eb6843a72dd862df1aa20f910a7ee04f8cc019212fbc'
SPECS={**model.SPECS,'g20':('d20/g20','01110210','3389/5000','1/500','3/250',None)}
LIMIT=dict(kernel.LIMIT,rows=33221,columns=117)
STAT={}
def record(key,x):
    x=float(x)
    assert 0<=x<LIMIT[key],(key,x)
    t,n=STAT.get(key,(0.,0))
    STAT[key]=(max(t,x),n+1)
def validate_stats(s,nq):
    vals=dict(vars(kernel),CEILINGS=LIMIT,LIMIT=LIMIT)
    exec(inspect.getsource(kernel.check_stat),vals)
    vals['check_stat'](s,nq)

def bind(label):
    assert all(sha(PARENT/k)==v for k,v in PINS.items())
    assert all(sha(SMALL/k)==v for k,v in model.PINS.items())
    if label!='g20':return model.bind(label)
    rel,js,g,down,up,_=SPECS[label]
    root=R/'ordinary'/rel
    ch,m=(chart.read(root/f) for f in ('state.json','manifest.json'))
    assert m['js']==ch.get('js',js)==js and m['g']==ch['g']==g
    assert ch.get('bits',59)==59 and F(ch['a'])==ALPHA
    assert sha(root/'input.npy')==ch['source_sha256']==m['input_sha256']==G20
    assert sha(root/'state.json')==m['chart_sha256'] and m['state_sha256']==ch['state_sha256']
    assert sha(root/'W.npy')==m['gauge_sha256'] and sha(root/'coeff.npz')==m['coeff_sha256']
    assert len(ch['s'])==20 and min(map(F,ch['s']))>F(1,10**5)
    assert sha(R/'lead/exact_state.py')=='e3b4b0c72fbbbcd1292bce0fd2022e8dc2723289ede5255a65a4685c5559729b'
    return root,ch,m

def exact(m):
    s=model.exact_source(m)
    s=adapt.fix(s,'max(D)<2**24','max(D)<2**40')
    s=adapt.fix(s,'min(s)>Q(3,1000)','min(s)>Q(1,10**5)')
    s=adapt.fix(s,'max(bound)<Q(12)','max(bound)<Q(24)')
    s=adapt.fix(s,'  k,l=sorted(set(d)-{i,j})','''  if i>j:return {(b,a):v for (a,b),v in moved(j,i).items()}
  k,l=sorted(set(d)-{i,j})''')
    compile(s,'<streamed-exact>','exec')
    return s

def prepare(label):
    root,ch,m=bind(label)
    import exact_state as es
    assert sha(es.SRC/'SHA256SUMS')=='671d4ee164a8329eadb7619f29e602b35a984ed3e481ea8fee966050e92c3cf9'
    es.check_inputs()
    js=tuple(map(int,m['js']))
    Z,s,norm,h0,_,source=es.raw(root/'input.npy',js,ch)
    model.check_rep(Z,js)
    sid=es.log_context.state_id(Z,s,ALPHA)
    assert source==m['input_sha256'] and sid==m['state_sha256'] and es.T.BITS==59
    g=F(m['g'])
    assert 'H0' in ch or 'onsite_exact' in ch
    for key,x in [('norm',norm),('H0',h0),('tau',1-ALPHA*norm),('onsite_exact',g*ALPHA*h0)]:
        if key in ch:assert F(ch[key])==x
    margins,(d,r),_,_=es.gram(Z,js,norm,ALPHA,s,False)
    assert min(margins)>0
    emit('input',state=sid,source=source,g=m['g'],spin=m['js'])
    env={}
    exec(compile(exact(m),'<streamed-exact>','exec'),env)
    assert env['g']==g and env['A']==ALPHA and env['c']==ALPHA/2**118
    tau,h,links=env['bind'](Z,s)
    assert tau==1-ALPHA*norm and h==g*ALPHA*h0 and links[2]+links[3]==d+g*r
    if 'tree_plus_three_halves' in ch:assert F(ch['tree_plus_three_halves'])==h+d+g*r+F(3,2)
    emit('state',state=sid,source=source,g=m['g'],spin=m['js'],tree=str(h+d+g*r),repair=str(tau))
    gc.collect()
    return env

class Thin:
    """Store all pairs and the most recent ordinary triple."""
    def __init__(self,dev):
        self.dev=dev
        self.pairs={m:dev.local(m) for m in range(15) if m.bit_count()==2}
        self.tag=None
        self.one=None
    def __iter__(self):return iter(m for m in range(15) if m.bit_count()>=2)
    def get(self,m):return self.pairs.get(m)
    def __getitem__(self,m):
        if m in self.pairs:return self.pairs[m]
        assert m.bit_count()==3
        if m!=self.tag:
            self.one=None
            self.one=self.dev.local(m)
            self.tag=m
        return self.one

def local_source():
    s=(PARENT/'blocks.py').read_text()
    s=adapt.fix(s,'<=83','<=116')
    s=adapt.fix(s,'<=17011','<=33220')
    s=adapt.fix(s,'@lru_cache(8)','@lru_cache(4)')
    s=adapt.fix(s,'    @lru_cache(4)\n    def leaf','    @lru_cache(1)\n    def leaf')
    s=adapt.fix(s,'        self.T={mask:self.local(mask) for mask in range(15) if mask.bit_count()>=2}\n        assert all(size(x)<5 for x in self.T.values())',
             '''        self.T=Thin(self)
        self.sizes={m:size(self.T[m]) for m in self.T}
        assert max(self.sizes.values())<5''')
    s=adapt.fix(s,'sum(size(t)**2 for t in self.T.values())','sum(v**2 for v in self.sizes.values())')
    s=adapt.fix(s,'max(size(self.T[15^(1<<j)]) for j in range(4))','max(self.sizes[15^(1<<j)] for j in range(4))')
    s=adapt.fix(s,'    def local(self,mask,z=None,k=None):\n','    def local(self,mask,z=None,k=None):\n        memory()\n')
    compile(s,'<streamed-blocks>','exec')
    return s

def split(A,B):
    assert A.keys()==B.keys()
    chunks=[{},{}]
    for q,U in A.items():
        n=next(iter(U.values())).shape[-1]
        assert 1<=n<=24 and all(t.shape[-1]==n for t in (*U.values(),*B[q].values()))
        for j in range(0,n,8):
            for C,Z in zip(chunks,(U,B[q]),strict=True):
                C[q,j]={k:v[...,j:j+8] for k,v in Z.items()}
    return tuple(chunks)

def source(m):
    s=boost.source(m)
    s=adapt.fix(s,'from kernel import test as guard_test,memory','from kernel import memory')
    s=adapt.fix(s,'      from boost import split\n','')
    for n,num,new,spaces in [('dual',4,1,4),('side',2,1,6),('half0',8,4,6),('factors',4,2,2)]:
        t='\n'+' '*spaces+'def '+n+'('
        s=adapt.fix(s,'@lru_cache('+str(num)+')'+t,'@lru_cache('+str(new)+')'+t)
    s=adapt.fix(s,'80*2**20','36*2**20')
    compile(s,'<streamed-kernel>','exec')
    return s

def meta(label):
    root,ch,m=bind(label)
    return dict(label=label,frozen=m,manifest=sha(root/'manifest.json'),
        program={'run20.py':sha(HERE/'run20.py'),'stream20.py':sha(HERE/'stream20.py')},
        parents=PINS,exact=digest(exact(m)),blocks=digest(local_source()),kernel=digest(source(m)),keys=graph.KEYID)

def build(label,ranks):
    _,ch,m=bind(label)
    e={'memory':kernel.memory,'Thin':Thin}
    exec(compile(local_source(),'<streamed-blocks>','exec'),e)
    dev=e['Blocks'](prepare(label),tuple(map(int,m['js'])))
    env={'guard_test':record,'split':split}
    exec(compile(source(m),'<streamed-kernel>','exec'),env)
    return env['build'](dev,ranks)
