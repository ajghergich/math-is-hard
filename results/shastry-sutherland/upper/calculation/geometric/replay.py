"""Regenerate the inputs with the second price implementation. Reuse the old transfer kernels."""
from invoices import *
import numpy as np, resource
from itertools import product
from math import prod
print('replay',sha(Path(__file__)),'crosscheck',sha(HERE/'crosscheck.py'),'python',sys.version,'numpy',np.__version__)
unit=(HERE/'crosscheck.py').read_text()
unit=unit[:unit.index('def check_band():')]
# Do not load the original emitters.
unit=unit.replace("assert sys.argv[1:]==['X']","").replace("import sides,extend","")
exec(unit,globals())
source=R.parent/'sprint6785-20261229/candidate/run.py'
assert sha(source)=='8bc7f1c80bfcecf55df01d912b3cf7b36926af406b7e67de7a11ea925d8dcfd8'
src=source.read_text()

def band():
    faces={(4,*masks) for masks in product(*[[m0 for m0 in singles if m0&z==z] for z in (12,9,3,6)]) if 9<=sum(len(bits(x)) for x in masks)<=11}
    z=prices(2,faces)
    flip=lambda m:sum(1<<(i^2 if i%2 else i) for i in bits(m))
    Q=2**18
    def one(x):return ceil(Q*max(z[1,x],z[1,flip(x)]))/Q
    def two(x,y):return ceil(Q*max(z[2,x,y,0],z[2,flip(x),flip(y),0]))/Q
    scalar=up(max(z[-1,x] for x in singles if (-1,x) in z),10**8)
    assert scalar==F('0.11835664') and F(one(10))-scalar>F('.07')
    discounts={(0,6,3):0}
    for key in faces:
        _,x,y,v,u=key
        value=z[key]/(F(two(x,y))*F(two(u,v)))
        for i,j,r0,s0 in [(x,y,u,v),(flip(u),flip(v),flip(x),flip(y))]:
            tag=len(bits(i))+len(bits(j))-4,r0,s0
            if tag[0]<=2:
                discounts[tag]=max(discounts.get(tag,0),ceil(value*100000)/100000)
    assert len(discounts)==31 and max(discounts.values())<1
    print('band scalar',scalar,'one(10)',one(10),'tag maximum',max(discounts.values()))
    cut=src.index('def bands(')
    code=src[cut:src.index('  schedule=',cut)]+'''  schedule=[46]*7+[42,38,32,28,24]
  w=22
  positions=(0,14)
  cls=lambda i,j:i.bit_count()+j.bit_count()-4
'''+src[src.index('  def horizontal(exclude):',cut):src.index("  assert 0<total<54.e-9",cut)]+'''  assert 0<total and F(total)<F(8533,2500000000000)
  return total
'''
    assert code.count('.748')==3 and code.count('.102')==2
    code=code.replace('.748','.64754').replace('/.252','/(1-.64754)').replace('.102','float(scalar)')
    env=dict(scalar=scalar,one=one,two=two,factors=discounts,si=singles,note=print)
    exec(code,env)
    x=env['bands'](None)
    print('PASS band independent inputs, fixed rho and weighted ceiling',F(x),F(8533,2500000000000))
def grid(v,n):
    a,b=0,GRID
    while b>a+1:
        mid=(a+b)//2
        if F(mid,GRID)**n>=v:b=mid
        else:a=mid
    assert F(a,GRID)**n<v<=F(b,GRID)**n
    return b
def price_table(keys):
    blocks=forced(keys)
    Z=[prices(t,blocks) for t in (0,1)]
    W=[GRID]+15*[0]
    for i in singles:W[i]=grid(Z[0][1,i]*Z[1][1,i]*T**2,2)
    E=[[[GRID]*16 for _ in range(16)] for dr in range(2)]
    for e in pairs:
        i,j,dr=e
        q=F(1)
        for t in (0,1):
            if multi(t,e):
                q*=min(1,Z[t][2,*e]/Z[t][1,i]/Z[t][1,j])**multi(t,e)
        E[dr][i][j]=grid(q,8)
    rates={}
    for body,(key,edges) in sorted(blocks.items(),key=lambda u:u[0]):
        quote=prod(F(W[i],GRID) for i in body[1:])*prod(F(E[d0][i][j],GRID) for i,j,d0 in edges)
        for j,d0 in ports[body]:
            m0=body[j+1]
            quote*=F(min((E[d0%2][m0][n0] if d0>=2 else E[d0][n0][m0]) for n0 in singles if d0^2 in bits(n0)),GRID)
        if len(key)==3:quote*=prod(F(rates.get(q,GRID),GRID) for q in (key[:2],key[1:]))
        demand=Z[0][body]*Z[1][body]*T**(2*body[0])/quote**2
        rates[key]=max(rates.get(key,0),grid(demand,2))
    blob=json.dumps([W,*E,[[list(key),v] for key,v in sorted(rates.items())]],separators=(',',':')).encode()
    digest=hashlib.sha256(blob).hexdigest()
    assert digest=='e99a25bb3f22a631e4696c46d16e4309a11bd841948e7ba61cd93972dffbafb0'
    print('independent price checksum',digest)
    return W,*E,rates
def wide_replay():
    env={}
    exec(src[:src.index('price,suffix=transition()')],env)
    exec(src[src.index('def frontier('):src.index('fields=guard(')],env)
    W,H,V,rates=price_table(set(env['rates']))
    env.update(W=W,H=H,V=V,rates=rates)
    env['price'],env['suffix']=env['transition']()
    def run(w,mode,levels,budget=0):
        op=env['frontier'](w,mode,*levels)
        result=env['sweepers'](op,mode,params=(7550,9300),budget=budget)
        assert resource.getrusage(resource.RUSAGE_SELF).ru_maxrss<1650000000
        print('replayed',mode,w,levels,budget,result)
        return result
    fields=run(7,'m',(6,4,4))
    t={}
    for w,levels,budget in [(6,(7,7,7),328319880508362),(7,(7,5,5),167127339315708)]:
        t[w]=run(w,'t',levels,budget)
        assert 0<t[w][0]<=t[w][1]<=budget
    o={w:run(w,'a',levels) for w,levels in [(6,(7,7,7)),(8,(4,4,4)),(9,(4,4,3)),(10,(3,3,2)),(11,(3,2,2))]}
    record=json.JSONDecoder().raw_decode(line(log('w1800.log'),'stage verified sweeps '))[0]
    assert record==json.loads(json.dumps(dict(fields=fields,terminals=t,openings=o)))
    vol,q=wide_bound(fields,t,o,92)
    assert vol*1800*M*C<=F('1.791381251')
    print('PASS identical wide fields, openings, terminals, rational continuation')
if __name__=='__main__':
    assert sys.argv[1] in ('band','wide')
    if sys.argv[1]=='band':band()
    else:wide_replay()
