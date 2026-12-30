"""Read the higher-dimensional bills and both choices of theta calculation.
No imports from the search, pricing or aggregation programs.
"""
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
from math import prod
import argparse,json
R=Path(__file__).resolve().parents[1]
def data(p):
    def unique(seq):
        d=dict(seq)
        assert len(d)==len(seq)
        return d
    return json.loads(p.read_bytes(),object_pairs_hook=unique)
def sha(p):return sha256(p.read_bytes()).hexdigest()
def one(xs):
    v,=xs
    return v
def peak(r):
    n=1
    while (n+1)*r>n:n+=1
    assert n<3000
    return n*r**n
def wide(path,table_hash,t,b,k):
    s=path.read_text().splitlines()
    assert s[-2]=='exit 0' and (table_hash+' tilt '+str(t)+' inflation 1 ') in one(x for x in s if x.startswith('stage table '))
    line=one(x for x in s if x.startswith('stage verified sweeps '))
    v=json.JSONDecoder().raw_decode(line[line.index('{'):])[0]
    den=2**58
    def decode(seq):return tuple(F(x,den) for x in seq)
    a,u,v1,w,x,y,z=decode(v['fields'])
    q=max((v1+w)/(1-u),(y+z)/(1-x))
    assert 0<a<1 and 0<q<1 and u<1 and x<1
    op={int(n):decode(cost) for n,cost in v['openings'].items()}
    end={int(n):decode(cost) for n,cost in v['terminals'].items()}
    stride=int(one(s.split()[2] for s in s if s.startswith('stage arcs ') and s.split()[3]=='m'))
    assert 0<min(end)<=max(end)<=stride and min(op)>0
    # No truncation or rounding of the two continuation vectors.
    p=end.copy()
    for n in range(1,149):
        if n in p:
            c,d=p[n]
            i,j=v1*c+w*d,y*c+z*d
            h=max(i/(1-u),j/(1-x))
            p[n+stride]=i+u*h,j+x*h
            assert n+stride not in end and max(p[n+stride])==h<=q*max(c,d)
    total=F(0)
    for n in range(23,149):
        terms=[(c,d,*p[n-m]) for m,(c,d) in op.items() if n-m in p]
        assert terms
        total+=min(c*A+d*B for c,d,A,B in terms)
        if n+stride>148:total+=q/(1-q)*min((c+d)*max(A,B) for c,d,A,B in terms)
    wgt=total*peak(b/t)*10**6
    print('infinite continuation contraction and energy',float(q),float(wgt*k))
    return wgt/b,wgt*k
def audit(path,enhanced):
    bill=data(path)
    U=10**6
    inputs=list(bill['inputs'].keys())
    def take(suffix):return R/one(x for x in inputs if x.endswith(suffix))
    assert all(sha(R/p)==v for p,v in bill['inputs'].items())
    base=take('allowance.json')
    c=data(base)
    rk=take('compact8.json') if any(x.endswith('compact8.json') for x in inputs) else take('compact6.json')
    d=data(rk)
    if rk.name=='compact8.json':
        archive=data(base.parent/'rank2/compact6.json')
        assert archive==data(rk.parent/'inherited.json')
        assert set(archive['components'])==set(d['components'])
        for k,x in d['components'].items():
            y=archive['components'][k]
            if k=='theta8':
                assert all(0<F(x[j])<=F(y[j]) for j in ['ordinary','marked'])
            else:assert x==y
        assert all(archive[j]==d[j] for j in ['state_sha256','g','b','boundary'])
        print('theta eight consistent with ten unchanged charges')
    rows=take('minimum-fit.json')
    meta=take('minimum-meta.json')
    m=data(meta)
    g=F(bill['g']);b=F(bill['b']);L=bill['L']
    assert c['state_sha256']==m['state']==d['state_sha256']==bill['state']
    assert F(m['g'])==F(c['g'])==F(d['g'])==g
    assert c['source_sha256']==sha(base.parent/'input.npy')
    assert b==1/(1-F(c['q_down']))==F(d['b']) and L==10**12
    assert len(d['components'])==11 and len(data(rows))==1683 and m['native'] is False
    assert sha(take('coeff.npz'))==m['coeff']
    amounts={k:sum(F(z[k]) for z in d['components'].values()) for k in ('ordinary','marked')}
    start=[(F(c[x]['rational'])-amounts[y])*U for x,y in zip(['positive_rooted','negative_rooted','energy_per_cell'],['ordinary','ordinary','marked'])]
    assert start==list(map(F,bill['start']))
    ch={k:tuple(map(F,v)) for k,v in bill['charges'].items()}
    def find(pref):
        return data(R/one(x for x in inputs if Path(x).name.startswith(pref) and x.endswith('.json')))
    f=find('fin');s=find('both' if any(k.endswith('/both.json') for k in inputs) else 'short');band=find('band');row=find('row');mark=find('mark')
    assert all(z['data_sha']==sha(rows) and F(z['b'])==b for z in [f,s,band])
    assert all(z['special_sha']==sha(meta) for z in [s,band])
    assert (F(s['g']),F(f['g']))==(g,g)
    assert len(f['small'])==513
    many=[(n,x,y) for w,part in f['parts'].items() for n,(count,x,y) in enumerate(part,12)]
    assert [sum(part[i][0] for part in f['parts'].values()) for i in range(6)]==[1927,6616,28942,100716,406185,1441676]
    direct=[x for x in inputs if x.startswith('small/')]
    here=data(R/one(direct)) if direct else {}
    assert all(0<=int(i)<513 and str(int(i))==i for i in here)
    def gross(terms,sub):
        z=[F(0),F(0)]
        for i,(n,a,e) in enumerate(terms):
            q=n*a*b**(n-1)/2**66,e*b**n/2**66
            if sub and str(i) in here:q=tuple(map(min,q,map(F,here[str(i)])))
            z=[x+y for x,y in zip(z,q)]
        return tuple(v*U for v in z)
    assert gross(f['small'],True)==ch['8..11']
    assert gross(many,False)==ch['12..17']
    if 'verification' in s:
        assert all(sha(R/k)==d for k,d in s['verification'].items())
        ss=[data(R/k) for k in s['verification'] if k.endswith('.json')]
        assert len(ss)==3 and all(q['b']==s['b'] and q['g']==s['g'] and q['data_sha']==s['data_sha'] and q['special_sha']==s['special_sha'] for q in ss)
        assert all(len(r['items'])==25 for r in ss)
        for item,*others in zip(s['items'],*[x['items'] for x in ss]):
            assert all(l[:2]==item[:2] for l in others)
            for i in (2,3):
                o,u,v=[F(l[i]) for l in others]
                assert F(item[i])==min(o,u+v)
    assert len({r[0] for r in s['items']})==len(s['items'])==25
    assert tuple(sum(F(v[k]) for v in s['items']) for k in [2,3])==ch['narrow']
    assert F(band['raw'])*peak(b/F(band['tilt']))==F(band['charge'])
    assert ch['band16..22']==tuple(F(band['charge'])*U*z for z in (1/b,F(row['cap'])))
    w0=wide(one(R/p for p in inputs if p.endswith('.log')),sha(rows),F(mark['tilt']),b,F(mark['cap']))
    for x,y in zip(w0,ch['width23+']):assert x<=y<x+F(1,10**7)
    assert ch['boundary plus reserve']==(0,(F(c['boundary_coefficient']['rational'])+1)*U/L)
    rx,ry=[sum(v[k] for v in ch.values()) for k in (0,1)]
    rem=[start[0]-rx,start[1]-rx,start[2]-ry]
    assert rem==list(map(F,bill['remaining'])) and min(rem[:2])>0
    print('unrefined',len(here),'direct',*[float(x) for x in rem])
    if rem[2]>0:
        assert (1+rem[2]/(2*U))*F(bill['endpoint'])>g>=F(bill['endpoint'])
        print('gross endpoint',F(bill['endpoint']),float(F(bill['endpoint'])))
    else:
        assert 'endpoint' not in bill
        print('requires tighter interior estimates')
    if not enhanced:return
    extra=data(enhanced)
    assert extra['comparison']==sha(path)
    p,neg=F(extra['p']),F(extra['m'])
    for u,v in [(p,F(c['q_up'])-rem[0]/U),(neg,F(c['q_down'])-rem[1]/U)]:assert v<=u<v+F(1,10**9)
    def events(n):
        return [json.loads(x) for x in (base.parent/n).read_text().splitlines() if x.startswith('{')]
    square=one(z for z in events('local.log') if z['stage']=='validated projected square')
    cycle=one(z for z in events('cycles-explicit16.log') if z.get('perimeter')==4)
    val,der=F(square['ordinary'][0]),F(square['derivative'][1])
    assert F(cycle['rooted_positive_upper'])>=4*b**3*val>0 and der<0
    h=lambda k:1-neg+k*val/(1+p)**3
    H=lambda k:1+p-(4-k)*val*b**3
    num=der/(H(1)*H(2)**2*H(4))
    gain=U*(F(cycle['energy_upper'])-num)
    assert gain==F(extra['square_gain'])>0
    room=rem[2]+gain-F(U,L)
    for name,n,k in [('8..11',8,7),('12..17',12,8),('narrow',18,10),('band16..22',34,33),('width23+',41,40)]:
        after=ch[name][1]*(1/(h(1)*b))**n*(h(3)/h(4))**k
        assert 0<after<ch[name][1]
        room+=ch[name][1]-after
    assert F(extra['remaining'])==room
    t=F(extra['endpoint'])
    def bound(t):return (t/g)*(F(-3,8)-room/(4*U))+(1-t/g)/8
    assert bound(t)<F(-3,8)<=bound(t-F(1,U)) and t<=g
    assert F(extra['spin_slack'])==U*(F(-3,8)-bound(t))
    print('room per cell',float(room),'endpoint',t,float(t),'slack per spin',float((F(-3,8)-bound(t))*U))
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('bill',type=Path)
    parser.add_argument('enhanced',type=Path,nargs='?')
    opt=parser.parse_args()
    assert __debug__
    audit(opt.bill,opt.enhanced)

