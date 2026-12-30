"""Check a private K12 cost ledger. Reuse the component enclosures, not LTS code."""
from subtotal import *
import sys,re
from copy import deepcopy
H=R/'methods'/'highrank'
EPS=Q(1,10**9)
D=1<<58
T=1<<160
DIG='a6f93c204c3e6feb4c5888fb3d7428f0e13e89485fa9f04678a936230aef9bfc'
FIX='8bc7f1c80bfcecf55df01d912b3cf7b36926af406b7e67de7a11ea925d8dcfd8'
def reject(fn,*args):
    try:fn(*args)
    except (AssertionError,KeyError,ValueError):return
    raise ValueError('bad control accepted')
def product_peak(beta,tilt,low):
    assert tilt>beta>0 and low>0
    n=max(low,1+beta//(tilt-beta))
    assert (n+1)*beta<=n*tilt and (n==low or (n-1)*tilt<=n*beta)
    return n,n*(beta/tilt)**n
def ceiling(z):
    return -((-z)//1)
def line(log,key):
    items=[x[len(key):] for x in log.splitlines() if x.startswith(key)]
    assert len(items)==1, (key,len(items))
    return items[0]
def stopcheck(t):
    assert t.splitlines()[-2]=='exit 0'
    return t
def ranges(n):
    e={f'width{a}-{x}':x for a in (5,6) for x in range(18,2*n+1)}
    e.update({f'width{a}-tail':2*n+1 for a in (5,6)})
    for a,w,k,stop in [(13,15,8,0),(11,12,9,0),(10,10,9,0)]+[(j,j,k,e) for j in (9,8,7) for k,e in [(9,22),(11,0)]]:
        e[f'width{a}-{w}-end{k}-stop{stop}']=max(18,2*k,2*a+2)
    return e

def narrow(z):
    assert z['K']==12
    need=ranges(z['K'])
    pairs=[]
    for key,n,x,y in z['items']:
        assert n==need.pop(key) and min(Q(x),Q(y))>0
        pairs.append((Q(x),Q(y)))
    assert not need
    return add(pairs)
def unfold(fields,term,opening,stride,first,stop=215):
    assert 4<=stride<=9 and first>=16 and stop>=first+stride
    assert all(type(x)==int and 0<=x<D for x in fields)
    a,f,g,j,k,l,r=fields
    assert max(f+g+j,k+l+r)<D
    assert term and opening and min(opening)>=1 and max(opening)<first
    q=max(Q(g+j,D-f),Q(l+r,D-k))
    assert 0<q<1
    def pairs(vs):
        for p,(x,y) in vs.items():
            assert p>0 and type(x)==type(y)==int and 0<=x and 0<=y
    pairs(term);pairs(opening)
    h={}
    def up(x,y):return (x+y-1)//y
    for t,(x,y) in term.items():
        assert t<=stride and 0<x<=y<=D
        x*=T//D;y*=T//D
        while t<stop:
            assert 0<=max(x,y)<=T and t not in h
            h[t]=(x,y)
            u=g*x+j*y;v=l*x+r*y
            z=max(up(u,D-f),up(v,D-k))
            x,y=up(u+f*z,D),up(v+k*z,D)
            assert max(x,y)<=z
            t+=stride
    # The first new width in each residue class needs a decomposition.
    total=0
    for w in range(first,stop+1):
        bills=[(x*s+y*t,(x+y)*max(s,t)) for p,(x,y) in opening.items() if w-p in h for s,t in [h[w-p]]]
        assert bills,('no cover',w)
        total+=min(u for u,v in bills)
        if w>stop-stride:
            total+=min(v for u,v in bills)*q/(1-q)
    return Q(total,D*T),q
def sweep(log,digest,tilt,mark,first,check):
    data=stopcheck(log)
    assert ' '+digest+' tilt '+str(tilt)+' inflation 1 ' in line(data,'stage table ')
    evidence=json.JSONDecoder().raw_decode(line(data,'stage verified sweeps '))[0]
    def cast(x):return {int(k):v for k,v in evidence[x].items()}
    t,o=cast('terminals'),cast('openings')
    f=evidence['fields']
    widths=[int(x[2]) for x in [u.split() for u in data.splitlines() if u.startswith('stage arcs ') and ' m ' in u]]
    step,=widths
    for w,mode in [(step,'m')]+[(v,'t') for v in t]+[(v,'a') for v in o]:
        assert int(line(data,f'stage arcs {w} {mode} ').split()[0])<130000000
        for ch in (['False'] if mode=='a' else ['True','False']):
            assert f'stage checked {mode} {w} {ch} ' in data
    # Use two different finite cutoffs with rigorous continuation.
    def cost(stop,K):
        vol,q=unfold(f,t,o,step,first,stop)
        n,peak=product_peak(b,tilt,1)
        return [ceiling(vol*M*peak*x/EPS)*EPS for x in (1/b,K)]
    if check:
        reject(unfold,[D]+f[1:],t,o,step,first)
        reject(unfold,f,{min(t):t[min(t)]},{min(o):o[min(o)]},step,first)
        hit=line(data,'stage width >= '+str(first)+' K ')
        y=json.JSONDecoder().raw_decode(hit[hit.index('['):])[0]
        assert list(map(float,cost(199,Q(hit.split()[0]))))==y
    return [min(x,y) for x,y in zip(cost(199,mark),cost(251,mark))]
def census(z,ctrl):
    assert z['source_sha']==FIX and z['keys_digest']==DIG and len(z['small'])==513
    part=z['parts']
    assert set(part)==set(str(i) for i in range(2,8))
    for p in part.values():assert len(p)==6 and all(len(q)==3 and min(q)>=0 for q in p)
    calls=[[sum(x) for x in zip(*pieces)] for pieces in zip(*part.values())]
    assert [n for n,x,y in calls]==[1927,6616,28942,100716,406185,1441676]
    medium=add(loose(n,(n,x,y)) for n,(_,x,y) in enumerate(calls,12))
    pairs=[loose(v[0],v) for v in z['small']]
    assert all(8<=x[0]<=11 for x in z['small'])
    return medium,pairs
def direct(rows,p):
    assert rows and len({int(i) for i in rows})==len(rows)
    out=list(p)
    for k,(u,v) in rows.items():
        i=int(k)
        assert 0<=i<len(p) and str(i)==k and min(Q(u),Q(v))>=0
        out[i]=[min(x,M*y) for x,y in zip(p[i],[Q(u),Q(v)])]
    return add(out)
def validate(table,meta,ctrl):
    table_data=read(table);md=read(meta)
    assert md['native'] is False and md['state']==S and Q(md['g'])==g
    assert md['coeff']==sha(R/'ordinary'/'d20'/'g20'/'coeff.npz') and len(table_data)==1683
    return sha(table),sha(meta)
def run(o):
    assert __debug__
    group=H/o.folder
    t=group/'minimum-fit.json';s=group/'minimum-meta.json'
    th,sh=validate(t,s,o.check)
    audit={}
    def use(path):
        audit[str(path.relative_to(R))]=sha(path)
        return read(path)
    use(t);use(s)
    for f in [R/'ordinary'/'d20'/'g20'/'input.npy',R/'ordinary'/'d20'/'g20'/'coeff.npz',R/'allow'/'first-g20'/'allowance.json',R/'allow'/'first-g20'/'rank2'/'compact6.json']:
        audit[str(f.relative_to(R))]=sha(f)
    def get(name,special=True):
        z=use(A/(name+'.json'))
        assert z['data_sha']==th and Q(z['b'])==b
        if special:assert z['special_sha']==sh
        if 'g' in z:assert Q(z['g'])==g
        return z
    ff=get(o.finite,False)
    ss=get(o.short)
    band=get(o.band)
    row=use(A/(o.row+'.json'))
    mark=use(A/(o.mark+'.json'))
    wide=A/(o.wide+'.log')
    audit[str(wide.relative_to(R))]=sha(wide)
    assert not mark['plain']
    n,peak=product_peak(b,Q(band['tilt']),34)
    assert n==band['peak'] and peak*Q(band['raw'])==Q(band['charge'])>0
    assert band['width']==22
    r=Q(row['cap'])
    assert 1<=r<1000
    m=Q(mark['cap'])
    assert 1<=m<1000
    if o.reprice:
        from rowprice import row_cap,params
        from corrections import cap
        from wide import prepare,extract,base as setup
        sp=params(s)
        assert list(map(str,sp))==row['special']
        assert r==row_cap(read(t),sp,row['offer'])[1]
        h=setup()
        tilt=Q(mark['tilt'])
        h['W'],h['H'],h['V']=prepare(*extract(read(t)),tilt,Q(1))
        assert m==cap(read(t),h,tilt,offer=mark['offer'])[1]
    start,side=base()
    cur=list(start)
    print('unit 1e-6 per cell, conditional ordinary +/- and marked slack')
    print('base to rank two',*[float(z) for z in start])
    charges={}
    def pay(name,p):
        x,y=p
        assert min(x,y)>=0
        for i,z in enumerate([x,x,y]):cur[i]-=z
        charges[name]=list(map(str,p))
        print(name,'charge',*(round(float(z),9) for z in p),'left',*(round(float(z),9) for z in cur))
    med,sm=census(ff,o.check)
    if o.check:
        broken=deepcopy(ff);broken['parts'].pop('7')
        reject(census,broken,False)
        broken=deepcopy(ss);broken['items'].pop(8)
        reject(narrow,broken)
    pay('12..17',med)
    pay('narrow',narrow(ss))
    pay('band16..22',[M*Q(band['charge'])*x for x in (1/b,r)])
    wt=th
    if o.reuse:
        # The unrestricted recurrence depends on the ordinary part only.
        other=H/o.reuse/'minimum-fit.json'
        wt=sha(other)
        old=use(other);now=read(t)
        assert len(old)==len(now)==1683
        for x,y in zip(old,now):
            assert x[0]==y[0]
            trim={'PAIR':4,'GROUP':2,'PORT':12,'J':0,'CENTER':0}[x[0]]
            assert x[:-trim]==y[:-trim] if trim else x==y
        print('same ordinary rows',wt,th)
    pay('width23+',sweep(wide.read_text(),wt,Q(mark['tilt']),m,23,o.check))
    gross=add(sm)
    print('would remain in energy without direct calls',float(cur[2]-gross[1]))
    if o.direct:
        data=use(R/'small'/o.direct)
        if o.check:
            reject(direct,{'513':['0','0']},sm)
            reject(direct,{'5':['0','-1']},sm)
        small=direct(data,sm)
        print('direct alternatives',len(data),'saving',float(gross[1]-small[1]))
    else:small=gross
    pay('8..11',small)
    # Absolute payments on every term above. Interior signed placements occur only in the base.
    pay('boundary plus reserve',[Q(0),(side+1)*M/length])
    ok=min(cur)>0
    print('all positive',ok,'slack per spin in millionths',float(cur[2]/4))
    out=dict(inputs=audit,g=str(g),state=S,b=str(b),charges=charges,start=list(map(str,start)),
             remaining=list(map(str,cur)),rechecked_prices=o.reprice,signed_base_only=True,L=length)
    if ok:
        limit=g/(1+cur[2]/(2*M))
        low=Q(1+int(M*limit),M)
        r0=cur[2]*low/g-2*M*(1-low/g)
        assert g>=low>limit and r0>0
        print('conditional sufficient t above',float(limit),'round up',str(low),float(low),'slack per spin',float(r0/4))
        out.update(limit=str(limit),endpoint=str(low),spin_slack=str(r0/4))
    if o.check:print('Rejected missing widths, missing terms, bad contraction and invalid direct entries')
    if o.save:
        assert not o.save.exists()
        o.save.write_text(json.dumps(out,indent=2)+'\n')
        assert read(o.save)==out
    print('Arithmetic only. All intervals, coverage and numerical hypotheses require separate justification.')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k,v in dict(finite='fin1',short='short1',mark='mark1',row='row1',band='band1',wide='wide1',folder='checked1').items():
        p.add_argument('--'+k,default=v)
    p.add_argument('--reuse')
    p.add_argument('--direct')
    p.add_argument('--save',type=Path)
    p.add_argument('--reprice',action='store_true')
    p.add_argument('--check',action='store_true')
    run(p.parse_args())
