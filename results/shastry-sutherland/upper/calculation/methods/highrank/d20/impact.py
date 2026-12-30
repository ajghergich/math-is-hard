"""Compare the J15 directed products with all 80 direct calculations."""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter,defaultdict
import sys,json,hashlib,argparse
from light import HARD
HERE=Path(__file__).resolve().parent
PUSH=HERE.parents[2]
J=PUSH/'j15'
sys.path.insert(0,str(J))
old=HERE.parent/'d15/runs/d15/j15/checked'
new=HERE/'demo-j15'
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_text())
def micro(u,v):return [round(float(x),8) for x in (u,v)]
def charge(label,a,b):
    print(label,'ordinary, marked in millionths',micro(*a),'to',micro(*b),'increase',micro(*(y-x for x,y in zip(a,b))),flush=True)
def inputs():
    assert digest(old/'minimum-fit.json')=='b6c6fd89ed2d2aa7cb5e94625477de2cb3259db965ed8708c71c06f5dfb7ae53'
    assert digest(new/'minimum-fit.json')=='3a4fd56490666f4821bcf40e5add4ea11877213f24144e31c89de16cc31e6b01'
    assert read(old/'minimum-meta.json')==read(new/'minimum-meta.json')
    a,b=[read(x/'minimum-fit.json') for x in (old,new)]
    changes={r[1] for r,t in zip(a,b) if r[0]=='GROUP' and r!=t}
    assert changes==set(HARD) and len(a)==len(b)==1683
    masks={tuple(r[3:-4]):r[1] for r in a if r[0]=='GROUP'}
    parent={v:k for k,v in masks.items()}
    affected={i:{i} for i in HARD}
    for r,t in zip(a,b):
        if r==t:continue
        if r[0]=='GROUP':
            assert r[:-4]==t[:-4]
            continue
        assert r[0]=='PORT' and r[:4]==t[:4]
        i,p,d=r[1:4]
        if i not in changes:assert r[6:]==t[6:]
        if r[4:6]!=t[4:6]:
            x=list(parent[i]);x[p]^=1<<d
            sub=masks[tuple(x)]
            assert sub in changes
            affected.setdefault(i,set()).add(sub)
    return a,b,affected

def finite(limit):
    import census as c
    import numpy as np
    import close2 as comp
    a,b,affected=inputs()
    e=c.environment()
    c.witness(a,e['fin_data']());c.witness(b,e['fin_data']())
    source=c.code[c.code.index('def fin_price('):c.code.index('def fin_dag(')]
    assert source.count('  return base,pay')==1
    exec(source.replace('  return base,pay','  return base,pay,root[:L]//n,idx'),e)
    tabs=[e['fin_prepare'](r) for r in (a,b)]
    reference=c.read(J/'fin1.json')
    assert reference['data_sha']==digest(old/'minimum-fit.json')
    bucket=defaultdict(lambda:[0,0,0,0,0])
    possible=defaultdict(lambda:defaultdict(int))
    forced=defaultdict(lambda:defaultdict(int))
    sets=defaultdict(lambda:defaultdict(int))
    smallrows={}
    touched=np.zeros(588,bool)
    for i in affected:touched[99+i]=True
    for top in (11,limit):
        for w in range(2,(top-2)//2+1):
            for n,M in e['fin_graphs'](w,top):
                for tr in range(1+(w!=M.shape[1])):
                    x,y,ix,id0=e['fin_price'](M,tr,tabs[0])
                    u,v,jx,id1=e['fin_price'](M,tr,tabs[1])
                    assert np.array_equal(ix,jx) and np.array_equal(id0,id1)
                    if n<=11:
                        for h,m in enumerate(M):
                            key=c.tag(m,tr)
                            assert key not in smallrows
                            smallrows[key]=[n,int(x[h]),int(y[h]),int(u[h]),int(v[h])]
                    sums=[len(x),*c.two_sums(x,y),*c.two_sums(u,v)]
                    bucket[n]=[s+t for s,t in zip(bucket[n],sums)]
                    changed=np.flatnonzero((x!=u)|(y!=v))
                    if not len(changed):continue
                    labels=defaultdict(set)
                    for k in np.flatnonzero(touched[id0]):
                        labels[int(ix[k])].update(affected[int(id0[k])-99])
                    for k in changed:
                        s=tuple(sorted(labels[int(k)]))
                        assert s
                        d=int(v[k])-int(y[k])
                        sets[n][s]+=d
                        for i in s:possible[n][i]+=max(d,0)
                        if len(s)==1:forced[n][s[0]]+=d
            c.note('compared through',top,'width',w)
    keys=sorted(smallrows)
    assert len(keys)==513 and c.digest(keys)==c.SMALL
    assert [smallrows[k][:3] for k in keys]==reference['small']
    def units(n,x,y):return [p*10**6 for p in c.price((n,x,y))]
    direct=read(PUSH/'small/higher/j-pay125.json')
    assert len(direct)==125
    small=[comp.direct(direct,[units(row[0],row[l],row[l+1]) for row in [smallrows[k] for k in keys]]) for l in (1,3)]
    charge('8..11 after 125 direct',*small)
    oldparts=c.combine(reference['parts'])
    for n in range(12,limit+1):
        count,x,y,u,v=bucket[n]
        assert oldparts[n-12]==[count,x,y]
        charge(str(n),units(n,x,y),units(n,u,v))
    charge('12..%d'%limit,*[comp.add(units(n,bucket[n][i],bucket[n][i+1]) for n in range(12,limit+1)) for i in (1,3)])
    for name,items in [('exclusive',forced),('exposure upper proxy',possible),('exact sets',sets)]:
        values=defaultdict(F)
        for n,entry in items.items():
            if n>=12:
                for key,delta in entry.items():values[key]+=units(n,0,delta)[1]
        order=sorted(values,key=values.get,reverse=True)
        print(name,'12..%d'%limit,'top',[(i,round(float(values[i]),7)) for i in order[:20]])
    print('Attribution uses all changed tiles available in a graph. Only exclusive instances give a one-group change. Exposure can count a graph more than once.')

def lp():
    import wide,corrections,rowprice
    a,b,_=inputs()
    assert wide.extract(a)==wide.extract(b)
    # All single and domino prices agree. Only the optional factors may change.
    h=wide.base()
    tilt=F(1009,1000)
    h['W'],h['H'],h['V']=wide.prepare(*wide.extract(a),tilt,F(1))
    rates=[]
    for rows in (a,b):
        z,m,_,_=corrections.setup(rows,h,tilt)
        rates.append(z)
        print('wide active hard groups',sorted(set(m)&set(HARD)),'rates',len(z))
    r,t=rates;B=wide.B
    changed=[(k,r.get(k,B),t.get(k,B)) for k in set(r)|set(t) if r.get(k,B)!=t.get(k,B)]
    print('wide changed keys',len(changed),'new versus old',sorted([(v/u,k) for k,u,v in changed],reverse=True)[:16])
    vals,m=corrections.cap(b,h,tilt)
    assert corrections.cap(b,h,tilt,offer=vals)[1]==m
    sp=rowprice.params(new/'minimum-meta.json')
    vals,q=rowprice.row_cap(b,sp)
    assert rowprice.row_cap(b,sp,vals)[1]==q
    print('mark coefficients 16..22',float(F(read(J/'row1.json')['cap'])),'to',float(q),'23+',float(F(read(J/'mark1.json')['cap'])),'to',float(m))
    print('23+ reuse of old field and terminal estimates by monotonicity',all(v<=u for _,u,v in changed),'for this J15 comparison only')

def compare(file):
    a=read(J/'short1.json')
    b=read(file)
    assert a['data_sha']==digest(old/'minimum-fit.json') and b['data_sha']==digest(new/'minimum-fit.json')
    assert a['g']==b['g'] and a['b']==b['b'] and a['K']==b['K']==12
    def totals(data,need):
        rows=[(F(x),F(y)) for tag,n,x,y in data['items'] if (tag,n) in need]
        assert len(rows)==len(need)>0
        return [sum(x) for x in zip(*rows)]
    keys={(tag,n) for tag,n,_,_ in b['items']}
    for w in sorted({tag.split('-')[0] for tag,n in keys}):
        s={x for x in keys if x[0].split('-')[0]==w}
        charge('18+, '+w,*[totals(z,s) for z in (a,b)])
    charge('18+ evaluated spans, original four-rotation price',*[totals(z,keys) for z in (a,b)])
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('mode',choices=('finite','lp','compare'))
    p.add_argument('--limit',type=int,default=14,choices=range(12,18))
    p.add_argument('--file',type=Path)
    o=p.parse_args()
    if o.mode=='finite':finite(o.limit)
    elif o.mode=='lp':lp()
    else:compare(o.file)
