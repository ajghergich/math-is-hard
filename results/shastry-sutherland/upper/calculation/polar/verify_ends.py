"""Reconcile the physical end receipts by orientation and complete width class."""
from pathlib import Path
from fractions import Fraction as F
import sys
P=Path(__file__).resolve().parent
R=P.parent
sys.path.insert(0,str(R/'review2'))
from balance import data,sha,one

def shapes(new):
    def short(w):
        return [(f"width{w}-"+(str(n) if n<25 else "tail"),n) for n in range(18,26)]
    def gap(w,t,k,j=0):
        return f"width{w}-{t}-end{k}-stop{j}",max(18,2*k,2*w+2)
    z={w:short(w) for w in (5,6)}
    for w in (7,8,9):
        k=12 if new and w<=8 else 11
        z[w]=[gap(w,w,9,2*k),gap(w,w,k)]
        assert z[w][1][1]==2*k>z[w][0][1]
    for w,t,k in [(10,10,11 if new else 9),(11,12,10 if new else 9),(13,15,9 if new else 8)]:
        assert 2*k<=2*w+2
        z[w]=[gap(w,t,k)]
    assert sum(map(len,z.values()))==25
    return z

def parse(items,expected):
    d={}
    for tag,n,u,v in items:
        assert tag not in d and isinstance(n,int) and n==expected[tag]
        x,y=F(u),F(v)
        grid=10**(5 if '-end' in tag else 7)
        assert x>0 and y>0 and (grid*x).denominator==(grid*y).denominator==1
        d[tag]=(n,x,y)
    assert set(d)==set(expected)
    return d

def verify(bill,ib,factor):
    assert __debug__ and bill['state']==ib['state'] and bill['L']==10**12
    assert F(bill['g'])==F(3389,5000) and F(bill['b'])==F(500,499)
    oldsh,newsh=shapes(False),shapes(True)
    def keys(m,ws):return dict(r for w in ws for r in m[w])
    t=R/'methods/highrank/d20/runs/d20/g20/patched'
    source=R/'shift/g20-end1/both.json'
    base=data(source)
    assert sha(source)==bill['inputs'][str(source.relative_to(R))]
    ref={k:base[k] for k in ('g','b','data_sha','special_sha')}
    assert ref['g']==bill['g'] and ref['b']==bill['b']
    for k,v in [('data_sha','minimum-fit'),('special_sha','minimum-meta')]:
        f=t/(v+'.json')
        assert ref[k]==sha(f)==bill['inputs'][str(f.relative_to(R))]
    prior=parse(base['items'],keys(oldsh,oldsh))
    old={}
    for a in (0,1):
        legacy=data(R/'shift'/f'g20-end1-{a}.json')
        assert ref.items()<=legacy.items() and legacy['K']==12
        old[a]=parse(legacy['items'],keys(oldsh,oldsh))

    def check(a,stem,ws,targets=None,ctrl=False):
        case=P/(stem+'.json')
        o=data(case)
        assert ref.items()<=o.items() and o['state']==bill['state'] and o['axis']==a
        if targets is None:assert o['control'] is ctrl and o['K']==12
        else:assert o['targets']==targets
        prices=parse(o['items'],keys(oldsh if ctrl else newsh,ws))
        lines=(P/(stem+'.log')).read_text().splitlines()
        assert lines[-2]=='exit 0'
        assert one(x for x in lines if x.startswith('saved '))=='saved '+sha(case)
        assert one(x for x in lines if x.startswith('polar inputs ')).split()[2:]==[
            str(a),ref['data_sha'],ref['special_sha'],sha(P/'base.py')]
        seen=set()
        if targets is None:
            body='2cb466f4e020b5e4319f57053ee483e87306398c33b61ca1f799195c653133f0' if ctrl else 'f615b71fb3ff2ef3370c3c21757eebf1fa58c080004294bba7d4cc0acf6fcb3e'
            prefix='opposite ends'
            sig=[sha(P/'ends.py'),body]
            for line in lines:
                if not line.startswith('width'):continue
                tag,n,key,what,v0,v=line.split()
                assert (key,what)==('marked','old/new') and tag not in seen
                assert prices[tag][0]==int(n) and prices[tag][2]==F(v) and old[a][tag][2]==F(v0)
                seen.add(tag)
        else:
            body='b227eaad9f5c6cd6c9d2c26e84a9aab4ee41c9fcc0bf19228988449485a7af00' if ctrl else 'fe4dfd86790389089a6b1f1c0de617b525db17dc5b140cdc784141e509df0d08'
            prefix='gap code'
            sig=[sha(P/'gaps.py'),sha(P/'ends.py'),body]
            for line in lines:
                if not line.startswith('record '):continue
                _,tag,n,x,y,u,v=line.split()
                assert tag not in seen and prices[tag]==(int(n),F(x),F(y))==(int(n),F(u),F(v))
                seen.add(tag)
        assert set(prices)==seen
        assert one(x for x in lines if x.startswith(prefix+' ')).split()[2:]==sig+[str(a),str(ctrl)]
        if ctrl:assert all(old[a][k]==v for k,v in prices.items())
        return prices

    def merge(arms,geom):
        full=keys(geom,geom)
        assert set(arms)=={0,1} and all(set(arm)==set(full) for arm in arms.values())
        for tag,n in full.items():assert arms[0][tag][0]==n==arms[1][tag][0]
        return {k:(n,arms[0][k][1]+arms[1][k][1],arms[0][k][2]+arms[1][k][2]) for k,n in full.items()}
    assert merge(old,oldsh)==prior
    check(0,'common5',[5],ctrl=True)
    check(0,'oldgap',[7],['control'],True)
    new={}
    for a in (0,1):
        parts=[check(a,'distinct'+str(a),[5,6]),check(a,('sev','sevy')[a],[7],['seven']),
               check(a,'eight-'+str(a),[8],['eight']),
               check(a,'g9to15-'+str(a),[9,10,11,13],['nine','ten','twelve','fifteen'])]
        new[a]={k:v for part in parts for k,v in part.items()}
        assert sum(map(len,parts))==len(new[a])==25
    cur=merge(new,newsh)
    def measure(ta,sh):
        return {w:sum(ta[k][2]*factor(n,2*w if w>5 else 0) for k,n in sh[w]) for w in sh}
    og=sum(v[2] for v in prior.values())
    ng=sum(v[2] for v in cur.values())
    assert ng==F(550416433,10**7) and sum(v[1] for v in cur.values())==F(128973939,10**7)
    u=measure(prior,oldsh)
    v=measure(cur,newsh)
    assert og==F(bill['charges']['narrow'][1]) and og-sum(u.values())==F(ib['improvement']['narrow'])
    assert set(u)==set(v) and all(u[w]>v[w]>0 for w in u)
    print('Narrow gross',float(og),float(ng),'interior',float(sum(u.values())),float(sum(v.values())))
    print('Gain by lower width',[(w,round(float(u[w]-v[w]),8)) for w in u])
    test=base['items']
    for changed in [test[1:],test+[test[-1]],[[test[0][0],99,'1','1']]+test[1:],
                    [[test[0][0],test[0][1],'1','-1']]+test[1:],
                    [[test[0][0],test[0][1],'1','1/3']]+test[1:],
                    test[:-1]+[['width7-7-end12-stop0',24,'1','1']]]:
        try:parse(changed,keys(oldsh,oldsh))
        except (AssertionError,KeyError):pass
        else:raise AssertionError('damaged coverage passed')
    print('PASS 50 oriented rows, both old controls and six rejection tests')
    return {w:u[w]-v[w] for w in u}
