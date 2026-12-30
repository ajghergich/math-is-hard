"""Reconcile a finite additive credit against an unchanged accepted G20 interior bill."""
from math import isqrt
from hashlib import sha256
from pathlib import Path
from fractions import Fraction as Q
import json,argparse,copy,sys
import clip20 as sign
from clip20 import U,L,b,p,m,STATE,KEYS,decode,pinned,H,P,verts,rejected,floor9
if not __debug__:raise RuntimeError('enable assertions')
G=Q(3389,5000)
OLD='25e02d3193697b6accb32da9a5b4863bb9d27729c715d47caf568b0f661a3c94'
NEW='e5faca69329672b8398503377a5b867e7050afc8ba757f94ac0554307dc645ed'
DIRECT='b8946c08ebb30889dcba33c56b958b091f095a32b2f2115b8606587dd81de5f6'
JOINT='e270fd3f8a2c059f8aed85e9d46d818d4d3cf0f4e5b893094a62043c53412b89'
def sha(f):return sha256(f.read_bytes()).hexdigest()
def read(path):return decode(path.read_text())
def one(v):
    x,=v
    return x
def checks(old,new):
    for k in ['g','b','keys_digest','source_sha','data_sha']:
        assert old[k]==new[k]
    assert old['keys_digest']==KEYS and Q(old['b'])==b and Q(old['g'])==G
    assert old['data_sha']==sha(H/'runs/d20/g20/patched/minimum-fit.json')
    assert new['replacement']==dict(old=OLD,limit=17,one=False,source=sha(H/'cfinal.py'),joint=JOINT,direct=DIRECT)
    assert len(old['small'])==len(new['small'])==513
    assert set(old['parts'])==set(new['parts'])==set(map(str,range(2,8)))
    assert all(len(row)==6 for row in old['parts'].values())
    for tag in ['small']+list(old['parts']):
        a,c=[s['small'] if tag=='small' else s['parts'][tag] for s in (old,new)]
        assert len(a)==len(c) and all(len(row)==3 for row in c)
        for (n,o,e),(k,x,y) in zip(a,c,strict=True):
            assert all(type(t)==int for t in (n,o,e,k,x,y))
            assert n==k and o==x and 0<=y<=e
            if n:assert o>0 and y>0
    assert [sum(u[0] for u in group) for group in zip(*new['parts'].values(),strict=True)]==[1927,6616,28942,100716,406185,1441676]

def bad(old,new):
    for kind in ('arity','ordinary','key','missing','count','parent'):
        t=copy.deepcopy(new)
        if kind=='arity':t['small'][1].pop()
        elif kind=='ordinary':t['parts']['4'][1][1]-=1
        elif kind=='key':t['keys_digest']='bad'
        elif kind=='missing':del t['small'][11]
        elif kind=='count':t['parts']['3'][1][0]+=1
        else:t['replacement']['old']=NEW
        rejected(checks,old,t)

def bind(tag):
    folder=P/'g20'
    bill=folder/(tag+'.json');inner=folder/('i'+tag+'.json');dim=folder/('d'+tag+'.json')
    o=read(bill);t=read(inner);d=read(dim)
    assert o['state']==t['state']==d['state']==STATE and Q(o['g'])==G==Q(d['g'])
    assert o['L']==L and Q(o['b'])==b and o['signed_base_only'] is True
    assert sha(bill)==t['bill']==d['bill'] and sha(inner)==d['interior']
    assert sha(P/'slope/g20collect.log')==d['dimer'] and Q(d['D'])==Q(7,625)
    assert min(map(Q,o['remaining'][:2]))>0
    prior=Q(o['remaining'][2])+sum(map(Q,t['improvement'].values()))-Q(U,L)
    assert prior==Q(t['total'])==Q(d['millionths'])
    assert all(sha(P/f)==v for f,v in o['inputs'].items())
    assert one(v for f,v in o['inputs'].items() if Path(f).name.startswith('fin') and f.endswith('.json'))==OLD
    assert one(v for f,v in o['inputs'].items() if f.startswith('small/'))==DIRECT
    print('base bill, interior and affine hashes',tag,sha(bill),sha(inner),sha(dim))
    local=pinned(P/'allow/first-g20/local.log','a49ddc504af21f9a1eca5085700447bf33882348f13497ae90af4e39a2a7aab6')
    sq=one(x for x in map(decode,(line for line in local.splitlines() if line.startswith('{'))) if x['stage']=='validated projected square')
    s=Q(float(sq['ordinary'][0]));ph=Q(t['p']);mh=Q(t['m'])
    assert 0<s and 0<ph<=p and 0<mh<=m
    lo=[1-mh+j*s/(1+ph)**3 for j in range(5)]
    lam=1/(b*lo[1]);eta=lo[3]/lo[4]
    assert 0<lam<1 and 0<eta<1
    return o,t,d,prior,lambda n:lam**n*eta**(2+isqrt(4*n-1))

def price(prior,delta):
    e=prior+U*delta
    k=Q(3,2)+4*Q(7,625)
    limit=G*k/(k+e/U)
    target=Q(1+int(limit*U),U)
    slack=(target/G*(e+U*k)-U*k)/4
    assert 0<limit<target<=G and slack>0 and target-Q(1,U)<=limit
    return e,limit,target,slack

def main(tag):
    assert sha(H/'clip20.py')=='1cc8092dd6afe06ff4a39d1989f58caf917f09e51ab53e83feeec6c09a579a22'
    assert sha(H/'runs/d20/g20/joint.jsonl')==JOINT
    assert sha(H/'cfinal1-run.log')=='8e291d5cdedb3017d0b99fb585a35adbb5beee8c4c6cc1e1196b5c16e63721fd'
    assert (H/'cfinal1-run.log').read_text().splitlines()[-2]=='exit 0'
    old=decode(pinned(H/'finite-cuts17.json',OLD));new=decode(pinned(H/'cfinal1.json',NEW))
    checks(old,new);bad(old,new)
    keys,rows,paid,uppers=sign.data()
    print('PASS original 38 dyadic rows, 3 reversed signs, 6 broken finite tables')
    assert rows==old['small']
    o,t,d,prior,factor=bind(tag)
    assert price(prior,0)[1:]==tuple(Q(d[k]) for k in ['threshold','endpoint','spin_slack'])
    results={}
    values=[]
    for i,((n,_,raw),(_,_,test)) in enumerate(zip(rows,new['small'],strict=True)):
        assert len(verts(keys[i]))==n
        def alt(v):
            r=b**n*Q(v,2**66)
            return min(r,Q(paid[str(i)][1])) if str(i) in paid else r
        oldfee,newfee=alt(raw),alt(test)
        clipprior=oldfee;clipped=newfee;credit=Q()
        if i in uppers:
            n2,top=uppers[i]
            assert n2==n
            clipprior=min(clipprior,b**n*max(0,top))
            clipped=min(clipped,b**n*max(0,top))
            w,h=[max(q)-min(q)+1 for q in zip(*verts(keys[i]))]
            assert 2<=w<=n and 2<=h<=n
            credit=max(0,-top)*(L-w+1)*(L-h+1)/((1+p)**n*L**2)
        values.append((n,oldfee,newfee,clipprior,clipped,credit))
    for branch in ('8..11','12..17'):
        if branch=='8..11':series=[q[:3] for q in values]
        else:
            series=[(n,b**n*Q(v,2**66),b**n*Q(y,2**66)) for k in old['parts']
                    for n,((_,_,v),(_,_,y)) in enumerate(zip(old['parts'][k],new['parts'][k],strict=True),12)]
        assert sum(v for _,v,_ in series)*U==Q(o['charges'][branch][1])
        assert sum(v*(1-factor(n)) for n,v,_ in series)*U==Q(t['improvement'][branch])
        results[branch]=sum((v-y)*factor(n) for n,v,y in series)
        print('post-interior gross-to-gross change',branch,floor9(results[branch]))
    cuts=sum(results.values())
    unsigned=sum((oldfee-clipprior)*factor(n) for n,oldfee,_,clipprior,_,_ in values)
    clipped=sum((newfee-clip)*factor(n) for n,_,newfee,_,clip,_ in values)
    true=sum(v[-1] for v in values)
    assert cuts>=0 and unsigned>=clipped>=0 and true>0
    assert cuts+clipped+true==results['12..17']+sum((x-y)*factor(n)+credit for n,x,_,_,y,credit in values)
    print('nonnegative clipping and extra negative credit',floor9(clipped),floor9(true))
    for label,delta in [('finite only',cuts),('clip only',unsigned),('signed only',unsigned+true),
                        ('finite + clip',cuts+clipped),('finite + signed',cuts+clipped+true)]:
        e,limit,ep,slack=price(prior,delta)
        print(label,'gain rounded down µ',floor9(delta),'room µ',float(e),'threshold ~',float(limit),'target',ep,'spin slack µ',float(slack))
    assert (cuts+clipped+true)*U>10
    print('PASS gain > 10 millionths after interior discounts for the specified baseline')
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('tag',nargs='?',default='best6')
    args=parser.parse_args()
    assert args.tag.isalnum()
    main(args.tag)
