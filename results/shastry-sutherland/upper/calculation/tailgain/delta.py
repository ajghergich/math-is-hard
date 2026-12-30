"""Check the two-family adjustment against the pinned compact-six record."""
from pathlib import Path
from fractions import Fraction as Q
from hashlib import sha256
from collections import Counter,defaultdict
from itertools import permutations
import json,sys
assert __debug__
T=Path(__file__).resolve().parent
def digest(path):
    return sha256(path.read_bytes()).hexdigest()
def check_log(name,pattern):
    lines=(T/name).read_text().splitlines()
    assert lines[-2]=='exit 0' and sum(pattern in row for row in lines)==1
def reject(fn,label):
    try:fn()
    except AssertionError:print('rejected',label)
    else:raise AssertionError(label)
def compare():
    f=T.parent/'allow/first-g20/rank2/compact6.json'
    assert digest(f)=='5b97053698777cc3495e56bc0fd40d8039f336aac2abdc04f6c2d94c39f18969'
    new=T/'new.json'
    assert digest(new)=='24522ab168f7930923420db91979f20ebda5d81493255c1c82dc6898b326007a'
    old=json.loads(f.read_text())
    changes=json.loads(new.read_text())
    assert (Q(old['g']),Q(old['b']))==(Q(3389,5000),Q(500,499))
    assert old['state_sha256']=='25834bfce345d71c7a6c66c3a3c1cc96cf4e5531ac3529728ae43051ef89e780'
    check_log('build.log','checked radial products '+digest(T/'blocks.npz'))
    check_log('price.log','passed two-family check')
    assert digest(T/'build.py') in (T/'build.log').read_text()
    assert digest(T/'price.py') in (T/'price.log').read_text()
    for k in ['build','price']:assert digest(T/'context.py') in (T/(k+'.log')).read_text()
    def check(ch):
        assert set(ch)=={'bowtieLong','thetaGeneric'}
        delta={}
        base=old['components']
        assert len(base)==11
        for k in ch:
            assert set(ch[k])==set(base[k])=={'ordinary','marked'}
            delta[k]={}
            for j,x in ch[k].items():
                assert 0<Q(x)<Q(base[k][j])
                delta[k][j]=str(Q(base[k][j])-Q(x))
        total={}
        for j,t in [('ordinary','ordinary_both'),('marked','marked')]:
            s=sum(Q(data[j]) for data in delta.values())
            newprice=sum(Q(v[j]) for v in {**base,**ch}.values())
            assert Q(old[t])==sum(Q(v[j]) for v in base.values())==newprice+s
            total[j]=str(s)
        assert Q(total['ordinary'])*10**6>44 and Q(total['marked'])*10**6>40
        return dict(state=old['state_sha256'],g=old['g'],b=old['b'],baseline_sha256=digest(f),
                    replacement_sha256=digest(new),saving=delta,total=total)
    reject(lambda:check(dict(bowtieLong=changes['bowtieLong'])),'missing family')
    reject(lambda:check({**changes,'theta6':changes['bowtieLong']}),'unassigned family')
    reject(lambda:check({**changes,'thetaGeneric':{**changes['thetaGeneric'],'marked':'0'}}),'zero charge')
    out=check(changes)
    for label,pair in out['saving'].items():
        print('saved',label,[float(Q(k)*10**6) for k in pair.values()])
    print('saved total ordinary and marked millionths',[float(Q(k)*10**6) for k in out['total'].values()])
    return out

def geometry():
    # Enumerate simple arms independently of polygon generation and closing recursion.
    from context import c
    import geometry as geo
    import theta_group as tg
    directions=((-1,0),(0,-1),(1,0),(0,1))
    assert tuple(c.DIR)==directions
    by=defaultdict(list)
    def walk(x,y,mask,word):
        if (x,y)>(0,0) and abs(x)+abs(y)<=5:
            by[(x,y),len(word)].append((word,mask^(1<<((10+x)*21+y+10))))
        if len(word)<10:
            for j,(i,k) in enumerate(directions):
                v=1<<((10+x+i)*21+10+y+k)
                if not v&mask:
                    walk(x+i,y+k,mask|v,word+(j,))
    walk(0,0,1<<220,())
    cores=set()
    alltrips=set()
    for (target,m),A in tuple(by.items()):
        if m>5:continue
        for a,abits in A:
            for h,hbits in by[target,10-m]:
                if (m==5 and a>=h) or (abits&hbits)!=(1<<220):continue
                cores.add((a,h,target))
                for n in range(10-m,11,2):
                    for w,wb in by[target,n]:
                        if (n==10-m and w<=h) or (wb&(abits|hbits))!=1<<220:continue
                        alltrips.add((a,h,w))
    generated=geo.core_pairs(10)
    assert len(cores)==len(generated)==1260
    assert cores=={(a,h,t) for a,h,t,p in generated}
    targetset={(a,h,w) for a,h,t,p in generated for w in geo.continuations(a,h,t,p,0,10)}
    def equal(s):assert alltrips==s
    equal(targetset)
    reject(lambda:equal(set(list(targetset)[1:])),'one missing exact continuation')
    assert len(tuple(tg.configurations(10)))==3062
    print('independent direct census',sorted(Counter(10+len(w) for a,h,w in alltrips).items()))
    ties=Counter()
    for triple in alltrips:
        a,h,w=map(len,triple)
        expected=6 if a==w else 2 if a==h or h==w else 1
        count=sum(tuple(map(len,t))==(a,h,w) for t in permutations(triple))
        assert count==expected
        ties[count]+=1
    for lengths,factor in [((5,5,5),6),((6,6,8),2),((4,6,6),2),((1,9,11),1)]:
        assert sum(l==lengths for l in permutations(lengths))==factor
    print('tie multiplicities',ties)

if __name__=='__main__':
    print('checker sha256',digest(T/'delta.py'))
    out=compare()
    geometry()
    if '--write' in sys.argv:
        with (T/'delta.json').open('x') as f:json.dump(out,f,indent=2)
    else:assert out==json.loads((T/'delta.json').read_text())
    print('passed delta and independent geometry')
