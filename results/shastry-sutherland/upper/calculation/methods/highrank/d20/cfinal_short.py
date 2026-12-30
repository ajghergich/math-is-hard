"""Reprice the negative square and its short neighbors on a fixed G20 interior ledger."""
from fractions import Fraction as Q
from itertools import product
from math import prod
import json,copy,argparse
from cfinal_credit import U,L,b,p,m,STATE,KEYS,P,H,G,pinned,one,sha,read,bind,price,sign,verts,floor9,rejected
if not __debug__:raise RuntimeError('enable assertions')
A=P/'allow/first-g20'
def up(t):return Q(-((-10**11*t)//1),10**11)
def receipt(name,h):
    t=pinned(A/(name+'.log'),h).splitlines()
    assert t[-1].startswith('Completed ')
    r=[json.loads(z) for z in t if z.startswith('{')]
    c=one(x for x in r if x['stage']=='coverage configuration')
    assert c['state_sha256']==STATE and Q(c['coupling'])==G
    if name!='local':assert Q(c['q_down'])==m and Q(c['q_up'])==p
    return r
SQUARE=tuple(product(range(2),repeat=2))
def placements(shape,x):
    t=[frozenset((x[0]+u-i,x[1]+v-j) for u,v in shape) for i,j in shape]
    assert len(t)==len(set(t))==len(shape)
    assert all(x in r and len(r)==len(shape) for r in t)
    return t
def available(x,prior):
    return [a for a in placements(SQUARE,x) if a.isdisjoint(prior)]
def fraction(shape,halo):
    u,v=[max(q)-min(q) for q in zip(*shape)]
    return Q((L-u-2*halo)*(L-v-2*halo),L*L)
def extract(data):
    assert [x['index'] for x in data]==[0,1,2,3]
    tags=[];w=[];d=[]
    for j,t in enumerate(data):
        points=tuple(map(tuple,t['sites']))
        assert points==tuple(sorted(set(points))) and len(points)==t['vertices']==6+j//2
        assert t['kind']==('theta' if j<2 else 'bowtie')
        assert set(points)=={tuple(v) for e in t['geometry'] for v in e}
        assert len(t['geometry'])==len(points)+1
        assert min(x for x,y in points)==min(y for x,y in points)==0
        assert points not in tags
        x,r,y,h=map(Q,t['raw'])
        a,c=map(Q,t['w']);f,g=map(Q,t['d'])
        assert 0<a<=x-r<x+r<=c and f<=y-h<y+h<=g<0
        tags.append(points);w.append(a);d.append(g)
    return tags,w,d
def roots(o,t):
    ph,mh=map(Q,[t['p'],t['m']])
    x,y=map(Q,o['remaining'][:2])
    p1,m1=up(p-x/U),up(m-y/U)
    r=1/(1-m1)
    assert 0<mh<=m1<=m and 0<ph<=p1<=p and 1<=r<=b
    assert (ph,mh)==(up(p1*(r/b)**3),up(m1*(r/b)**3))
    return ph,mh,r
def main(tag,full):
    assert sha(H/'clip20.py')=='1cc8092dd6afe06ff4a39d1989f58caf917f09e51ab53e83feeec6c09a579a22'
    assert sha(H/'cfinal_credit.py')=='436e93cdaa296c62071bde5d513762b5eabc756669207bec2f81f89648b9dbdb'
    o,t,a,prior,factor=bind(tag)
    ph,mh,r=roots(o,t)
    base=read(A/'allowance.json')
    assert (Q(base['q_up']),Q(base['q_down']),Q(base['g']),base['state_sha256'])==(p,m,G,STATE)
    local=receipt('local','a49ddc504af21f9a1eca5085700447bf33882348f13497ae90af4e39a2a7aab6')
    sq=one(x for x in local if x['stage']=='validated projected square')
    s,S=map(Q,sq['ordinary']);d=Q(sq['derivative'][1])
    assert 0<s<S and d<0
    br=receipt('branch-0','a21d36302fe98a521f87523b579450a9b35d8069cd4e6487a1b6d1463f798373')
    budget=one(x for x in br if x['stage']=='short branch budget')
    assert Q(budget['energy_upper'])==Q(base['component_costs']['branch-0']['rational'])
    first=[x for x in br if x['stage']=='certified short branch' and x['index']<4]
    shapes,weights,ds=extract(first)
    assert sum(len(z)*v*b**(len(z)-1) for z,v in zip(shapes,weights))<=Q(budget['rooted_positive_upper'])
    bad=copy.deepcopy(first);bad[2]['w'][0]*=-1
    rejected(extract,bad);rejected(extract,[first[0]]+first[:3])
    bad=copy.deepcopy(first);bad[1]['d'][1]=0
    rejected(extract,bad)
    def low(k):return 1-mh+k*s/(1+ph)**3
    def high(k):return 1+ph-(4-k)*s*r**3
    def bound(f):
        basic=near=Q(1);deleted=set();counts=[];bins=[]
        for x in f:
            adj=available(x,deleted);k=len(adj)
            assert 1<=k<=4
            missing=[sum(not z.isdisjoint(deleted) for z in placements(shape,x)) for shape in shapes]
            counts.append(missing);bins.append(k)
            h=high(k)-sum(j*v*r**(len(z)-1) for j,v,z in zip(missing,weights,shapes))
            extra=Q(0)
            for q in adj:
                # An available unit square has three other vertices.
                gone=deleted|{x};ratio=Q(1)
                for y in sorted(q-{x}):
                    ratio/=low(len(available(y,gone)))
                    gone.add(y)
                assert 0<ratio<=r**3
                extra+=s*(r**3-ratio)
            assert low(k)<=h-extra<=h<=high(k)
            basic*=h;near*=h-extra;deleted.add(x)
        return basic,near,counts,bins
    simple,nested,counts,bins=bound(SQUARE)
    assert counts==[[0,0,0,0],[4,3,4,4],[3,4,4,5],[5,5,6,5]]
    assert bins==[4,2,2,1]
    print('PASS unavailable rooted copies',counts)
    cycle=receipt('cycles-explicit16','66c58a825506f527db2930824af3abc7fb93d99058e15a0520d85e903d99e9af')
    cyc={x['perimeter']:x for x in cycle if x['stage']=='certified explicit simple cycles'}
    assert sum(Q(v['energy_upper']) for v in cyc.values())==Q(base['component_costs']['cycles-explicit16']['rational'])
    original=d/prod(high(k) for k in bins)
    assert U*(Q(cyc[4]['energy_upper'])-original)==Q(t['improvement']['square'])
    elementary=fraction(SQUARE,1)*(original-d/simple)
    nested_gain=fraction(SQUARE,2)*(original-d/nested)
    short=Q()
    for shape,v in zip(shapes,ds):
        n=len(shape)
        old=v/(1+ph-(2-Q(2,n))*s*r**3)**n
        new=v/bound(shape)[1]
        assert new<old<0
        short+=fraction(shape,2)*(old-new)
    # Compare both lexicographic deletion profiles with the original explicit cycle prices.
    assert sha(P.parent/'test6785/repair/lp3-review-delta/certified_cycles.py')=='d58719b9504a883775577bd1549f99aaa2b5ae4a3b40c863e449409f754d263c'
    assert cyc[6]['count']==2 and Q(cyc[6]['energy_upper'])>0
    ratios=[]
    for shape in shapes[:2]:
        assert set(shape)==set(product(*(range(max(a)+1) for a in zip(*shape))))
        bins=bound(shape)[-1]
        assert sorted(bins)==[1,1,2,2,2,4]
        assert all(high(k)<=1+p-(4-k)*S*b**3 for k in bins)
        ratios.append(prod((1-m+k*S/(1+p)**3)/low(k) for k in bins))
    assert 0<ratios[0]==ratios[1]<1
    assert fraction(shapes[0],1)==fraction(shapes[1],1)
    six=fraction(shapes[0],1)*Q(cyc[6]['energy_upper'])*(1-ratios[0])
    print('simple square only, and alternate two-halo gains for square, four short, perimeter 6',
          *(floor9(x) for x in (elementary,nested_gain,short,six)))
    assert 0<elementary<nested_gain and min(short,six)>0
    # Reconcile the entire small bill before crediting the 38 signed intervals.
    keys,old,paid,top=sign.data()
    if full:
        import cfinal_credit as f
        left=read(H/'finite-cuts17.json')
        right=sign.decode(pinned(H/'cfinal1.json',f.NEW))
        f.checks(left,right)
        medium=sum(Q(v-y,2**66)*b**n*factor(n) for key in left['parts'] for n,((_,_,v),(_,_,y)) in
                   enumerate(zip(left['parts'][key],right['parts'][key],strict=True),12))
        after=right['small']
    else:medium=Q();after=old
    total=discount=clip=neg=Q()
    for i,((n,_,v),(_,_,z)) in enumerate(zip(old,after,strict=True)):
        fee=min(Q(v,2**66)*b**n,Q(paid.get(str(i),[1,1])[1]))
        alt=min(Q(z,2**66)*b**n,fee)
        total+=fee;discount+=fee*(1-factor(n))
        if i in top:
            sz,y=top[i];assert sz==n
            alt=min(alt,b**n*max(y,0))
            neg+=fraction(verts(keys[i]),0)*max(-y,0)/(1+p)**n
        clip+=(fee-alt)*factor(n)
    assert U*total==Q(o['charges']['8..11'][1]) and U*discount==Q(t['improvement']['8..11'])
    common=medium+clip
    assert 0<common and neg>0
    print('finite supplement used',full,'nonnegative subtotal',floor9(common),'additional exact negative placements',floor9(neg))
    for name,gain in [('simple + clip',elementary+common),('simple + signed',elementary+common+neg),
                      ('nested + signed',nested_gain+short+common+neg),('nested + six + signed',nested_gain+short+six+common+neg)]:
        e,q,ep,slack=price(prior,gain)
        print(name,'gain floor µ',floor9(gain),'room µ',float(e),'threshold ~',float(q),'target',ep,'spin slack µ',float(slack))
    print('PASS alternative credits, 3 damaged branch controls rejected')
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('tag',nargs='?',default='best6')
    parser.add_argument('--with-finite',action='store_true')
    o=parser.parse_args()
    assert o.tag.isalnum()
    main(o.tag,o.with_finite)
