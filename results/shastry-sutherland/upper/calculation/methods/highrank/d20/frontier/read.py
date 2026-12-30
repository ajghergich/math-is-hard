"""Reconcile exact finite improvements to the original G20 best6 ledger."""
from pathlib import Path
from types import FunctionType
from fractions import Fraction as Q
import sys,copy
F=Path(__file__).resolve().parent
sys.path.insert(0,str(F.parent))
import cfinal_credit as b0,cfinal_short as s
from cfinal_credit import H,P,sha,decode,pinned,sign,verts,floor9,rejected,b,U,p,L
if not __debug__:raise RuntimeError('assertions required')
CHAIN='1f5fb93a08c9a7d33fcba3bea39e8231f3276fdb728afa5a4af55d6c49aed05d'
PORT='bf81480f8a962d0e63897d856493d33c85f50dc126e58c6a0d76b6c6efebab66'
BASIC='e6ee84d8f3b27f83e3982c4cbc23b8e1a756319839241d6318b29b9f96a1d37f'
SMALL={'paths':'1ea2c18fce8d37e426982bff5c246ce9208d40846d18219a25ad686c7ae15a09','ports':'0baa2842d1cd7373b5a16c5963c1972c68590b75ae798d67be42c7257571723d'}
def check(old,new,small,method,extra):
    assert small['option']==method and old['keys_digest']==small['keys']==b0.KEYS
    assert all(new[k]==old[k] for k in old if k not in ('parts','replacement'))
    assert set(new)==set(old) and set(new['parts'])==set(old['parts'])
    names=['probe.py','paths.py','price.py','cap.py','eval.py']
    expected=dict(old=b0.NEW,limit=17,length=6,mode='twirl',chain=CHAIN)
    if extra:
        names+=['ports.py','seam.py','openports.py']
        expected.update(ports=PORT)
    assert new['replacement']==dict(expected,source={n:sha(F/n) for n in names})
    for a,z in [(old['small'],small['items'])]+[(old['parts'][k],new['parts'][k]) for k in old['parts']]:
        assert len(a)==len(z) and all(len(x)==3 for x in z)
        for (n,x,y),(k,r,t) in zip(a,z):
            assert all(type(u)==int for u in (n,x,y,k,r,t))
            assert n==k and 0<=r<=x and 0<=t<=y
            if n:assert r>0 and t>0
            else:assert r==t==0

def check_bad(old,new,small,method,extra):
    for j in range(6):
        x=copy.deepcopy(new);y=copy.deepcopy(small)
        if j==0:x['parts']['4'][0][0]-=1
        if j==1:x['parts']['4'][1][2]=-1
        if j==2:x['replacement']['old']='bad'
        if j==3:y['items'][8][2]=0
        if j==4:y['keys']='bad'
        if j==5:y['items'].pop()
        rejected(check,old,x,y,method,extra)
def compute(method='paths',extra=None,tag='best6'):
    assert sha(H/'cfinal_credit.py')=='436e93cdaa296c62071bde5d513762b5eabc756669207bec2f81f89648b9dbdb'
    assert sha(H/'cfinal_short.py')=='a11ea8d345fb6c38562c6f28da4a60751f93dfc174103bff6ef032ae6201b7e8'
    assert sha(F/'short.py')=='150411614d5dc2c9e56ef23d2483eb00379ef6f5c59ce2299d9af8d0cd32a602'
    assert sha(F/'chain6.jsonl')==CHAIN
    if extra or method=='ports':
        assert sha(F/'ports6.jsonl')==PORT
        assert sha(F/'seam.py')=='708a498bee47a49737287e13373c5613f957bfa6f910ec58849953f07962deb1'
        assert sha(F/'ports.py')=='544aed4fb3a6a2b5bfbe5cb0a8e7626ccacb3c3b8ef693cc7b62fe0ffbe63a72'
    print('reading',method,'with added medium contacts',bool(extra))
    baseline=decode(pinned(H/'finite-cuts17.json',b0.OLD))
    old=decode(pinned(H/'cfinal1.json',b0.NEW))
    b0.checks(baseline,old)
    new=decode(pinned(F/'ports17.json',extra)) if extra else decode(pinned(F/'full17.json',BASIC))
    small=decode(pinned(F/('short-'+method+'.json'),SMALL[method]))
    check(old,new,small,method,extra)
    check_bad(old,new,small,method,extra)
    keys,orig,paid,upper=sign.data()
    assert orig==baseline['small']
    o,t,affine,prior,factor=b0.bind(tag)
    def short(i,q):
        n,a,y=q
        assert n==len(verts(keys[i]))
        return min(Q(y,2**66)*b**n,Q(paid.get(str(i),[1,1])[1]))
    raw=known=fresh=Q()
    for i,(a,c,d) in enumerate(zip(orig,old['small'],small['items'],strict=True)):
        n=a[0]
        raw+=short(i,a)
        gross=short(i,c)
        newprice=short(i,d)
        if i in upper:
            assert n==upper[i][0]
            clip=b**n*max(0,upper[i][1])
            gross=min(gross,clip);newprice=min(newprice,clip)
        assert newprice<=gross
        known+=factor(n)*gross;fresh+=factor(n)*newprice
    assert raw*U==Q(o['charges']['8..11'][1])
    def evaluate(table,factor):
        return sum(Q(z,2**66)*b**n*factor(n) for ar in table['parts'].values() for n,(_,x,z) in enumerate(ar,12))
    flat=lambda n:1
    gross=evaluate(baseline,flat)
    assert gross*U==Q(o['charges']['12..17'][1])
    assert (gross-evaluate(baseline,factor))*U==Q(t['improvement']['12..17'])
    medium=evaluate(old,factor)-evaluate(new,factor)
    print('medium before and after gross µ, gain gross µ',*(floor9(v) for v in [evaluate(old,flat),evaluate(new,flat),evaluate(old,flat)-evaluate(new,flat)]))
    print('post-discount µ medium / small / total additional to cfinal_short --with-finite',floor9(medium),floor9(known-fresh),floor9(medium+known-fresh))
    assert medium*U>20 and known>fresh>0
    for label,increment in [('medium alone',medium),('medium and small',medium+known-fresh)]:
        e,q,ep,slack=b0.price(prior,increment)
        print(label,'standalone against best6',float(e),float(q),ep,float(slack))
    # cfinal_short computes four alternatives starting from the original best6.
    # Add this exact amount to the affine input at its last operation only.
    count=[]
    def combined(prior0,credit):
        assert prior0==prior
        count.append(credit)
        return b0.price(prior,credit+medium+known-fresh)
    print('next four rows use old gain column and NEW room, threshold, target and slack')
    FunctionType(s.main.__code__,dict(vars(s),price=combined))(tag,True)
    assert len(count)==4
    for x in count:
        gain=x+medium+known-fresh
        e,q,ep,slack=b0.price(prior,gain)
        print('combined gain µ',floor9(gain),'room µ',float(e),'threshold ~',float(q),'target',ep,'spin slack µ',float(slack))
    print('PASS 6 damaged ledgers rejected, unchanged ordinary and boundary payments used')
if __name__=='__main__':
    assert sys.argv[1] in SMALL
    compute(sys.argv[1])
