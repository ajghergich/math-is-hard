"""Improve long bowties with direct block norms and long theta graphs with fixed loops."""
from context import *
import inspect
from functools import lru_cache
from itertools import product
from collections import Counter
from types import SimpleNamespace
report('pricing',digest(T/'price.py'),digest(T/'context.py'))
cache=tables()
assert digest(T/"blocks.npz")=="69078543af44ea810709c2ff7a7155de6090bbf4df37997f797b97a166dd7173"
import theta_generic as gen, theta_matched as mat, theta_group as group, bowties as bow
from geometry import continuations, core_pairs, edge_set
assert all(mod.A==b for mod in (gen,mat,group,bow))
files=[dest/('junction'+n+'.log') for n in ('012','013','023','123')]
supp.patch(gen,'assign',"txt[-1].startswith('Light exit 0,')","txt[-1]=="+repr('Completed junction '+c.STATE+' '+str(g)))
caps=gen.assign(files)
assert caps[3].shape==(5,5)
for key in ('thetaGeneric','bowtieLong','dumbbell'):
    assert ref['components'][key]==json.loads((dest/(key+'.json')).read_text())
def charge(key):
    return tuple(F(ref['components'][key][s]) for s in ('ordinary','marked'))
def show(k,v):
    print(k,'millionths',*[float(x*10**6) for x in v])
def replacement(k,v):
    old=charge(k)
    assert all(0<x<y for x,y in zip(v,old))
    diff=tuple(y-x for x,y in zip(v,old))
    show(k+' old',old);show(k+' new',v);show(k+' saved',diff)
    return dict(zip(('ordinary','marked'),map(str,v)))
def reject(test,name):
    try:test()
    except (ValueError,AssertionError):
        print('rejected',name)
    else:raise AssertionError('missed '+name)
reject(lambda:gen.assign(files[:-1]),'missing junction')
memory('checked junctions')
def paths():
    p=c.ExactPaths.__new__(c.ExactPaths)
    p.U,p.D=cs.path_tables(c.read_paths(),34)
    p.B=[tuple(Ball(cache['p%d%d'%(s,j)],cache['r%d%d'%(s,j)]) for j in range(3)) for s in range(5)]
    return p
P=paths()
memory('checked spatial paths')
def bowties():
    # These verified constants are from the original G20 run and apply to the same state.
    line='computed junction caps (Fraction(4572477050006841, 2251799813685248), Fraction(2480423041139927, 1125899906842624), Fraction(4893897150480499, 2251799813685248))'
    assert digest(lead/'g20-rank2.log')=='c40217cb60601e3095fb74644ea053298510dee26fc3f635d463af701a3a68e4'
    assert (lead/'g20-rank2.log').read_text().splitlines().count(line)==1
    bow.JUNCTION=(F(4572477050006841,2251799813685248),F(2480423041139927,1125899906842624),F(4893897150480499,2251799813685248))
    supp.patch(bow,'long_long','M,H,W = (F(19,20), F(5,4), F(6,5))','M,H,W = JUNCTION')
    assert bow.long_long(P,10,26)==charge('bowtieLong')
    print('old bowtie price reproduced exactly')
    # Use one Frobenius block in each product, and the spectral bounds on the rest.
    Q=c.ExactPaths.__new__(c.ExactPaths)
    Q.U,Q.D=[None]*26,[None]*26
    L6,L5,J6,E2=map(cs.entries,(cache['f'][6],cache['f'][5],cache['h'][6],cache['cross']))
    for t in range(8,26):
        Q.U[t]=cs.apply(L6,P.U[t-6],t)
        Q.D[t]=pa(cs.apply(L6,P.D[t-6],t),cs.apply(J6,P.U[t-6],t))
        Q.D[t]=pa(Q.D[t],cs.apply(L5,cs.apply(E2,P.U[t-7],t-5),t))
    # The old geometric bound beyond 26 retains ROOTDIM. The new finite sum
    # only pays for the magnetic degeneracy since its radial norm is already Frobenius.
    bow.MAGNETIC=np.nextafter(np.sqrt(c.MULT.astype(float)),np.inf)
    assert all(c.q(x)**2>=int(i) for x,i in zip(bow.MAGNETIC,c.MULT))
    supp.patch(bow,'unconditioned_loop','q(iprod(ROOTDIM,O)), q(iprod(ROOTDIM,D))','q(iprod(MAGNETIC,O)), q(iprod(MAGNETIC,D))')
    supp.patch(bow,'unconditioned_loop','q(iprod(ROOTDIM,H))','q(iprod(MAGNETIC,H))')
    result=bow.long_long(Q,10,26)
    # A separate subset test checks complete products on one ten-edge lobe per port pair.
    for u,z in ((0,1),(0,3),(1,2),(2,3)):
        word=next(x for x in c.rooted_polygons(10) if (x[0],x[-1]^2)==(u,z))
        exact=np.stack([cp.frob_per_matrix(Ball.stack(pair)) for pair in P.radial(word)]).T
        total=np.stack(Q.closed(10,u,z))
        assert np.all(exact<=total)
        def check(s):
            assert np.all(exact<=s)
        reject(lambda:check(total*0),'zero closed path '+str((u,z)))
    memory('checked Frobenius path product subsets')
    return replacement('bowtieLong',result)
def generic():
    # Keep the exact outer tail. Count finite terms for short perimeters separately.
    gen.path_tables=lambda table,cut:(P.U,P.D)
    head=inspect.getsource(gen.generic)
    assert head.count('w+=n*A**(n-1)*no')==head.count('d+=A**n*der')==1
    txt=head.replace('w+=n*A**(n-1)*no',"""ledger[a,b,c]=(n*A**(n-1)*no,A**n*der)
                w+=n*A**(n-1)*no""")
    gen.ledger={}
    exec(txt,gen.__dict__)
    # Keep all far terms including those from perimeter ten as a harmless overpayment.
    inv=gen.generic(*caps,8,10,34,22)
    assert (sum(inv[::2]),sum(inv[1::2]))==charge('thetaGeneric')
    print('old theta price reproduced exactly')
    assert tuple(sum(row[i] for row in gen.ledger.values()) for i in range(2))==inv[:2]
    for p in (10,12,14,16):
        show('old finite shorter pair '+str(p),[sum(x[i] for (l,m,n),x in gen.ledger.items() if l+m==p) for i in range(2)])
    show('far contributions',[sum(inv[2+i::2]) for i in range(2)])
    def factor(l,m,n):
        return 6 if l==n else 2 if l==m or m==n else 1
    assert (factor(5,5,5),factor(4,6,6),factor(6,6,8),factor(3,5,7))==(6,2,2,1)
    allc=[sum(inv[2+i::2])+sum(x[i]/factor(l,m,n) for (l,m,n),x in gen.ledger.items() if l+m>10) for i in range(2)]
    show('residual with ties and all far',allc)
    memory('generic')
    return allc
def matched():
    # Use the exact verified row caps per word. Split a longer marked word
    # into two six-transfer blocks and the single crossing bond.
    wordrows={tuple(i^2 for i in word):cache['words'][t] for t,(word,_) in enumerate(sum(cp.rows(6),[]))}
    assert len(wordrows)==len(cache['words'])
    @lru_cache(None)
    def factors(word):
        if len(word)<=7:
            h=wordrows[word]
            return h[:,0],h[:,1]
        U,D=factors(word[:7])
        X,Y=factors(word[6:])
        Z=wordrows[word[5:8]][:,4]
        return pm(U,X),pa(pa(pm(U,Y),pm(D,X)),pm(pm(factors(word[:6])[0],Z),factors(word[7:])[0]))
    K=mat.Primitive(P,caps)
    @lru_cache(None)
    def direct(word,mark=False):
        return tuple(c.q(x) for x in factors(word)[int(mark)])
    for w in ((0,1,0,1,2),(0,0,0,1,1,2,2,2),(0,0,0,0,1,2,2,2,2,1)):
        for flag in (False,True):
            exact=K.path(w,flag)
            approx=direct(w,flag)
            print('short-path control',w,flag,[float(x) for x in exact],[float(x) for x in approx])
            assert exact[1]<=approx[1] and all(x>0 and y>0 for x,y in zip(exact,approx))
    K.path=direct
    allcases=tuple(group.configurations(10))
    assert len(allcases)==3062 and len(set(allcases))==3062
    directmax=20
    count=Counter()
    def control():
        trips=Counter()
        for a,z,point,ban in core_pairs(10):
            for w in continuations(a,z,point,ban,0,directmax-10):
                item=(a,z,point,ban,w[0],w[-1])
                trips[item]+=1
                count[10+len(w)]+=1
        return trips
    tuples=control()
    assert sum(cnt for m,cnt in count.items() if m<=16)==22
    print('direct matched census',count)
    def coverage(rows):
        assert set(tuples)<=set(rows)
    coverage(allcases)
    reject(lambda:coverage(set(allcases)-{next(iter(tuples))}),'missing perimeter-ten port assignment')
    total=[F(0),F(0)]
    for idx,item in enumerate(allcases):
        X,Y,k=mat.prices(K,item,10,26,directmax)
        assert k==tuples[item]
        total[0]+=X
        total[1]+=Y
        if idx%500==0:memory('matched configs '+str(idx))
    show('perimeter ten matched',total)
    return total
if __name__=='__main__':
    note={'bowtieLong':bowties()}
    dump(T/'bowtie.json',note)
    residual=generic()
    exact=matched()
    note['thetaGeneric']=replacement('thetaGeneric',[x+y for x,y in zip(residual,exact)])
    dump(T/'new.json',note)
    memory('passed two-family check')
