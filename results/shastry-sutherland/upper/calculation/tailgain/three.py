"""Check all three price changes, independent rooted-loop coverage and bridge series."""
import ledger as h
import delta
from context import T,F,cp,c,g,b,ref,sys,json,supp,dump,digest,memory,Ball
from collections import Counter,defaultdict
from functools import lru_cache
import ast
from common import q
def independent_words():
    dirs=((-1,0),(0,-1),(1,0),(0,1))
    root=(0,0)
    seen={root}
    def dfs(p,w):
        x,y=p
        for k,(i,j) in enumerate(dirs):
            r=x+i,y+j
            if r==root:
                if len(w)>=3 and w[0]<(k^2):yield w+(k,)
            elif r not in seen and len(w)+1+abs(r[0])+abs(r[1])<=10:
                seen.add(r)
                yield from dfs(r,w+(k,))
                seen.remove(r)
    return {(w,j) for w in dfs(root,()) for j in range(4) if j not in (w[0],w[-1]^2)}
def check_all():
    files=sorted((T/'lobes').glob('???.json'))
    raw=(T/'lobes-full.log').read_text()
    assert raw.splitlines()[-2]=='exit 0' and raw.count('connector control ')==24
    assert raw.count('force check ')==12 and raw.count('rejected omitted left marked end')==4
    assert all(digest(T/name) in raw for name in ('context.py','lobes.py','bridge.py'))
    assert digest(T/'ledger.py') in (T/'account.log').read_text()
    assert all(digest(path) in raw for path in files+[T/'lobes/bridge.json'])
    data=[json.loads(f.read_text()) for f in files]
    actual=Counter((tuple(map(int,x)),t['legs'][2]) for t in data for x in t['short'])
    expected=Counter(independent_words())
    def coverage(items):
        assert len(expected)==704 and items==expected
    coverage(actual)
    delta.reject(lambda:coverage(actual-Counter({next(iter(expected)):1})),'missing rooted lobe')
    print('independent rooted lobe census',sorted(Counter(len(w) for w,j in expected).items()))
    cache=h.cache
    blocks=[tuple(Ball(cache['p%d%d'%(s,j)],cache['r%d%d'%(s,j)]) for j in range(3)) for s in range(5)]
    # A separate complete-word path estimate against the recorded map bounds.
    @lru_cache(None)
    def norms(w):
        M=[cp.radial_words(B,[(tuple(i^2 for i in w),None)]) for B in blocks]
        return tuple(tuple(q(cp.frob_per_matrix(z[i])[0]) for z in M) for i in (0,1))
    def scalar(a,x):return sum(i*j for i,j in zip(a,x))
    ratio=[F(0)]*3
    square=[]
    for t in data:
        op={ast.literal_eval(k):list(map(q,v)) for k,v in t['linear'].items()}
        U,D=op['ordinary',],op['site',]
        for code,vals in t['short'].items():
            w=tuple(map(int,code))
            X,H=norms(w)
            O=scalar(U,X)
            Y=scalar(D,X)+scalar(U,H)
            Y+=scalar(op['end',0,w[1]],norms(w[1:])[0])
            Y+=scalar(op['end',1,w[-2]^2],norms(w[:-1])[0])
            Z2=sum(scalar(op['spin',k],X)**2 for k in range(4))
            o,y,z,f=map(q,vals)
            assert 0<o<=O and 0<y<=Y and 0<z*z<=Z2
            ratio=[max(v,r) for v,r in zip(ratio,(o/O,y/Y,z*z/Z2))]
            if len(w)==4:square.append((o,y,f))
    print('all 704 direct emissions fit separate linear estimates, max O, D and W squared ratios',list(map(float,ratio)))
    rec,=[row for row in supp.readback(T.parent/'allow/first-g20/bridges.log') if row['stage']=='certified square bridge constants']
    for col,tag in zip(zip(*square),('ordinary_lobe','derivative_lobe','marked_end')):
        assert abs(max(col)-q(rec[tag]))<F(1,10**6)
    print('square maxima near original bridge check',*[float(max(col)) for col in zip(*square)])
    return data
def independent_sum(data):
    bridge=tuple(map(F,json.loads((T/'lobes/bridge.json').read_text())))
    m,site,bond,J,e,f=bridge
    walk=h.new_paths()
    caps=defaultdict(lambda:[F(0)]*5)
    for t in data:
        u,z,j=t['legs']
        for word,vals in t['short'].items():
            n=len(word)
            o,y,w,v=map(q,vals)
            for i,x in enumerate([o,n*o,y,w,min(v,f*w+e*m*o)]):
                caps[j,n>4][i]+=x*b**n
        for k,x in enumerate(h.long(walk,u,z,12,t['linear'],bridge)):
            caps[j,True][k]+=x
    def bound(t):
        return tuple(max(caps[j,t][k] for j in range(4)) for k in range(5))
    def cost(t,u):
        x,p,d,w,v=bound(t)
        y,q,h,z,l=bound(u)
        r=3*m*b
        assert 0<r<1
        ordinary=((p*y+x*q)/(1-r)+x*y*r/(1-r)**2)/b
        marked=(d*y+x*h)/(1-r)+J*w*z+e*x*y
        marked+=3*b*(v*y+x*l)/(1-r)
        marked+=x*y*(3*b*site+9*b*b*bond)/(1-r)**2
        return ordinary,marked
    return tuple(4*x+2*y for x,y in zip(cost(False,True),cost(True,True)))
def main():
    print('combination checker',digest(T/'three.py'))
    base=delta.compare()
    assert base==json.loads((T/'delta.json').read_text())
    delta.check_log('delta.log','passed delta and independent geometry')
    delta.check_log('account.log','completed dumbbell replacement')
    assert digest(T/'dumbbell.json')=='7b056858085c0d3fdfe9a8a0cad5fb916442ab164533ee2d96f1e9bb82659364'
    old=ref['components']
    prices={**json.loads((T/'new.json').read_text()),**json.loads((T/'dumbbell.json').read_text())}
    assert set(prices)=={'bowtieLong','thetaGeneric','dumbbell'}
    keys=('ordinary','marked')
    calculated=independent_sum(check_all())
    def valid(v):
        assert tuple(map(F,v))==calculated
    valid([prices['dumbbell'][k] for k in keys])
    delta.reject(lambda:valid([F(prices['dumbbell'][k])/2 for k in keys]),'underpriced bridge total')
    savings={family:{k:str(F(old[family][k])-F(v[k])) for k in keys} for family,v in prices.items()}
    total={k:str(sum(F(savings[family][k]) for family in prices)) for k in keys}
    assert set(savings)==set(base['saving'])|{'dumbbell'}
    for k in keys:
        assert F(total[k])==F(base['total'][k])+F(savings['dumbbell'][k])>F(67,10**6)
        orig=sum(F(v[k]) for v in old.values())
        new=sum(F(v[k]) for v in {**old,**prices}.values())
        assert orig==new+F(total[k])
        print(k,'millionths old and new rank two',float(10**6*orig),float(10**6*new),'saving',float(10**6*F(total[k])))
    out=dict(state_sha256=ref['state_sha256'],g=ref['g'],b=ref['b'],baseline_sha256=base['baseline_sha256'],
             replacements=prices,saving=savings,total=total)
    if '--write' in sys.argv:dump(T/'three.json',out)
    else:assert json.loads((T/'three.json').read_text())==out
    memory('passed all three adjustments '+digest(T/'three.json'))
if __name__=='__main__':main()
