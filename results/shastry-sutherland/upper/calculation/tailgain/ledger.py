"""Reprice dumbbells with explicit short emissions and angular loop norm bounds."""
from context import *
from itertools import combinations
from collections import Counter
import ast
cache=tables()
assert digest(T/'blocks.npz')=='69078543af44ea810709c2ff7a7155de6090bbf4df37997f797b97a166dd7173'
import dumbbells as d
from common import q,iprod,loop_path,moments,LAMBDA,ceil_float
from mag import hypot_upper
def new_paths():
    U,D=cs.path_tables(c.read_paths(),26)
    Q=c.ExactPaths.__new__(c.ExactPaths)
    Q.U,Q.D=[None]*26,[None]*26
    L6,L5,J6,E2=map(cs.entries,(cache['f'][6],cache['f'][5],cache['h'][6],cache['cross']))
    for t in range(8,26):
        Q.U[t]=cs.apply(L6,U[t-6],t)
        Q.D[t]=pa(cs.apply(L6,D[t-6],t),cs.apply(J6,U[t-6],t))
        Q.D[t]=pa(Q.D[t],cs.apply(L5,cs.apply(E2,U[t-7],t-5),t))
    return Q
def long(Q,u,z,first,linear,bridge):
    m,a,h,J,e,f=bridge
    op={ast.literal_eval(k):np.asarray(v) for k,v in linear.items()}
    assert all(v.shape==(5,) and np.isfinite(v).all() and np.all(v>=0) for v in op.values())
    U=op['ordinary',]
    D=op['site',]
    W=np.asarray([ceil_float(hypot_upper(q(op['spin',k][s]) for k in range(4))) for s in range(5)])
    S=[F(0)]*5
    for n in range(first,27,2):
        X,H,L,R=loop_path(Q,u,z,n)
        o=q(iprod(U,X))
        y=q(iprod(D,X))+q(iprod(U,H))
        y+=sum(q(iprod(op['end',axis,x],vec)) for axis,paths in enumerate([L,R]) for x,vec in paths.items())
        w=q(iprod(W,X))
        S=d.plus(S,[b**n*t for t in (o,n*o,y,w,f*w+e*m*o)])
    O,M,H=([q(j)*x for j,x in zip(c.RADIALDIM,rows)] for rows in moments(27))
    assert all(q(r)**2>=n for r,n in zip(c.RADIALDIM,(26,49,31,9,1)))
    o=d.linear(U,O)
    y=d.linear(D,O)+d.linear(U,H)
    y+=sum(d.linear(op['end',axis,x],[t/l for t,l in zip(O,LAMBDA)])
           for axis,v in enumerate((u,z)) for x in range(4) if x!=v^2)
    w=d.linear(W,O)
    return d.plus(S,[b*t for t in (o,o+d.linear(U,M),y,w,f*w+e*m*o)])
def check_files(files):
    assert len(files)==12 and len(set(files))==12
    seen=set()
    count=Counter()
    for p in files:
        t=json.loads(p.read_text())
        u,z,j=t['legs']
        assert (u,z,j) not in seen and u<z and len({u,z,j})==3
        seen.add((u,z,j))
        assert t['state']==c.STATE and F(t['g'])==g and t['cut']==10
        assert all(len(vals)==4 and all(np.isfinite(x) and x>0 for x in vals) for vals in t['short'].values())
        words={tuple(map(int,w)) for w in t['short']}
        assert words=={w for n in (4,6,8,10) for w in c.rooted_polygons(n) if (w[0],w[-1]^2)==(u,z)}
        count.update(map(len,words))
    assert seen=={(u,z,j) for j in range(4) for u,z in combinations(set(range(4))-{j},2)}
    assert count=={4:8,6:24,8:112,10:560}
    print('explicit lobe assignments',count)
def check_reject(test,label):
    try:test()
    except AssertionError:print('rejected',label)
    else:raise AssertionError(label)
def main():
    report('account',digest(T/'ledger.py'))
    folder=T/'lobes'
    raw=(T/'lobes-full.log').read_text()
    assert raw.splitlines()[-2]=='exit 0' and 'complete all twelve loop-to-connector maps' in raw
    for p in ('context.py','lobes.py','bridge.py'):assert digest(T/p) in raw
    files=sorted(folder.glob('???.json'))
    for path in files+[folder/'bridge.json']:
        assert digest(path) in raw
    check_files(files)
    check_reject(lambda:check_files(files[:-1]),'missing port assignment')
    check_reject(lambda:check_files(files[:-1]+files[:1]),'one duplicated assignment')
    bridge=tuple(map(F,json.loads((folder/'bridge.json').read_text())))
    m,a,h,J,e,f=bridge
    assert min(bridge)>0 and 3*b*m<1
    print('bridge',*[float(x) for x in bridge])
    Q=new_paths()
    rows={n:[[F(0)]*5 for _ in range(4)] for n in [4,6,8,10,12]}
    for file in files:
        t=json.loads(file.read_text())
        u,z,j=t['legs']
        for word,vals in t['short'].items():
            o,y,w,force=map(q,vals)
            n=len(word)
            rows[n][j]=d.plus(rows[n][j],[b**n*v for v in [o,n*o,y,w,min(force,f*w+e*m*o)]])
        rows[12][j]=d.plus(rows[12][j],long(Q,u,z,12,t['linear'],bridge))
    other=[[F(0)]*5 for _ in range(4)]
    for n in [6,8,10,12]:
        other=[d.plus(x,y) for x,y in zip(other,rows[n])]
        total=d.account(rows[4],other,bridge)
        print('dumbbell cumulative millionths',n,*[float(x*10**6) for x in total])
    old=ref['components']['dumbbell']
    changed={k:str(v) for k,v in zip(('ordinary','marked'),total)}
    diff={k:str(F(old[k])-F(v)) for k,v in changed.items()}
    print('dumbbell saving millionths',*[float(F(x)*10**6) for x in diff.values()])
    assert all(F(x)>0 for x in diff.values()) and all(F(x)>0 for x in changed.values())
    dump(T/'dumbbell.json',dict(dumbbell=changed))
    memory('completed dumbbell replacement')
if __name__=='__main__':main()
