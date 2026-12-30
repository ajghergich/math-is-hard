"""Check physical direction maps and both edited programs without expanding the caps."""
import sys,json,textwrap,numpy as np
import gaps
from ends import orient
from base import P,sha256
from fractions import Fraction as F
import itertools
import turns2
assert __debug__
def test():
    # Rebuild the production and equal-price control programs in one clean interpreter.
    a,h=gaps.inputs(0)
    source=gaps.program(h,False)
    rows=json.loads(gaps.Path(a.table).read_bytes())
    for method,ctrl,stem in [('ends',False,'distinct0'),('ends',True,'common5'),('gap',False,'sev'),('gap',True,'oldgap')]:
        code=orient(h.code,ctrl) if method=='ends' else gaps.program(h,ctrl)
        line,=[s for s in (P/(stem+'.log')).read_text().splitlines() if s.startswith(('gap code ','opposite ends '))]
        assert sha256(code.encode()).hexdigest()==line.split()[-3]
    pair=np.zeros((2,16,16),int)
    for j,(_,x,y,d,*_) in enumerate(rows[8:106],1):pair[d,x,y]=j
    env=dict(np=np,pair=pair,g=np.arange(588),rows=rows)
    exec(textwrap.dedent(source[source.index('  perm={1:'):source.index('  prices=(g,link,bridge)')]),env)
    G,R,pi,pj,ports,dl,quarter=(env[k] for k in 'G R pi pj P dl quarter'.split())
    D=[(-1,0),(0,-1),(1,0),(0,1)]
    def rot(x):return (-x[1],x[0])
    def turn(m):return sum(1<<D.index(rot(t)) for i,t in enumerate(D) if (m>>i)&1)
    S=[(0,0),(1,0),(1,1),(0,1)]
    H=[(0,0),(1,0),(2,0),(2,1),(1,1),(0,1)]
    sites={1:S[:1],4:S,5:S,6:H,7:[(y,x) for x,y in H]}
    for (typ,ms),i in G.items():
        t=13-typ if typ>=6 else typ
        w=max(y for x,y in sites[typ])
        p=[sites[t].index((w-y,x)) for x,y in sites[typ]]+([4] if typ==5 else [])
        v=[turn(ms[p.index(k)]) for k in range(len(ms))]
        assert R[i]==(G[t,tuple(v)],p) and pi[i+99]==R[i][0]+99
    for j,(_,x,y,d,*_) in enumerate(rows[8:106],1):
        f=D.index(rot(D[d+2]))
        l,r=map(turn,(x,y) if f>=2 else (y,x))
        assert pi[j]==pair[f%2,l,r]
    for (i,k,d),j in ports.items():assert pj[j]==ports[R[i][0],R[i][1][k],D.index(rot(D[d]))]
    q=np.arange(len(ports)**2*2,dtype=np.int32).reshape(len(ports),len(ports),2)
    gg=np.arange(588*4).reshape(588,4)
    ll=np.arange(99*2).reshape(99,2)
    gg1,ll1,z=quarter((gg,ll,q))
    assert np.array_equal(gg1,gg[pi][:,[1,0,3,2]]) and np.array_equal(ll1,ll[pi[:99],::-1])
    pairs=0
    for d in (2,3):
        x,y=np.nonzero((dl[:,None]==d)&(dl[None,:]==d-2))
        l,r=(pj[x],pj[y]) if D.index(rot(D[d]))>=2 else (pj[y],pj[x])
        assert np.array_equal(z[x,y],q[l,r,::-1])
        pairs+=len(x)
    assert (len(G),len(ports),pairs)==(489,1088,147968) and (pj[pj]!=np.arange(len(ports))).all()
    print('PASS all group, pair, port and contact maps',len(G),98,len(ports),pairs)
def paths():
    m=np.array([1,2,4,8,3,6,12,5,10,9,11,15],np.int32)
    u=np.array([(int(q)&-int(q)).bit_length()-1 for q in m],np.int32)
    z=-np.array([[3,7],[5,3],[1,9],[8,2],[12,12],[7,13],[8,9],[9,1],[5,12],[6,14],[0,0],[11,22]],np.int32)
    total=0
    for can in itertools.product([False,True],repeat=4):
        out,f,_,H=turns2.fin_dag(1,4,u,m,z,np.array([can]),True)
        a=np.full_like(H,10**7)
        b=np.full(2,10**7)
        def visit(i,mask,path,dirs):
            nonlocal total
            if i==4:
                for j in range(2):
                    if j!=dirs[-1] and not can[-1]:continue
                    v=sum(z[h,k] for h,k in path)
                    b[j]=min(b[j],v)
                    for h,k in path:a[k,h,j]=min(a[k,h,j],v-z[h,k])
                    total+=1
                return
            for k in range(2):
                if i and k!=dirs[-1] and (not can[i-1] or mask>>i):continue
                if (mask>>i)&1:visit(i+1,mask,path,dirs+[k])
                else:
                    for h in np.flatnonzero(u==i):
                        if not mask&m[h]:visit(i+1,mask|m[h],path+[(h,k)],dirs+[k])
        visit(0,0,[],[])
        assert np.array_equal(np.minimum(H,10**7),a) and np.array_equal(f[0],b)
        assert np.array_equal(out,np.column_stack((a[0,:,0],a[1,:,1])))
    assert total==942
    print('PASS insertion channels in all',total,'terminal paths')
if __name__=='__main__':
    test()
    paths()
