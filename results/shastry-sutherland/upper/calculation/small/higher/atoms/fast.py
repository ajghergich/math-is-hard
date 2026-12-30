"""Omit one trailing-by-trailing product after a separate Gram check."""
from pathlib import Path
import inspect
from math import sqrt,isfinite
import charged as c
from gridcuts import choose,GIDS
from charged import b,kernel,adapt,digest,sha,record,LocalCaps,separate,charge_bound
from stream20 import bind

def tails(U,V,n2):
    # Entry j encloses the squared norm after the j leading columns
    # (the final j columns in the stored eigensolver order) are removed.
    n=U.shape[1]
    assert n==V.shape[1] and 1<=n<=24
    G=U.T@U
    H=V.T@V
    return tuple(float(n2(G[:k,:k],H[:k,:k])) for k in range(n,0,-1))+(0.,)

def curve(table):
    # The dynamic program proposes how to distribute a fixed total number
    # of retained leading columns among charges.
    assert 0<len(table)<=9
    best=[(0.,())]
    for q,costs in table.items():
        assert all(isfinite(x) and x>=0 for x in costs) and costs[-1]==0
        acc=[(float('inf'),None)]*(len(best)+len(costs)-1)
        for i,(prev,which) in enumerate(best):
            for j,cost in enumerate(costs):
                if prev+cost<acc[i+j][0]:acc[i+j]=prev+cost,which+((q,j),)
        best=acc
    return table,[(1.00001*sqrt(w),dict(u)) for w,u in best]

def bound(A,x):
    tab,_=A
    assert set(x)==set(tab) and all(type(j)==int and 0<=j<len(tab[q]) for q,j in x.items())
    return 1.00001*sqrt(sum(tab[q][j] for q,j in x.items()))

def plan(A,B,f,err):
    assert 0<f<100 and 0<=err<1e100
    a,b=A[1],B[1]
    n,m=len(a)-1,len(b)-1
    cap=.20*err
    gain=0
    X,Y=a[-1][1],b[-1][1]
    for i,(u,x) in enumerate(a[:-1]):
        if (n-i)*m<=gain:break
        for j,(v,y) in enumerate(b[:-1]):
            if (n-i)*(m-j)<=gain:break
            if 1.0001*f*u*v<=cap:
                gain=(n-i)*(m-j)
                X,Y=x,y
                break
    if gain<n*m*.08:
        X,Y=a[-1][1],b[-1][1]
        gain=0
    allowance=1.0001*f*bound(A,X)*bound(B,Y)
    assert allowance<=cap or gain==0
    assert gain==(n-sum(X.values()))*(m-sum(Y.values()))
    return X,Y,n*m,gain,allowance

def spans(start,end):
    for j in range(start,end,8):yield j,min(end,j+8)

def rectangles(n,m,head_x,head_y):
    assert 0<=head_x<=n<=24 and 0<=head_y<=m<=24
    i=n-head_x
    j=m-head_y
    if not i or not j:
        parts=[(0,n,0,m)]
    else:
        # X-leading by all Y, plus X-trailing by Y-leading.
        parts=[(i,n,0,m),(0,i,j,m)]
    for x0,x1,y0,y1 in parts:
        for a,u in spans(x0,x1):
            for b,v in spans(y0,y1):yield a,u,b,v

def jobs(L,R,N,M,x,y):
    assert L.keys()==R.keys()==x.keys() and N.keys()==M.keys()==y.keys()
    def columns(A,B):
        n=next(iter(A.values())).shape[-1]
        assert 1<=n<=24 and all(t.shape[-1]==n for t in (*A.values(),*B.values()))
        return n
    def cut(T,i,j):
        assert 1<=j-i<=8
        return {k:v[...,i:j] for k,v in T.items()}
    for q in L:
        n=columns(L[q],R[q])
        for r in N:
            m=columns(N[r],M[r])
            used=0
            for i,j,k,l in rectangles(n,m,x[q],y[r]):
                used+=(j-i)*(l-k)
                yield q-r,cut(L[q],i,j),cut(R[q],i,j),cut(N[r],k,l),cut(M[r],k,l)
            assert used==n*m-(n-x[q])*(m-y[r])

def source(m):
    s=c.source(m)
    def edit(a,z):
        nonlocal s
        s=adapt.fix(s,a,z)
    edit('        pieces={}\n','        pieces={}\n        tails0={}\n')
    edit('          separate(pieces,L,M,P,R,U,V,dif,n2)','''          separate(pieces,L,M,P,R,U,V,dif,n2)
          tails0[q]=tails(U,V,n2)''')
    edit('1.00001*5e-11*(rt+x*y))\n','1.00001*5e-11*(rt+x*y)),curve(tails0)\n')
    edit('m0,lp=half0','m0,lp,lcurve=half0')
    edit('m1,rp=half0','m1,rp,rcurve=half0')
    a=s.index('        val=0.\n        L,R=split(L,R)')
    cut=s.index('            if not F or not G:continue',a)
    before=s.index('        f=cap4(e0)',cut)
    after=s.index('        err=min(tight,coarse)',before)
    block=s[cut:before]
    block=adapt.fix(block,'apply0(F,G,q[0]-r[0],','apply0(F,G,pair_diff,',2)
    s=s[:a]+s[before:after]+'''        val=0.
        Xcut,Ycut,total,skip,fee=plan(lcurve,rcurve,f,min(tight,coarse))
        stats[0]+=total
        stats[1]+=skip
        stats[2]+=min(tight,coarse)
        stats[3]+=fee
        for pair_diff,LL,RR,NN,MM in jobs(L,R,N,M,Xcut,Ycut):
            F=spokes(LL,MM,J,(0,3))
            G=spokes(RR,NN,J,(1,2))
'''+block+s[after:]
    edit('err=min(tight,coarse)+5e-7*m0*m1+1e-17',
         'err=1.00001*(min(tight,coarse)+fee)+5e-7*m0*m1+1e-17')
    edit('      s0=[None]*5','      stats=[0,0,0.,0.]\n      s0=[None]*5')
    edit('      half0.cache_clear()',"""      print('retained total / skipped / coarse cost / skipped cost',*stats,flush=True)
      half0.cache_clear()""")
    compile(s,'<fast-grid>','exec')
    return s

def meta(label):
    z=c.meta(label)
    z['program']['fast.py']=sha(Path(__file__))
    z['program']['gridcuts.py']=sha(c.HERE/'gridcuts.py')
    z['kernel']=digest(source(z['frozen']))
    return z

def build(label,ranks):
    _,_,m=bind(label)
    e={'memory':kernel.memory,'Thin':b.Thin}
    exec(compile(b.local_source(),'<streamed-blocks>','exec'),e)
    dev=e['Blocks'](b.prepare(label),tuple(map(int,m['js'])))
    env=dict(guard_test=record,separate=separate,charge_bound=charge_bound,
             Caps=LocalCaps(dev),tails=tails,curve=curve,plan=plan,jobs=jobs)
    exec(compile(source(m),'<fast-grid>','exec'),env)
    return env['build'](dev,ranks)

if __name__=='__main__':
    s=adapt.fix(inspect.getsource(c.driver.main),'if i in (3,39):','if i in GIDS:')
    s=adapt.fix(s,'    group=build(label,ranks)','''    for i in ids:
        if i in GIDS:
            center,ring=choose(keys[i])
            print('grid partition',i,center,ring,flush=True)
    group=build(label,ranks)''')
    env=dict(vars(c.driver),meta=meta,build=build,source=source,GIDS=GIDS,choose=choose)
    exec(compile(s,'<fast-worker>','exec'),env)
    env['main']()
