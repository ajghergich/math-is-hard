"""Recalculate ordinary prices from a frozen state, with a product bound on four-four pairs."""
import argparse
from itertools import product
from math import sqrt
import gc
import numpy as np
from freeze import g,load,folder,HERE
import checker as c
import dense34 as d
assert c.N==5670 and c.MASS==d.MASS==1.e-7

def put(tab,s,k,v):
    name,ix=c.loc(k)
    assert np.isnan(tab[name][(s,)+ix]) and 0<v<1
    tab[name][(s,)+ix]=v

def contact(T,B,order,i,j,axis):
    a,b=axis+2,axis
    left=order[:2]
    def other(p):return next(q for q in order if q!=p and (q in left)==(p in left))
    if i==15 or j==15:
        p,m=(a,j) if i==15 else (b,i)
        if len(g.legs(m))==2:
            o,=set(g.legs(m))-{p^2}
            gate=c.gate2(T[m],p,o)
            if (p in left)==(o in left):
                return c.big(c.four(B,order,p,gate),4.4*c.MASS)[0],'balanced'
            return c.bend(B,p,other(p),gate),'bend'
        if other(p^2) not in g.legs(m):
            assert len(g.legs(m))==3
            gate=c.rootgate(T[m],m,p)
            h,_=c.big(c.four(B,order,p,gate),0.)
            return sqrt(h*h+5.e-9)+4.4*c.MASS,'root'
        return 1.,'product'
    A=c.arrange(T[i],i,left,a)
    D=c.arrange(T[j],j,left,b)
    if A.shape==D.shape==(g.q,g.q,g.q):
        def ext(m,p):return (p,)+tuple(t for t in order if t in g.legs(m) and t!=p)
        return c.big(c.cross(A,D,ext(i,a),ext(j,b)),4.4*c.MASS)[0],'cross'
    return c.direct(A,D),'small'

def base(Z,s,W,T,sw):
    B=c.assemble(Z,s,W)
    tab=c.arrs()
    for t in sw:
        order=g.ORD[t]
        counts={}
        one={m:c.small(c.arrange(X,m,order[:2])) for m,X in T.items()}
        one[15]=c.big(c.four(B,order),1.01*c.MASS)[0]
        X=c.arrange(T[5],5,order[:2])
        c.wrong(lambda:c.small_test(X@X.T,one[5]**2*.99))
        g.note('sites',t,one,'rejected 1% squared straight reduction')
        for m,u in one.items():put(tab,t,m,u)
        for a,i,j in product(range(2),g.MASKS,g.MASKS):
            if not c.valid(a,i,j):continue
            u,kind=contact(T,B,order,i,j,a)
            v=min(u,float(np.nextafter(one[i]*one[j],np.inf)))
            put(tab,t,(a,i,j),v)
            counts[kind]=counts.get(kind,0)+1
            g.note('contact',t,a,i,j,kind,v)
        assert counts=={'balanced':8,'bend':4,'root':4,'cross':8,'small':64,'product':10},counts
        g.note('coverage',t,counts)
    return tab

def side(Z,s,W,front):
    # Only nonnegative charges through 2 occur after the reflected block lookup.
    # Release unused sectors before taking the largest Gram.
    B=c.assemble(Z,s,W)
    def charge(z):return sum(c.SIGN[i]*z[i] for i in front)
    for z in list(B):
        if charge(z) not in (0,1,2):del B[z]
    H={}
    for h in (2,1,0):
        A=d.maps(B,front,h)
        for z in list(B):
            if charge(z)==h:del B[z]
        H[h]=A@A.T
        del A
    assert not B
    gc.collect()
    g.note('side Grams ready',front)
    return H

def dense(Z,s,W,T,sw):
    vals={}
    for t in sw:
        for front in (g.ORD[t][:2],g.ORD[t][2:]):
            H=side(Z,s,W,front)
            for k,p,m in d.cases(t,front):
                assert (t,k) not in vals and k[1:].count(15)==1
                Y=d.gram34(H,front,p,T[m],m)
                v,n=d.cap(Y)
                del Y
                vals[t,k]=v
                g.note('direct34',t,k,v,n)
            del H
            gc.collect()
    assert len(vals)==8*len(sw)
    return vals

def copy_prices(path,m,sw):
    with np.load(path,allow_pickle=False) as z:
        fields=set(m)
        if 'chart_sha256' not in z.files:
            assert g.sha(path) in ('8295139e6b9250c53565cb5a3547f1a78a4007fb8e92f8bcde1aa4805f90e0a8',
                                   'c8f7c043ec2a0ae0047d109bf86bd5737fd800dc38f686f41815429855e6b986')
            assert m['chart_sha256']=='8af94aa2af10a7a3816789c99dd09c9b797436d8f60a2e3c585c355108f2ae01'
            fields.remove('chart_sha256')
        assert set(z.files)==fields|{'one','horizontal','vertical','one_i','horizontal_i','vertical_i','checked_sweeps'}
        assert len(z.files)==len(set(z.files))
        for k in fields:assert z[k].shape==() and str(z[k])==m[k]
        assert np.array_equal(z['checked_sweeps'],sw)
        t={k:z[k] for k in c.arrs()}
        c.check_arrays(t,sw)
        for k,y in c.to_integer(t).items():
            assert z[k].dtype==np.int64 and np.array_equal(z[k],y)
    return t
def check_output(tab,m,sw,path):
    c.check_arrays(tab,sw)
    wrong={k:v.copy() for k,v in tab.items()}
    wrong['one'][sw[0],5]*=.995
    c.wrong(lambda:c.check_claim(tab,wrong,sw))
    wrong['one'][sw[0],5]=tab['one'][sw[0],5]
    wrong['horizontal'][sw[0],5,3]=np.nan
    c.wrong(lambda:c.check_claim(tab,wrong,sw))
    if path.exists():
        c.check_claim(tab,copy_prices(path,m,sw),sw)
        g.note('verified existing claim',path.name,g.sha(path))
    else:
        with path.open('xb') as f:
            np.savez(f,**tab,**c.to_integer(tab),**m,checked_sweeps=np.array(sw))
        c.check_claim(tab,copy_prices(path,m,sw),sw)
        g.note('saved',path.name,g.sha(path))
def run(a):
    root=folder(a.label)
    g.note('source hashes',g.sha(HERE/'freeze.py'),g.sha(HERE/'check.py'),g.sha(root/'manifest.json'))
    Z,s,W,m=load(root)
    T=g.low(Z,s,W)
    assert max(map(g.norm,T.values()))<1.2
    sw=[0,1]
    if a.part=='base':
        tab=base(Z,s,W,T,sw)
        check_output(tab,m,sw,root/'base.npz')
    elif a.part=='dense':
        tab=copy_prices(root/'base.npz',m,sw)
        vals=dense(Z,s,W,T,sw)
        for (t,k),v in vals.items():
            name,ix=c.loc(k)
            tab[name][(t,)+ix]=min(v,c.val(tab,k,t))
        check_output(tab,m,sw,root/'caps.npz')
    if a.reference:
        ref=copy_prices(a.reference,m,sw)
        c.check_claim(tab,ref,sw)
        c.check_claim(ref,tab,sw)
        g.note('identical prices to',a.reference,'hash',g.sha(a.reference))
    g.note('PASS 22 sites, 196 contacts, rejected missing and decreased caps',a.part)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('label')
    p.add_argument('part',choices=('base','dense'))
    p.add_argument('--reference',type=g.Path)
    run(p.parse_args())
