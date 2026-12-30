"""Numerical budget for the polymer gas. No general branching bound is assumed."""
import argparse
import numpy as np
from simple import counts,bound,direct,decompose
from walk_tail import inserts,gauges
from path import build,blocks


def polygons(maxlen):
    """Enumerate each translation class once. Start east from the lowest leftmost vertex."""
    dirs=[(-1,0),(0,-1),(1,0),(0,1)]
    seen={(0,0),(1,0)}
    steps=[2]
    def visit(x,y):
        if y==1 and x==0 and len(steps)>=3:
            ds=steps+[1]
            yield [(ds[k-1]^2,t) for k,t in enumerate(ds)]
        for j,(dx,dy) in enumerate(dirs):
            xx,yy=x+dx,y+dy
            if yy<0 or (yy==0 and xx<0) or (xx,yy) in seen:continue
            if abs(xx)+yy+1+len(steps)>maxlen:continue
            steps.append(j);seen.add((xx,yy))
            yield from visit(xx,yy)
            steps.pop();seen.remove((xx,yy))
    yield from visit(1,0)


def small(out,maxlen):
    tally=np.zeros((maxlen+1,4))
    for seq in polygons(maxlen):
        norm,energy=direct(seq,out)
        n=len(seq)
        tally[n]+=[1,n*abs(norm-1),energy,abs(energy)]
    print('n, polygon count, rooted norm, derivative, absolute derivative')
    for n in range(4,maxlen+1,2):
        print(n,*tally[n])
    assert list(tally[4::2,0])==[1,2,7,28,124,588,2938,15268,81826][:len(tally[4::2,0])]
    return tally


def evaluate(g,v,k0=14,limit=42):
    T=blocks(v)
    A,B=inserts(v,T,g)
    out=decompose(T,A,B,js)
    tab=counts(limit)
    der,nor=bound(out,tab,limit)
    short=small(out,k0)
    d=len(v.edge)
    # Bethe gauges to bound the infinite remainder. Use all virtual sectors.
    L,C,k=gauges(T,.145)
    t=np.sqrt(3*k)
    c1=2*np.sqrt(3*d*sum(np.sum((C[a]@Y@L[b^2])**2) for (a,b),Y in A.items()))
    c2=2*np.sqrt(9*d*sum(np.sum((C[a]@Y@L[c^2])**2) for (a,b,c),Y in B.items()))
    print('infinite remainder constants',t,c1,c2)
    assert t<.9
    n=np.arange(k0+1)
    j=np.arange(k0+2,limit+1,2)
    H=v.base_energy(g)+1.5
    mid=H+sum(short[:,2])
    print('shifted g=',g,'tree',H,'including signed simple activities',mid,'per four spins')
    for q in (.03,.04,.05,.06,.08,.10,.12,.15):
        a=1./(1-q)
        norm=(short[:,1]@a**(n-1)+nor[j]@a**(j-1)
              +4*d*(a*t)**(limit+2)/a/(1-(a*t)**2))
        rad=(short[:,3]@(a**n-1)+der[j]@a**j+
             2*(c1/t+c2/t**2)*(a*t)**(limit+2)/(1-(a*t)**2))
        print('q',q,'simple norm load %.8g energy error %.8g remaining branch budgets %.8g %.8g'%(
             norm,rad,q-norm,-mid-rad),flush=True)
    return short


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('file');p.add_argument('js')
    p.add_argument('--g',type=float,default=.679)
    p.add_argument('--short',type=int,default=14)
    p.add_argument('--limit',type=int,default=42)
    a=p.parse_args()
    js=a.js
    evaluate(a.g,build(a.file,js),a.short,a.limit)
