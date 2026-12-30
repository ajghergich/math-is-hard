"""Check the G20 arithmetic and the proposed compile-time changes."""
from stream20 import (LIMIT,STAT,SPECS,record,validate_stats,source,exact,
                       local_source,split,sha,PARENT,digest,Thin,model)
from fractions import Fraction as Q
from collections import Counter
from math import isfinite
import symtable

def ten(k):return Q(10)**k
def rho(l):return Q(l+4,2**51)
def tiny(l):return 4*(l+1)*ten(-300)
def reject(fn):
    try:fn()
    except AssertionError:return
    raise RuntimeError('bad control accepted')

def static():
    code=source(dict(js='01110210',g='3389/5000'))
    assert digest(code)=='d2b757699f52de3b47fac5eca99dbe97bf332b6a79cc2b3df98d724c237bad56'
    assert digest(local_source())=='aa48340859f9c6be31d3026c73cfa6c6196cc4d40f9e23621ca0b8e16ef4466d'
    for name,s in SPECS.items():
        q=dict(js=s[1],g=s[2])
        e=exact(q)
        assert source(q)==code
        assert 'if i>j:return {(b,a):v for (a,b),v in moved(j,i).items()}' in e
        if name=='g20':
            assert digest(e)=='501c5e19d120f2c9e3f55a903472e992596ca75e60a5d97b4d761d2e56540b7e'
            assert 'len(zero)==116' in e and 'range(400)' in e and 'Q(3389,5000)' in e
    assert code.count('q[0]-r[0]')==2
    assert '3e-10*np.trace(G)*np.trace(D)+1e-180' in code
    assert 'e0=x*h+r*y+r*h+1e-100' in code
    for name,ceiling in LIMIT.items():
        assert code.count("guard_test('"+name+"'")==1
        for x in [ceiling,-1,float('inf'),float('nan')]:reject(lambda:record(name,x))
    for name,x in [('input',1),('rows',33220),('columns',116),('proposal',10),('difference',1)]:record(name,x)
    for _ in range(6):record('factor',3)
    validate_stats(STAT,9)
    reject(lambda:validate_stats(dict(STAT,rows=(33221,1)),9))
    reject(lambda:validate_stats(dict(STAT,factor=(1,5)),9))
    u,v=Q(2)**-538,Q(2)**509
    assert u*v==Q(2)**-29 and u*u<Q(2)**-1075
    assert float(u)*float(u)==0 and isfinite(float(v)*float(v))
    reject(lambda:record('proposal',2**511))
    reject(lambda:record('factor',2**509))
    print('PASS exact transpose, dimensions, six Grid guards, counterexample, damaged counts')

def arithmetic():
    m,n=116,33220
    H=[j-i for j in map(int,SPECS['g20'][1]) for i in range(2*j+1)]
    p=Counter(x-y for x in H for y in H)
    assert list(map(p.get,range(-4,5)))==[1,10,41,90,116,90,41,10,1]
    assert max(p.values())==m and sum(t*t for t in p.values())==n
    blocks=[p[x]*p[y]*p[-x-y] for x in p for y in p if -x-y in p]
    total=sum(blocks)
    assert total==10_895_054 and len(blocks)==61 and max(blocks)==m**3
    cap=2**24
    u=Q(1,2**53)
    assert total<cap and n*m<2000**2<cap and tiny(cap)<ten(-290)
    assert (1+rho(cap))*(1+u)**3<(1+ten(-8))**2
    assert (1-rho(cap))*(1-u)**3>(1-ten(-8))**2
    print('PASS sectors',len(blocks),'trivalent entries',total,'largest Gram',n,m)
    assert (1+u)**32*7-7<ten(-13)
    assert (6*10**5)**2<2**40 and 2**20*Q(1,2**234)*20<Q(1,2**200)
    a=7
    c=3+2*24
    assert 100*(1+rho(20))*u*c*a+10*rho(20)*c*a<ten(-10)
    ordinary=rho(6400)*a*a+2*a*ten(-13)+6*rho(m)*a*a+ten(-12)
    assert ordinary<4*ten(-10)
    assert ordinary+10*ten(-13)<10**0*ten(-9)
    marked=rho(6400)*a*a*c+a*ten(-10)+a*c*ten(-13)+6*rho(m)*a*a*c+ten(-11)
    assert marked<4*ten(-8)
    assert 10*((1+rho(total))*(1+rho(61))-1)*147**2+10*147*2*4*ten(-8)+ten(-5)<Q(2,1000)
    for h,allow in [(2,4*ten(-11)),(3,2*ten(-9))]:
        assert (1+rho(m**h))*(1+rho(61))<1+allow
    print('PASS local and join budgets, square-norm reserve 0.002')
    P,T,U,D=101,1010000,2*10**8,3*10**14
    assert (1+u)**2*100/(1-ten(-8))+ten(-138)<P
    assert (1+u)**2*10**6/(1-ten(-8))+ten(-138)<T
    assert P*T*(1+rho(m))+1<U
    assert (1+u)*(P+U*T*(1+rho(m)))+1<D
    S=10**29
    assert D**2<S
    assert m*tiny(n)<ten(-285)
    assert m*tiny(n)*(1+rho(m))+tiny(m)<ten(-285)
    assert (1+rho(n))*(1+rho(m))<1+2*ten(-11)
    assert (1+rho(n))**2*(1+rho(m*m))<1+4*ten(-11)
    assert (2*(1+rho(n))*S*ten(-285)+ten(-570))*(1+rho(m*m))+tiny(m*m)<ten(-250)
    assert 2*(1+2*ten(-11))*S*ten(-285)+ten(-570)+4*ten(-300)*(1+2*S)<ten(-250)
    assert (1-u)**12*(1-4*ten(-11)+3*ten(-10)*(1-2*ten(-11))**2)>1
    assert (1-u)**12*ten(-180)>4*ten(-250)
    assert 2000*(tiny(m)+ten(-300))<ten(-285)
    assert 100*ten(-140)*10**18<ten(-119)
    assert 20*P*Q(1,2**400)+ten(-119)<ten(-114)
    assert (1-u)**10*ten(-100)>ten(-114)
    limit=5*10**17
    assert 9*U**2*(1+ten(-8))**3<limit
    assert (9*D*P+10*P**2+5*ten(-11)*(P**2+9*U*T*P))*(1+ten(-4))<limit
    assert 4*ten(-119)*limit<ten(-99)
    assert 81*U**2*8<10**20
    assert 10**40*7**3*100000*1000*8*32<10**60
    assert 27**2*9*16*8**2*m**3*100<2**60
    assert 2**60*ten(-300)*10**60<ten(-200)
    assert 10**60*Q(1,2**400)+ten(-99)+ten(-200)<ten(-50)
    assert 147*((1+rho(8**2*m**2))*(1+rho(m))**100*(1+rho(27**2*9*5))-1)<8*ten(-8)
    print('PASS 33220-row Gram reserve, additive floors, retained 8 by 8 tiles')

def chunkcheck():
    import numpy as np
    import boost
    for fn,width in [(split,8),(boost.split,12)]:
        for n in (1,6,width,width+1,2*width,3*width-1,3*width):
            X,Y=(np.arange(m*n).reshape(-1,2,n)%7-3 for m in (10,14))
            L,R=fn({7:{(2,3):X}},{7:{(3,4):Y}})
            assert len(L)==(n+width-1)//width
            full=X.reshape(10,n)@Y.reshape(14,n).T
            partial=sum(A[2,3].reshape(10,-1)@R[key][3,4].reshape(14,-1).T for key,A in L.items())
            assert np.array_equal(full,partial) and all(T[2,3].shape[-1]<=width for T in L.values())
            if n>width:
                j=next(iter(R))
                bad=partial-L[j][2,3].reshape(10,-1)@R[j][3,4].reshape(14,-1).T
                assert not np.array_equal(full,bad)
    print('PASS integer reconstruction of 8 and 12 column groups, missing group rejected')
if __name__=='__main__':static();arithmetic();chunkcheck()
