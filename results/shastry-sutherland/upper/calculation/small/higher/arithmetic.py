"""Check rational error allowances for dimensions 12 through 17."""
from fractions import Fraction as Q
from math import isfinite
from run import SPECS,meta,bind
from kernel import test,LIMIT
import boost
def ten(k):return Q(10)**k
def rho(n):return Q(n+4,2**51)
def floor_error(n):return 4*(n+1)*ten(-300)

def guards():
    for label in SPECS:
        b=meta(label)
        z=boost.meta(label)
        assert b['kernel']=='d488a7034acb9673678d4345a54e7f32a495e2c5ea1c61c582f98da4199fbc13'
        assert z['kernel']!=b['kernel']
        for key in LIMIT:
            assert boost.source(bind(label)[2]).count("guard_test('"+key+"'")==1
    u,v=Q(2)**-538,Q(2)**509
    assert u*v==Q(2)**-29 and u*u<Q(2)**-1075
    assert float(u)*float(u)==0 and isfinite(float(v)*float(v))
    for k,d in LIMIT.items():
        test(k,d/2)
        for x in [d,float('inf'),float('nan'),-1]:
            try:test(k,x)
            except AssertionError:continue
            raise AssertionError(('accepted',k,x))
    assert LIMIT['proposal']<2**511 and LIMIT['factor']<2**509
    print('PASS underflow counterexample excluded and six threshold controls')

def arithmetic():
    m,n=83,17011
    u=Q(1,2**53)
    cap=2**24
    assert n==83**2+2*(64**2+30**2+8**2+1)
    assert m*n<1200**2 and 61*m**3<2**26
    for vec in ([9,36,54,36,9],[16,56,81,56,16],[1,8,30,64,83,64,30,8,1]):
        q=len(vec)//2
        blocks=[i*j*vec[3*q-a-b] for a,i in enumerate(vec) for b,j in enumerate(vec)
                if 0<=3*q-a-b<=2*q]
        assert sum(blocks)<=4_025_309 and max(blocks)<=83**3 and len(blocks)<=61
    assert floor_error(cap)<ten(-290)
    assert (1+rho(cap))*(1+u)**3<(1+ten(-8))**2
    assert (1-rho(cap))*(1-u)**3>(1-ten(-8))**2
    assert 4*ten(-290)<ten(-280)
    print('PASS 17-dimensional norm lengths and 61 distinct trivalent sectors')

    # The exact operator caps here use integral majorants.
    assert (1+u)**32*7-7<ten(-13)
    assert rho(16*17**2)*7**2<11*ten(-11)
    ordinary=rho(16*17**2)*7**2+7*2*ten(-13)+6*rho(83)*7**2+ten(-12)
    assert ordinary<4*ten(-10)
    assert 7*27<190
    marked=rho(16*17**2)*7*190+7*ten(-10)+190*ten(-13)+6*rho(83)*7*190+ten(-11)
    assert marked<4*ten(-8)
    for h,limit in ((2,4*ten(-11)),(3,2*ten(-9))):
        assert (1+rho(m**h))*(1+rho(61))<1+limit
    # Charge each squared subtraction as one sum over its nonzero entries.
    reserve=10*((1+rho(4_025_309))*(1+rho(61))-1)*147**2
    assert reserve+10*147*2*4*ten(-8)+ten(-5)<Q(2,1000)
    print('PASS dot lengths, site allowances, projected norm subtraction reserve')

    P,T,U,D=101,1010000,2*10**8,3*10**14
    assert (1+u)**2*100/(1-ten(-8))+ten(-138)<P
    assert (1+u)**2*10**6/(1-ten(-8))+ten(-138)<T
    assert P*T*(1+rho(m))+1<U
    assert (1+u)*(P+U*T*(1+rho(m)))+1<D
    assert D**2<10**29
    assert m*floor_error(n)<ten(-285)
    assert m*floor_error(n)*(1+rho(m))+floor_error(m)<ten(-285)
    assert (1+rho(n))*(1+rho(m))<1+ten(-11)
    assert (1+rho(n))**2*(1+rho(m*m))<1+2*ten(-11)
    S=10**29
    assert (2*(1+rho(n))*S*ten(-285)+ten(-570))*(1+rho(m*m))+floor_error(m*m)<ten(-250)
    assert 2*(1+ten(-11))*S*ten(-285)+ten(-570)+4*ten(-300)*(1+2*S)<ten(-250)
    assert (1-u)**12*(1-2*ten(-11)+3*ten(-10)*(1-ten(-11))**2)>1
    assert (1-u)**12*ten(-180)>4*ten(-250)
    print('PASS 17011-row Gram products, trace products and absolute reserve')

    assert 1200*(floor_error(m)+ten(-300))<ten(-285)
    assert 100*ten(-140)*10**18<ten(-119)
    assert 20*P*Q(1,2**400)+ten(-119)<ten(-114)
    assert (1-u)**10*ten(-100)>ten(-114)
    limit=5*10**17
    assert 9*U**2*(1+ten(-8))**3<limit
    assert (9*D*P+10*P**2+5*ten(-11)*(P**2+9*U*T*P))*(1+ten(-4))<limit
    assert 4*ten(-119)*limit<ten(-99)
    assert 81*U**2*8<10**20
    assert 10**40*7**3*100000*1000*8*32<10**60
    assert 27**2*9*16*12**2*m**3*100<2**60
    assert 2**60*ten(-300)*10**60<ten(-200)
    assert 10**60*Q(1,2**400)+ten(-99)+ten(-200)<ten(-50)
    assert 147*rho(12**2*m**2)<7*ten(-8)
    assert 147*((1+rho(12**2*m**2))*(1+rho(m))**100*(1+rho(27**2*9*5))-1)<8*ten(-8)
    print('PASS nine charges, up to 36 retained factor columns in chunks of 12')

if __name__=='__main__':guards();arithmetic()
