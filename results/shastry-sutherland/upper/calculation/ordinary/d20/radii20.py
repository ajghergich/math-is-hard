"""Check the numerical allowances in PROOF.md with exact rational arithmetic."""
from fractions import Fraction as F
from math import isqrt

if not __debug__:raise RuntimeError('Enable assertions')
def root(x):
    d=10**30
    t=F(isqrt(x.numerator*d*d//x.denominator)+1,d)
    assert t*t>x
    return t
def r(n):return F(n+4,1<<51)
def strict(v,u,tag):
    assert isinstance(v,F) and v<F(u),(tag,v,u)
    print(tag,format(float(v),'.7g'),'<',u)
def check():
    mass=F('1.25e-6')
    h=F('2.501')
    a=F('36.01')
    raw=(r(6400)+F('2.1e-14'))*a
    strict(raw,'1.1e-10','partial trace')
    W=F('30.01')
    U=(2*r(116)*11*W+F('1.11e-12')+h*(11*F('5e-16')+F('2e-14'))+
       r(49)*F('7.01')*W+F('1e-13')+r(116)*W)
    strict(U,'5e-11','projected wire')
    E=h**4*F('1.1e-10')+4*h**3*a*F('5e-11')
    strict(E,'1.18e-7','pre-reflection tensor')
    Eout=2*root(F(17))*(E+3*F('5e-14')*a*h**4)+F('1e-11')+F('1e-7')*(h/1000)**2
    strict(Eout,mass,'both signs and every spin')
    lo,hi=F('1.501'),F('4.244')
    assert 2*F('3.0001')**2<hi*hi
    strict(2*lo+mass,'3.01','low-low multiplier')
    strict(hi+lo+mass,'5.75','high-low multiplier')
    strict(2*hi+mass,'8.5','high-high multiplier')
    strict(r(49**2)*lo**2+F('1e-12'),'1e-11','low Gram')
    strict(F('1.2e-10')*hi**2+F('1e-10'),'6e-9','root square')
    strict((r(27*4852)+r(729))*(lo*hi)**2+F('2e-10'),'1.2e-8','bend square')
    row=F('5e-14')
    strict(F('4e-15')+r(81),row,'angular dot')
    exchange=9*17*row+F('1e-12')
    strict(exchange,'1.1e-11','recoupling')
    dense=(3*F('1.1e-11')+3*r(4852)+F('1e-12'))*(lo*hi)**2+F('1e-10')
    strict(dense,'1.8e-8','dense square')
    strict((F('1.1e-11')+r(27)+F('1e-12'))*lo**2,'1e-10','cross norm')
    strict(r(4852)*(2*F('3.101')**2+F('12.01')**2)+F('5.1e-10'),'2e-9','factor comparison')
    strict(r(4852)*F('3.101')**2+F('2e-12'),'1e-10','diagonal remainder')
    strict((row+r(27)+r(5)+F('2e-15'))*F('20.01')*100**2+F('1e-12'),'2e-8','scaled overlap')
    strict(r(4906)*(F('40.01')**2+F('72.01')**2)+F('1.01e-8'),'3e-8','final shifted Gram')
    strict(root(1-F('2e-6')+F('3e-8'))+F('2e-8'),1,'overlap threshold')
if __name__=='__main__':
    check()
    try:strict(F('6.2e-6'),'6.1e-6','broken reserve')
    except AssertionError:print('PASS rational allowance inequalities and rejected an inadequate reserve')
    else:raise AssertionError('bad control')
