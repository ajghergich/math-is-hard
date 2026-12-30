"""Compute the strict-price corollary of a successful unbiased reflected run."""
from fractions import Fraction as F
from pathlib import Path
import json,re,sys
assert __debug__
def improve(h,t,d,cross,radii,qs=None):
    unit=10**12
    lo,hi=F(d,unit),F(d+1,unit)
    r=F(cross,unit)
    assert 0<r<1 and 0<t<lo<hi<h and radii and min(radii)>0
    M=2*F(min(radii),unit)*(hi-t)/(h-hi)
    assert M>=1
    T=1+M*M
    if qs is not None:
        assert F(qs,unit)>=2
        T=min(T,F(qs,unit))
    lam=(1-r*r)/T
    assert 0<lam<1 and lam*T<=1-r*r
    b=F(6523,10000)
    price=t+lam*(lo-t)
    g=b/(1-t)
    new=b/(1-price)
    assert t<price<1 and g<new<1
    return M,T,lam,price,g,new

def extract(stdout):
    def one(pat):
        rows=re.findall(pat,stdout)
        assert len(rows)==1,(pat,len(rows))
        return rows[0]
    h,t=map(F,one(r'Square 6523/10000, dimer 1, h (\S+), triplet price (\S+)'))
    assert 'Shared bias' not in stdout and 'Exact character transfer passed.' in stdout
    assert 'Normalized cross norm < 1.' in stdout and 'Reflection whitening passed,' in stdout
    bounds=re.findall(r'Exact units 1e-12 at \((\d+), (-?1)\), radius at most (\d+), reserve at least (\d+)',stdout)
    assert len(bounds)==len(set((i,p) for i,p,x,z in bounds))==stdout.count('Reflected Schur test at spin and parity')
    assert all(int(z)>0 for i,p,x,z in bounds)
    r,d,local=map(int,one(r'Exact units 1e-12, cross norm at most (\d+), effective shift at least (\d+), local reserve at least (\d+)'))
    assert local>0
    sums=re.findall(r'Exact units 1e-12, sum of squared whitening bounds at most (\d+)',stdout)
    assert len(sums)<=1
    qs=int(sums[0]) if sums else None
    ans=improve(h,t,d,r,[int(x) for i,p,x,z in bounds],qs)
    assert stdout.count('{"interval"')==1
    assert json.loads(next(x for x in stdout.splitlines() if x.startswith('{"interval"')))=={'interval':[str(ans[4]),'1']}
    return ans
def main():
    for f in sys.argv[1:]:
        M,T,lam,t,g,new=extract(Path(f).read_text())
        scale=10**9
        print('trace',f,'original',g,'M',M,'T',T)
        print('lambda',lam,'new price',t,'new endpoint',new)
        print('rounded down to 1e-9',F(new*scale//1,scale),'floor numerator',new*scale//1,'gain in billionths',(new-g)*scale//1)
if __name__=='__main__':main()
