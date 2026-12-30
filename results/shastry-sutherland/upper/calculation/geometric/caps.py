from pathlib import Path
from fractions import Fraction as F
from math import isqrt,prod
import json,itertools
from collections import defaultdict
R=Path(__file__).resolve().parents[1]
source=R.parent/'sprint6785-20261229'/'candidate'/'run.py'
code=source.read_text()
rows=json.loads((R/'methods/highrank/d20/runs/d20/g20/patched/minimum-fit.json').read_text())
rp=json.loads((R/'g20/row1.json').read_text())
def read_table(rows):
    text=code[code.index('def mixed_bound('):code.index('  def row_ports():',code.index('def mixed_bound('))]
    text+='  return names,ids,singles,ord0,normal,internal,ports,link,centers,J\n'
    h={}
    exec(text,h)
    return h['mixed_bound'](rows,None,None,None,None)
S=1<<60;U=S*S
names,ids,singles,ord0,normal,internal,ports,link,centers,J=read_table(rows)
allowed=set(singles.values())|{489+i for i,q in enumerate(link) if q[2]==0}
for i,(t,ms) in enumerate(names):
    if t==4 and 1<=len(ports[i])<=3 and all(m&z==z for m,z in zip(ms,(12,9,3,6))):allowed.add(i)
N=len(names)
a0,d0,center,l0=map(F,rp['special'])
up=lambda x:-((-x)//1)
upper=lambda pair:isqrt(prod(pair)*U-1)+1
for m,i in singles.items():
    if bin(m).count('1')==2:
        allowed.add(len(names))
        names.append((1,(m,)))
        ports.append(ports[i])
        normal.append(int(a0*U))
        internal.append(up(d0*U))
K=0;contact=defaultdict(list);aff=defaultdict(list)
for i in sorted(allowed):
    t,ms=names[i]
    for k,d,x in ports[i]:
        a=U if t==1 else upper(ord0[singles[ms[k^1]]]) if t==2 else 0
        contact[d].append((i,ms[k],x,a,K))
        aff[i].append(K)
        K+=1
assert K==440
def contacts():
    for d in (2,3):
        for i,m,x,a,p in contact[d]:
            for j,n,y,b,q in contact[d-2]:
                z=normal[i]*normal[j]
                if min(i,j)>=N:
                    h=F(l0*U**2/z)
                else:
                    v=centers[d]*z+S*(x[0]*y[1]+x[1]*y[0])+sum(c*x[2+r]*y[2+t] for r,t,c in J[d])
                    h=F(v,S*z)
                    if a and b:h=min(h,F(link[m,n,d-2]*a*b,U*z))
                yield h,i,j,p,q,d
if __name__=='__main__':
    offer=rp['offer']
    score=[((internal[i]/normal[i]+sum(offer[k]/1e6 for k in aff[i]))/names[i][0],i) for i in sorted(allowed)]
    for cost,i in sorted(score,reverse=True)[:25]:print(round(cost,3),i,names[i],round(internal[i]/normal[i],3),[round(offer[k]/1e6,3) for k in aff[i]])
    for h,i,j,p,q,d in sorted(contacts(),reverse=True)[:35]:
        print('contact',round(float(h),4),i,j,names[i],names[j],p,q,d)
def rowprices():
    expr=code[code.index('  S0=2**60',code.index('def bands(')):code.index('  def horizontal(exclude)',code.index('def bands('))]
    expr=expr.replace('q/100000','min(1,F(q,100000))').replace('max(factors.values())<1','max(factors.values())<=1').replace('factors.get(f,0)','factors.get(f,F(0))').replace('    for key in', '    for key in')
    expr=expr.replace("x.bit_count()+y.bit_count()","bin(x).count('1')+bin(y).count('1')")
    h=dict(F=F,rows=rows,prod=prod,isqrt=isqrt,product=itertools.product)
    exec('def run():\n'+expr+'  return factors,one,two,cls,flip,tilt\n',h)
    fac,one,two,cls,flip,tilt=h['run']()
    out={}
    for i in sorted(allowed):
        t,m=names[i]
        if t==4:
            x,y,r,p=m
            ratios=[]
            for u,v,c,d in [(x,y,p,r),(flip(p),flip(r),flip(x),flip(y))]:
                discount=fac.get((cls(u,v),c,d),1)
                ratios.append(F(two(u,v))*F(two(c,d))*discount/tilt**4)
            out[i]=int(min(ratios)*U)
        elif t==2:
            out[i]=int(F(two(*m))/tilt**2*U)
        elif i>=N:
            out[i]=normal[i]
        else:
            out[i]=int(F(one(*m))/tilt*U)
    assert all(v>=normal[i] for i,v in out.items())
    return out
