"""Recompute the bowtie and dumbbell bounds with integer convolutions.
The saved primitive norm bounds and map enclosures are conditional inputs.
"""
from fractions import Fraction as F
from pathlib import Path
from zipfile import ZipFile
from ast import literal_eval
from array import array
from math import ceil,isqrt,prod
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
import sys,json,re
assert sys.byteorder=='little' and __debug__
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(200000)
b=F(500,499)
S=1<<192
U=10**6
dirs=((-1,0),(0,-1),(1,0),(0,1))
sizes=[26,49,31,9,1]
def sq(x):return F(1+isqrt(ceil(x*S*S)-1),S)
def fup(x):return (x+S-1)//S
def log(src,tag):
    x,=[r for r in Path(src).read_text().splitlines() if r.startswith(tag)]
    return [F(int(n),int(d)) for n,d in re.findall(r'Fraction\((\d+), (\d+)\)',x)]
def read(p):return json.loads(Path(p).read_text())
def dot(x,y):
    assert len(x)==len(y)==5
    return sum(t*v for t,v in zip(x,y))
def scale(v,a):return [a*t for t in v]
def add(x,y):return [a+b0 for a,b0 in zip(x,y)]
left=log('tailgain/build.log','lambda prefix mark cross')
assert left==log('lead/upper20.log','lambda prefix mark cross') and len(left)==20
rate=left[:5]
def moments(s):
    r,c,m,h=left[s::5]
    t=b*r
    assert 0<t<1
    # t d/dt acting on t^27/(1-t^2).
    mass=t**27/(1-t*t)
    first=(27*t**27-25*t**29)/(1-t*t)**2
    return c*mass,c*first,c*c*(m+h/(6*r*r))*first
mom=list(zip(*(moments(s) for s in range(5))))
z=ZipFile('tailgain/blocks.npz')
def raw(tag):
    data=z.read(tag+'.npy')
    pos=int.from_bytes(data[8:10],'little')+10
    meta=literal_eval(data[10:pos].decode())
    assert not meta['fortran_order'] and meta['descr']=='<f8'
    a=array('d',data[pos:])
    assert len(a)==prod(meta['shape'])
    return a
cached=[raw(k) for k in ('u','d','f','h','cross')]
# The sparse dictionary indices use actual displacements. No array shifts or worker imports.
def calculate(s):
    prefix=defaultdict(list)
    bare={}
    for id0,vec in enumerate(cached):
        for k in range(s,len(vec),5):
            if not vec[k]:continue
            v=ceil(F(vec[k])*S)
            j=k//5
            j,y=divmod(j,13);j,x=divmod(j,13)
            j,r0=divmod(j,4);n,l=divmod(j,4)
            if id0==4:n=2
            x-=6;y-=6
            assert abs(x)+abs(y)<=n
            bare[id0,n,l,r0,x,y]=v
            prefix[id0,n,l].append((r0,x,y,v))
    @lru_cache(None)
    def lookup(n,l,r,x,y,Frob=False):
        if abs(x)+abs(y)>n:return (0,0)
        if n<=6:
            assert not Frob
            return bare.get((0,n,l,r,x,y),0),bare.get((1,n,l,r,x,y),0)
        tag=2 if Frob else 0
        o=d=0
        for j,dx,dy,a in prefix[tag,6,l]:
            u,v=lookup(n-6,j,r,x-dx,y-dy)
            o+=a*u
            d+=a*v
        for j,dx,dy,a in prefix[tag+1,6,l]:
            d+=a*lookup(n-6,j,r,x-dx,y-dy)[0]
        # The connection is the only unpriced link between the two blocks.
        cross=0
        for j,dx,dy,a in prefix[tag,5,l]:
            for k,i1,i2,p in prefix[4,2,j]:
                cross+=a*p*lookup(n-7,k,r,x-dx-i1,y-dy-i2)[0]
        return fup(o),fup(d+fup(cross))
    def save(key,val):lookup_out[key].append(F(val,S))
    for u,v in combinations(range(4),2):
        x,y=dirs[u]
        for n in range(10,27,2):
            o,h=lookup(n-1,u^2,v,-x,-y,True)
            save((u,v,n,'o'),o);save((u,v,n,'h'),h)
            for j,(dx,dy) in enumerate(dirs):
                if j!=u^2:
                    save((u,v,n,0,j),lookup(n-2,j^2,v,-x-dx,-y-dy,True)[0])
                if j!=v^2:
                    save((u,v,n,1,j),lookup(n-2,u^2,j,dirs[v][0]-x,dirs[v][1]-y,True)[0])
    print('spin',s,'sampled displacement states',lookup.cache_info().currsize)
    lookup.cache_clear()
lookup_out=defaultdict(list)
for s in range(5):calculate(s)
def loops(u,v,start):
    for n in range(start,27,2):
        E={(i,j):lookup_out[u,v,n,i,j] for i,k in enumerate([u,v]) for j in range(4) if j!=k^2}
        O,H=lookup_out[u,v,n,'o'],lookup_out[u,v,n,'h']
        yield n,O,scale(O,n),H,E
    rad=[sq(n) for n in sizes]
    A,Y,Z=[[x*r for x,r in zip(m0,rad)] for m0 in mom]
    a=[x/r for x,r in zip(A,rate)]
    yield 1,A,add(A,Y),Z,{(i,j):a for i,k in enumerate([u,v]) for j in range(4) if j!=k^2}
def long_bow(u,v):
    coeff=[sq(2*s+1) for s in range(5)]
    result=[0]*4
    for n,O,Y,H,E in loops(u,v,10):
        result=add(result,scale([dot(coeff,X) for X in [O,Y,H]]+[sum(dot(coeff,j) for j in E.values())],b**n))
    return result
M,D,W=log('lead/g20-rank2.log','computed junction caps')
aw=am=F(0)
for (u,v),(p,q) in [((0,1),(2,3)),((0,3),(1,2))]:
    x,tx,h,hx=long_bow(u,v)
    y,ty,k,ky=long_bow(p,q)
    aw+=M*(tx*y+ty*x)/b**2
    am+=(D*x*y+M*(h*y+k*x)+W*(hx*y+ky*x))/b
def compare(tag,o,d):
    src=read('tailgain/three.json')['replacements'][tag]
    for key,value in [('ordinary',o),('marked',d)]:
        expected=F(src[key])
        print(tag,key,'independent upper in millionths',float(U*value),'archived minus rebuilt',float(U*(expected-value)))
        assert 0<value<=expected<value*(1+F(1,10**10))
compare('bowtieLong',aw,am)
folder=Path('tailgain/lobes')
mult,site,edge,J,ctr,force=map(F,read(folder/'bridge.json'))
inputs=defaultdict(lambda:[F(0)]*5)
for u,v in combinations(range(4),2):
    for j in set(range(4))-{u,v}:
        doc=read(folder/('%d%d%d.json'%(u,v,j)))
        assert doc['legs']==[u,v,j]
        for w,z in doc['short'].items():
            n=len(w)
            o,d,t,v0=map(F,z)
            inputs[j,n>4]=add(inputs[j,n>4],scale([o,n*o,d,t,min(v0,force*t+ctr*mult*o)],b**n))
        ops={literal_eval(k):list(map(F,t)) for k,t in doc['linear'].items()}
        norm=[sq(sum(ops['spin',i][k]**2 for i in range(4))) for k in range(5)]
        for n,O,Y,H,E in loops(u,v,12):
            o=dot(ops['ordinary',],O)
            y=dot(ops['ordinary',],Y)
            t=dot(norm,O)
            d=dot(ops['ordinary',],H)+dot(ops['site',],O)
            d+=sum(dot(ops['end',i,k],q) for (i,k),q in E.items())
            inputs[j,True]=add(inputs[j,True],scale([o,y,d,t,force*t+ctr*mult*o],b**n))
A=[list(map(max,zip(*(inputs[j,k] for j in range(4))))) for k in (False,True)]
r=3*b*mult
assert 0<r<1
print('bridge ratio',float(r))
# Sum first 32 bridge lengths explicitly, then add the scalar geometric remainders.
simple=sum(r**k for k in range(32))+r**32/(1-r)
linear=sum(k*r**k for k in range(32))+r**32*(32-31*r)/(1-r)**2
assert simple*(1-r)==1 and linear*(1-r)**2==r
ow=od=0
for left,right in [(0,1),(1,0),(1,1)]:
    x,p,d,w,v=A[left];y,q,h,z,l=A[right]
    ow+=2*((p*y+x*q)*simple+x*y*linear)/b
    od+=2*((d*y+x*h)*simple+w*z*J+ctr*x*y)
    od+=2*(x*l+y*v)*(simple-1)/mult
    od+=2*x*y*(site*linear/mult+edge*(linear-simple+1)/mult**2)
compare('dumbbell',ow,od)
print('PASS two independent radial convolution and bridge accounts')
