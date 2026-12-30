"""Alternative floating diagnostic of the generic theta change.
Use archived caps. The diagnostic is not a directed rounding certificate.
"""
from functools import lru_cache
from fractions import Fraction as Q
from pathlib import Path
from itertools import product,permutations
import numpy as np
import json, re
from geometry import walks,step,delta,root,log
B=500/499
g=3389/5000
with np.load('tailgain/blocks.npz',allow_pickle=False) as t:
    U=t['u'];D=t['d'];X=t['cross'];words=t['words']
J=[json.loads(Path('allow/first-g20/rank2/junction'+t+'.log').read_text().splitlines()[0]) for t in ('012','013','023','123')]
W,H,E=[np.max([d[k] for d in J],axis=0) for k in ('ordinary','derivative','adjacent')]
spin=np.indices((5,5,5))
triangle=np.sum(spin,axis=0)>=2*np.max(spin,axis=0)
F=W**2*triangle
V=2*W*H*triangle
adj=[W*np.moveaxis(E,0,j)*triangle for j in range(3)]
center={}
for d in range(4):
    cases=[case for j in J for case in j['central'] if case['port']==d]
    assert len(cases)==3
    def sym(key):
        x=np.max([q[key] for q in cases],axis=0)
        return np.maximum(x,np.swapaxes(x,-1,-2))
    center[d]=(*(sym(k) for k in ('plain','spin','vacant','cut')),max(t['b'] for t in cases))
direct=np.zeros((5,5))
for d in range(4):
    rows=[[(1,0),(3,2),(3,0)],[(2,0),(3,1),(2,1)]][d%2]
    p,s,v,l,b=center[d];a,t,w,h,_=center[d^2]
    m=l*w+v*h+b*np.sum(p*a,axis=0)
    for (i,k),c in zip(rows,[3*g,3*g,3]):
        if d<2:i,k=k,i
        m+=c*np.sum(s[i]*t[k],axis=0)
    direct=np.maximum(direct,m)
# Transfer concatenation adds displacements. Collapse the crossings into
# a seven-transfer prefix before constructing spatial suffixes.
def convolve(A,Z):
    r=A.shape[2]//2
    n=Z.shape[2]
    out=np.zeros((4,4,n+2*r,n+2*r,5))
    for i,j,x,y in np.argwhere(np.any(A!=0,axis=4)):
        out[i,:,x:x+n,y:y+n,:]+=A[i,j,x,y]*Z[j]
    return out
def trim(v,n):return v[:,:,6-n:7+n,6-n:7+n]
O={k:trim(U[k],k) for k in range(7)}
M={k:trim(D[k],k) for k in range(7)}
cross=convolve(O[5],trim(X,2))
for n in range(7,26):
    O[n]=convolve(O[6],O[n-6])
    M[n]=convolve(O[6],M[n-6])+convolve(M[6],O[n-6])+convolve(cross,O[n-7])
empty=np.zeros(5)
def value(n,i,j,q,mark=False):
    # n transfers, first and final physical direction, displacement after the first edge
    if abs(q[0])+abs(q[1])>n:return empty
    return (M if mark else O)[n][i^2,j^2,q[0]+n,q[1]+n]
def ends(n,i,j,q,ban=frozenset()):
    z=step(q,i^2)
    res=empty.copy()
    for k in range(4):
        if k!=i^2 and step(delta[i],k) not in ban:
            res+=value(n-2,k,j,step(z,k^2))
        if k!=j^2 and step(step(q,j^2),k^2) not in ban:
            res+=value(n-2,i,k,step(z,j^2))
    return res
@lru_cache(None)
def arms(n,q):
    a=np.zeros((4,4,3,5))
    for i,j in product(range(4),repeat=2):
        z=step(q,i^2)
        a[i,j,0]=value(n-1,i,j,z)
        a[i,j,1]=value(n-1,i,j,z,True)
        if n>1:a[i,j,2]=ends(n,i,j,q)
    return a
def pair(a,b,is_direct):
    x,y,z=a;u,v,w=b
    def combine(c,d,e):return np.einsum('...i,...j,ijk->...k',c,d,e)
    aa=combine(x,u,F)
    dd=combine(x,u,V)+combine(x,v,F)+combine(y,u,F)+combine(z,u,adj[0])+combine(x,w,adj[1])
    if is_direct:dd+=np.einsum('...,...j,jk->...k',x[...,0],u,direct)
    return aa,dd,combine(x,u,adj[2])
# Sum every ordered finite choice. Keep only the outer tails at the parent price.
perms=np.asarray(list(product(permutations(range(4),3),repeat=2)))
I,J0=perms[:,0].T,perms[:,1].T
assert I.shape==(3,576)
@lru_cache(None)
def indices(n):
    return [q for q in product(range(n+1),range(-n,n+1)) if q>root and sum(map(abs,q))<=n and (n-sum(q))%2==0]
refund=ten=rest=0
for a in range(1,12):
    for b in range(a,18,2):
        if a+b<10:continue
        affected=range(b,35-a-b,2)
        if not affected:continue
        for q in indices(a):
            aa,dd,ee=pair(arms(a,q)[I[0],J0[0]].transpose(1,0,2),arms(b,q)[I[1],J0[1]].transpose(1,0,2),a==1)
            for c in affected:
                x,y,z=arms(c,q)[I[2],J0[2]].transpose(1,0,2)
                bill=B**(a+b+c-1)*np.sum(aa*y+dd*x+ee*z)
                if a+b==10:ten+=bill
                else:
                    mult=6 if a==c else 2 if a==b or b==c else 1
                    rest+=bill/mult
                    refund+=bill*(1-1/mult)
print('old finite perimeter ten, refund by equal-length assignments',ten*1e6,refund*1e6)
assert abs(ten*1e6-27.843193834757315)<1.e-9
# Recompute the replacement for the ten-edge smaller polygon.
byword={}
for l in range(1,8):
    for w,q,seen in sorted(walks[l],key=lambda p:(p[0][0]^2,p[0][1:])):
        byword[w]=words[len(byword)]
@lru_cache(None)
def directword(w):
    if len(w)<=7:return byword[w][:,:2].T
    x,y=directword(w[:7])
    a,b=directword(w[6:])
    return x*a,y*a+x*b+directword(w[:6])[0]*byword[w[5:8]][:,4]*directword(w[7:])[0]
def terms(w):
    x,y=directword(w)
    return x,y,directword(w[:-1])[0]+directword(w[1:])[0] if len(w)>1 else empty
from collections import defaultdict
G=defaultdict(lambda:defaultdict(list))
for n in range(1,11):
    for w,q,s in walks[n]:
        if q>root and abs(q[0])+abs(q[1])<=5:G[q][n].append((w,s-{root}))
vals,=log('tailgain/build.log','lambda prefix mark cross')
rate,prefix,mark,bridge=np.asarray([int(a)/int(b) for a,b in re.findall(r'Fraction\((\d+), (\d+)\)',vals)]).reshape(4,5)
new=0
for q,T in G.items():
    for n in range(1,6):
        for (a,A),(b,Z) in product(T[n],T[10-n]):
            if A&Z or (len(a)==len(b) and a>=b):continue
            ban=A|Z|{root,q}
            aa,dd,ee=pair(terms(a),terms(b),len(a)==1)
            for l in range(len(b),11,2):
                for c,C in T[l]:
                    if C&ban or (l==len(b) and c<=b):continue
                    x,y,z=terms(c)
                    new+=B**(9+l)*np.sum(aa*y+dd*x+ee*z)
            for i,j in product(set(range(4))-{a[0],b[0]},set(range(4))-{a[-1],b[-1]}):
                if delta[i] in ban or step(q,j^2) in ban:continue
                offset=step(q,i^2)
                for l in range(12-n%2,27,2):
                    new+=B**(9+l)*np.sum(aa*value(l-1,i,j,offset,True)+dd*value(l-1,i,j,offset)+ee*ends(l,i,j,q,ban))
                allowed=sum(step(delta[i],k) not in ban for k in range(4))+sum(step(step(q,j^2),k^2) not in ban for k in range(4))
                t=27-n%2
                R=B*rate
                mass=R**t/(1-R**2)
                slope=mass*(t+2*R**2/(1-R**2))
                new+=B**10*np.sum((dd+allowed*ee/rate)*prefix*mass+aa*prefix**2*(mark+bridge/(6*rate**2))*slope)
print('matched perimeter ten',new*1e6)
before=float(Q(json.loads(Path('allow/first-g20/rank2/compact6.json').read_text())['components']['thetaGeneric']['marked']))
after=float(Q(json.loads(Path('tailgain/three.json').read_text())['replacements']['thetaGeneric']['marked']))
check=(before-ten-refund+new)*1e6
print('generic diagnostic, archived, difference in millionths',check,after*1e6,check-after*1e6)
assert abs(new*1e6-1.133626913321946)<1.e-10 and abs(check-after*1e6)<1.e-9
far=float(log('tailgain/price.log','far contributions millionths')[0].split()[-1])
old=(ten+rest+refund)*1e6+far
updated=(rest+new)*1e6+far
print('direct sums with archived far terms, old and new',old,updated)
print('archive minus direct diagnostic, old and new',before*1e6-old,after*1e6-updated)
assert abs(old-before*1e6)<1.e-9 and abs(updated-after*1e6)<1.e-9
print('PASS generic changes with 576 ordered endpoint assignments per displacement')
