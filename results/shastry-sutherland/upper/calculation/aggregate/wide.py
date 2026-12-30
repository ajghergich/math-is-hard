"""Check wide-box prices for one specific table of two-sweep bounds.

The source prices can be provisional. Read the header and the metadata for a
run before using any conclusion. All rates below include the site tilt.
"""
from pathlib import Path
from fractions import Fraction as Q
from math import prod,isqrt
import json,argparse,hashlib,sys
import numpy as np
A=Path(__file__).resolve().parent
R=A.parent
source=R.parent/'sprint6785-20261229'/'candidate'/'run.py'
code=source.read_text()
hashfile=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
assert hashfile(source)=='8bc7f1c80bfcecf55df01d912b3cf7b36926af406b7e67de7a11ea925d8dcfd8'
sys.path.insert(0,str(R/'lead'))
B=1<<28
D=1<<58
S=1<<60
up=lambda x:-((-x)//1)
deg=lambda m:bin(m).count('1')
masks=[m for m in range(1,16) if deg(m)>=2]
def ceilroot(q,k=2):
    """Return the least integer t with t**k >= q for rational q."""
    if not q:return 0
    assert q>0
    n=up(q)
    if k==2:return 1+isqrt(n-1)
    t=max(1,round(float(q)**(1/k)))
    while t**k<n:t+=1
    while (t-1)**k>=n:t-=1
    return t

def native(path):
    tab=np.load(path)
    s={};p={}
    for m in masks:
        s[m]=[Q(float(q)) for q in tab['one'][:,m]]
    for ax,z in enumerate(['horizontal','vertical']):
        for i in masks:
            for j in masks:
                if i&(4<<ax) and j&(1<<ax):p[i,j,ax]=[Q(float(q)) for q in tab[z][:,i,j]]
    return s,p
def extract(rows):
    s={};p={}
    for row in rows:
        if row[0]=='GROUP' and row[2]==1:s[row[3]]=[Q(x,S) for x in row[-4:-2]]
        if row[0]=='PAIR':p[tuple(row[1:4])]=[Q(x,S) for x in row[4:6]]
    return s,p
def prepare(s,p,tilt,inflate):
    # Inflation is a search stress test on tentative data. Keep the scaling
    # visible and never reduce an input price here.
    assert inflate>=1 and tilt>=1
    assert len(s)==11 and len(p)==98
    W=[0]*16;W[0]=B
    edges=[[[B]*16 for i in range(16)] for d in range(2)]
    for m,x in s.items():
        assert min(x)>0
        W[m]=ceilroot((B*tilt*inflate)**2*prod(x))
    for (m,n,d),t in p.items():
        k=max(deg(m),deg(n))
        c=prod(min(t[i],s[m][i]*s[n][i]) for i in range(2))
        den=Q(W[m]*W[n],B*B)/(tilt*inflate)**2
        a=ceilroot(B**(2*k)*c/(den*den),2*k)
        assert 1<=a<=B and (den*Q(a,B)**k)**2>=c
        edges[d][m][n]=a
    return W,*edges

def base():
    h={}
    exec(code[:code.index('price,suffix=transition()')],h)
    exec(code[code.index('def frontier('):code.index('fields=guard(')],h)
    return h

def init(path,tilt,inflate=Q(1),corrections=False):
    h=base()
    if path=='sprint':
        assert tilt==Q(1007,1000) and inflate==1
    else:
        path=Path(path)
        h['note']('table',str(path),hashfile(path),'tilt',str(tilt),'inflation',str(inflate))
        s,p=native(path) if path.suffix=='.npz' else extract(json.loads(path.read_text()))
        W,H,V=prepare(s,p,tilt,inflate)
        h['W'],h['H'],h['V']=W,H,V
        if corrections:
            from corrections import factors
            h['rates']=factors(json.loads(path.read_text()),h,tilt)
        else:h.update(rates={},prefix={():0})
    h['price'],h['suffix']=h['transition']()
    return h

def charge(fields,openings,terminals,tilt,mark,first,step,b=Q(625,624)):
    t=code[code.index('def unrestricted('):code.index('LOW=[',code.index('def unrestricted('))]
    p='b,t=Q(1000,999),Q(1007,1000)*SHIFT/Cwide'
    assert t.count(p)==1
    t=t.replace(p,'b,t=beta,tilt').replace('stop-6','stop-(stride-1)').replace('n<=7','n<=stride').replace('n+7','n+stride').replace('n+=7','n+=stride').replace('stop-7','stop-stride')
    g=dict(beta=b,tilt=tilt,Q=Q,Cwide=Q(1),stride=step)
    exec(t,g)
    return g['unrestricted'](fields,openings,terminals,mark,first,stop=199)
def op(h,mode,w,levels=None):
    if levels is None:
        if mode=='m':levels=(6,5,5) if w==7 else (6,w,w)
        elif mode=='t':levels=(7,13-w,13-w) if w>=6 else (7,w,w)
        else:levels={5:(6,5,5),6:(7,7,7),7:(6,5,5),8:(4,4,4),9:(4,4,3),10:(3,3,2),11:(3,2,2)}[w]
    return h['frontier'](w,mode,*levels)

def middle(h,a):
    Z=op(h,'m',a.width,a.levels)
    for i in range(0,len(a.lr),2):
        lr=a.lr[i:i+2]
        field=h['sweepers'](Z,'m',params=lr)
        h['note']('middle',lr,field,'entry',round(field[0]/D,8),'factors',[round(x/D,6) for x in field[1:]])
    return field
def run(a):
    h=init(a.source,a.tilt,a.inflate,a.corrections)
    note=h['note']
    lr=a.lr[-2:]
    f=middle(h,a)
    if not a.term:return
    t={}
    for w in a.term:
        Z=op(h,'t',w)
        c=up(D*a.budget)
        for i in range(a.iterations):
            x=h['sweepers'](Z,'t',params=lr,budget=c)
            note('terminal',w,x,'budget',round(c/D,9),'ratio',round(x[1]/c,8))
            if 0<x[0]<=x[1]<=c:
                t[w]=x
                if c<1.004*x[1]:break
            c=(1001*x[1]+999)//1000
        assert w in t
        del Z
    o={}
    for w in a.open:
        x=h['sweepers'](op(h,'a',w),'a',params=lr)
        note('opening',w,x)
        o[w]=x
    note('verified sweeps',json.dumps(dict(fields=f,terminals=t,openings=o)))
    if f[0]>=D:return
    for first in a.first:
        if {w%a.width for w in range(first,first+a.width)}!={(w+z)%a.width for w in o for z in t if w+z<=first+a.width-1}:continue
        if any(not any(w-x>=y and (w-x-y)%a.width==0 for x in o for y in t) for w in range(first,first+a.width)):continue
        v=charge(f,o,t,a.tilt,a.mark,first,a.width)
        note('width >=',first,'K',str(a.mark),'ordinary/energy micro',list(map(float,v)))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('source')
    p.add_argument('--width',type=int,default=5)
    p.add_argument('--levels',type=int,nargs=3)
    p.add_argument('--tilt',type=Q,default=Q(101,100))
    p.add_argument('--inflate',type=Q,default=Q(1))
    p.add_argument('--mark',type=Q,default=Q(24))
    p.add_argument('--lr',type=int,nargs='+',default=[7430,9350])
    p.add_argument('--term',type=int,nargs='*',default=[])
    p.add_argument('--open',type=int,nargs='*',default=[5,6,7,8,9,10])
    p.add_argument('--iterations',type=int,default=3)
    p.add_argument('--budget',type=Q,default=Q(2,100))
    p.add_argument('--first',type=int,nargs='+',default=[15,16,18,20,21,22,23,24,25,26,27,28,30,32])
    p.add_argument('--corrections',action='store_true')
    a=p.parse_args()
    run(a)
