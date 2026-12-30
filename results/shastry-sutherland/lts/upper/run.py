# Shastry-Sutherland. Upper endpoint from the cyclic LP3 trial state. See README.md.
import resource,json,os
os.environ["OPENBLAS_NUM_THREADS"]="1"
from time import monotonic
elapsed_start=monotonic()
def note(*xs):
  print('stage',*xs,'time',round(monotonic()-elapsed_start,3),'KiB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
component={'local_grid_1e-25':{}}
import sys
import numpy as np
from time import monotonic
from hashlib import sha256
from collections import defaultdict
if not __debug__:raise RuntimeError('Use assertions.')
from base64 import b85decode
from lzma import decompress
bits=decompress(b85decode(b'{Wp48S^xk9=GL@E0stWa3;+NCkC;K6;2Yos8vp<q4!SJeZ7DrW6}s@>#8cQQxVz^KIn+zMt^+#;V+R<Tg;4YnL~xOAZISfKx~`VTR1@A}zchHI{7BAW&8I~qFvDd6AXF)x@ZV``26odq<miJ2U`z<r*4Mn_s<qTX<NsT9HW@{*GE#L7hRV!y$o`vh<y}%No5%@SGjAp%hVW5^^>wnctT)?^0ysD7_%V^3k#vj1p#J@0H$A1X(exRxYa0HoKOC38E}Oq!`P&};lS9BcxeixsaSteLqhVaK&5#Eja@1`Qjuy0<^Y!cv2GUOGu<|q&qr!!P(K>5cZcY_&PFht%jtL}6gl;CF5%HBx@Yh)MXag{?W6^-}n5M=7P5>*PN)c4<S%Y5nnEQ(+@!$x6mmw%{W}>L*bVgb^aK_Tf&@R{mI3)`+eo%oY)#Ek-gnP=WZ~x_eWNQJ(RY34{0wO2U1C;VsVHxFr1<>5N$)>+upI4<cW@6aGY?}w8<w0uY8u{@BV#X08IN|QFs<i*r?jXN9Fb@eI-NJPkBDCob+{e^dYgu^LqODvc-fKZq;iZkpf%=>tT__6=P?6!JUehegmp(L1C3A$1>k)5ar9+`lim!mg_A(Xkt{n=(XfsEy3Im2{4fY1df3^qj`&QCXq@e9N#>)?%mJ=7}Leuz4n&Hfgtw1#_Y<A#%RkwZ~>2>PQt;9@MnBe7oOMjcDE!Y?#5=5MIcr~|iQhKIbFHtsvrq||8>>L>ZG=~JKXa>j41Y!s|7bDblUM*Y$&bcQs{hU&*zdkjXL_^eQA7QDkYTG2IRpa&Zq(meegwC}bg!~S*He`>=1|C$Si;&J|{J7{32^cq!IT2ke(;CQ;#8=YhV&)<*whOcTz#vbb2Cp%V5Y%{1<H0Ctuokp|9!!;aV?EAr?n-cMcF6O5VS007fcs6<dzifcS3LKV=JrFyf^VXrF9|l=N8THQ2Zn|5FpKDEaSe|UzQ%sBzRis)2+J@t!<-(a{jEI_=5ZcpVQXg#fY4cBK?WIOg;+M=Ml)O<V<uv`-@Edd-^LMgl5$sRiaS{5oxHw}9}ci4zTkPBP|i*sLNO)|47OlX<%OrBzRWWX_B^-6QMxwXxyr&P&4nyW=+-nmco}9hwK8t@;e1(*)xApssLdHl*j88o6T8;ahol12uoSR-`5K<|!YZ3xs`so4<z61#EK%eR(_|Ue7K^+qmRZXQDT4iSg<8it0b4}~PmR0;wl7Wb*&)0bq{eG(MA8Y%1EUAD?*9$)2o9N!BR#q_2kP&<Vpt~)=Q!K_^dKo4tnDkt7(HqZ*P?~txJ6zhZrf^?goE{d4pJHSqo0)w`LcLjb!PPehtAki{146G0s>%6J<N`I*mRv<P%r=hO+Rz1Bv;WC00FlM;Wq#PnQ0BXvBYQl0ssI200dcD')).decode()
assert sha256(bits.encode()).hexdigest()=='0e0fcb6911d4ad50d7c550216531498769a46cb38b44d9242b91c094f9ed3731'
U=np.uint64
top=1<<63
word=(1<<49)-1
scale=1<<28
q=iter(map(int,bits.split()))
read=lambda n:[next(q) for _ in range(n)]
W=read(16)
H=[read(16) for _ in range(16)]
V=[read(16) for _ in range(16)]
L,R=read(16),read(16)
assert W[0]==scale
rates={}
prefix={():0}
for length,count in [(2,36),(3,47)]:
  assert next(q)==count
  for _ in range(count):
    key=tuple(read(length))
    rates[key]=next(q)
    for k in range(length-1,0,-1):
      prefix.setdefault(key[:k],len(prefix))
assert next(q,None) is None and len(prefix)<256
"""Positive transfer with a projected frontier and certified floating supersolutions."""
D=1<<58
def ceildiv(a,b):return (a+b-1)//b
def limits(lg=7460,rg=9350):
  L0=[ceildiv(L[m]*lg*(1<<30),10000) if m&1 else D for m in range(16)]
  R0=[ceildiv(R[m]*rg*(1<<30),10000) if m&4 else D for m in range(16)]
  X=[L0]+[[ceildiv(H[u][m]*(1<<30)*D,R0[u]) if m&1 else (D if not m else 0) for m in range(16)] for u in range(16) if W[u] and u&4]
  Y=[R0]+[[ceildiv(H[m][u]*(1<<30)*D,L0[u]) if m&4 else (D if not m else 0) for m in range(16)] for u in range(16) if W[u] and u&1]
  assert len(X)==len(Y)==8 and max(map(max,X+Y))<D*4 and min(map(min,X+Y))>=0
  return np.array(X,float)/D,np.array(Y,float)/D
def transition():
  B=1<<28
  gauge=[B]*9+[243540269,266891433,262049398,247454228,267994343,262188568,266815829]
  price=np.zeros((len(prefix),9,8,16),float)
  suffix=np.zeros((len(prefix),9,16),U)
  for m in range(16):
    if not W[m]:continue
    for a in (range(8,16) if m&2 else [0]):
      q=a-7 if a else 0
      south=max(ceildiv(V[i][m]*D,gauge[i]) for i in range(9,16)) if a==8 else (ceildiv(V[a][m]*D,gauge[a]) if a else D)
      for text,j in prefix.items():
        word=() if a==8 else text+(16*a+m,)
        if m&4:suffix[j,q,m]=next(prefix[word[i:]] for i in range(len(word)+1) if word[i:] in prefix)
        for k in range(8):
          b=(k&3)|4|((k&4)<<1) if k else 0
          value=W[m]*(D//B)
          for factor in (H[b][m]*(D//B),gauge[m]*(D//B),south,rates.get(word[-2:],B)*(D//B),(rates.get(word[-3:],B) if len(word)>=3 else B)*(D//B)):
            value=ceildiv(value*factor,D)
          assert 0<value<=D
          price[j,q,k,m]=value/D
  return price,suffix
price,suffix=transition()
def frontier(w,mode,level,low,high):
  assert 2<=w<=11 and 0<=low<=7 and 0<=high<=7 and level>=1
  root=(0,)*(w+1)
  def update(s,x,m):
    if s==():return None if m else ()
    a,b=s[x],s[w]
    labels=[15 if k and k in (a,b) else k for k in s]
    labels[x]=15 if m&8 else 0
    labels[w]=15 if m&4 and x+1<w else 0
    n=w+1-labels.count(0)
    if m and 15 not in labels:return None if n else ()
    if not n and x==w-1:return None
    if n>level:
      z=(x+1)%w
      order=[*range(z),w,*range(z,w)]
      end={labels[i]:j for j,i in enumerate(order)}
      last,group=-2,0
      for j,i in enumerate(order):
        if labels[i]:
          group+=j>last+1
          last=max(last,end[labels[i]])
          labels[i]=group
    code={0:0}
    return tuple(code.setdefault(t,len(code)) for t in labels)
  codes=[{root:0}]+[{} for x in range(w-1)]
  states=[[root]]+[[] for x in range(w-1)]
  tabs=[[] for x in range(w)]
  choices=[[0,8,4,12,1,9,5,13] if not x and mode!='a' else [0,8] if x==w-1 and mode=='t' else [0,8,4,12] for x in range(w)]
  for st in range(1000):
    x=st%w
    y=(x+1)%w
    if len(tabs[x])==len(states[x]):break
    for i in range(len(tabs[x]),len(states[x])):
      s=states[x][i]
      row=[]
      for out in choices[x]:
        m=out+(2*bool(s[x])+bool(s[w]) if s else 0)
        u=update(s,x,m) if W[m] else None
        if u is None:
          row.append((m,0,0))
          continue
        if not u and not y:u=root
        if u not in codes[y]:
          codes[y][u]=len(states[y])
          states[y].append(u)
        cap=low if not u or w-u[:w].count(0)<=4 else high
        row.append((m,1+codes[y][u],cap))
      tabs[x].append(row)
  assert all(len(t)==len(s)<1<<20 for t,s in zip(tabs,states))
  tabs=[np.array(t,U) for t in tabs]
  del states,codes
  packet=np.arange(1<<18,dtype=U)
  occupied=sum((((packet>>(3*j))&7)!=0).astype(U)<<j for j in range(6))
  keep=np.zeros((max(low,high)+1,1<<w),U)
  for z in range(1<<w):
    places=[7<<(3*i) for i in range(w) if z>>i&1]
    for k in {low,high}:keep[k,z]=sum(places[:k])
  def arcs(S,x,priced):
    last=x==w-1
    q=(S>>(3*x))&7
    west=(S>>33)&7
    j=(S>>36)&255
    base=S&(((1<<33)-1)^(7<<(3*x)))
    src=S>>44
    south=(tabs[x][src,0,0]>>1)&1
    a=(q+1)*south
    assert np.all((q==0)|(south==1))
    assert np.all((west!=0)==((tabs[x][src,0,0]&1)>0))
    for d,o in enumerate(choices[x]):
      m,status,cap=tabs[x][src,d].T
      v=base|(((m&7)<<(3*x)) if o&8 else 0)
      if o&8 or low!=high:
        mask=occupied[v&262143]|(occupied[v>>18]<<6)
        v=v&keep[cap,mask]
      if not last and o&4:
        v|=((m&3)|((m&8)>>1))<<33
        v|=suffix[j,a,m]<<36
      good=status>0
      v[good]|=(status[good]-U(1))<<44
      if priced:
        c=price[j,a,west,m]
        assert np.all(c[good]>0)
        yield np.flatnonzero(good).astype(np.int32),v[good],c[good],m[good].astype(np.uint8)
      else:yield v[good]
  keys=[np.empty(0,U) for _ in range(w)]
  keys[0]=delta=np.array([0],U)
  for step in range(1000):
    x=step%w
    y=(x+1)%w
    dest=np.unique(np.concatenate(list(arcs(delta,x,False))))
    old=keys[y]
    if len(old):
      idx=np.searchsorted(old,dest)
      delta=dest[(idx==len(old))|(old[np.minimum(idx,len(old)-1)]!=dest)]
    else:delta=dest
    if not len(delta):break
    keys[y]=np.sort(np.concatenate([old,delta]))
  assert not len(delta) and keys[0][0]==0
  note('states',w,mode,sum(map(len,keys)),len(keys[0]))
  op=[]
  for x,S in enumerate(keys):
    T=keys[(x+1)%w]
    src,dst,coef,masks=map(np.concatenate,zip(*arcs(S,x,True)))
    ids=np.searchsorted(T,dst)
    assert len(T)<2**30 and np.all(T[ids]==dst)
    op.append((src.astype(np.intp),ids,coef,masks if x==0 or x==w-1 else None,len(S),len(T)))
  assert sum(len(a[0]) for a in op)<130000000
  note('arcs',w,mode,sum(len(a[0]) for a in op))
  return op
def sweepers(op,mode,params=(7460,9350),budget=0,inflate=.0012):
  X,Y=limits(*params)
  w=len(op)
  opening=mode=='a'
  term=mode=='t'
  endmarks=op[-1][3]
  startmarks=op[0][3]
  def halves(f):
    k=int(np.count_nonzero(~f))
    assert not f[:k].any() and f[k:].all()
    return slice(None,k),slice(k,None)
  if not term:east=halves((endmarks&4)>0)
  if opening:west=halves(startmarks>0)
  powers=[list(row) for row in op]
  for x,e,arr in [(0,X,0),(-1,Y,1)]:
    u,v,q,m,nu,nv=op[x]
    full=q*e[0,m]
    extra=q*e[1:].max(0)[m]
    powers[x][2]=full
    powers[x]+=[extra]
  def apply(a,back=False):
    for x in (reversed(range(w)) if back else range(w)):
      u,v,q,m,nu,nv,*special=powers[x]
      n=nv
      if back:u,v,n=v,u,nu
      def mul(j,y=q):
        return np.bincount(v,a[j,u]*y,minlength=n)
      def flagmul(j,f,y=q):
        return np.bincount(v[f],a[j,u[f]]*y[f],minlength=n)
      b=np.empty((len(a),n))
      if x==w-1 and term:
        flag=m>0
        for j in range(0,len(a),2):
          if back:
            b[j]=flagmul(j,~flag)+flagmul(j+1,flag)
            b[j+1]=mul(j+1)
          else:
            b[j]=flagmul(j,~flag)
            b[j+1]=mul(j+1)+flagmul(j,flag)
      elif x==w-1:
        off,on=east
        if back:
          b[0]=mul(0)
          b[1]=mul(0,special[0])
        for j in ([2,5] if back else [0,3] if opening else [0]):
          b[j]=flagmul(j,off)
          b[j+1]=flagmul(j+1,off)+flagmul(j,on)
          b[j+2]=mul(j+2)+flagmul(j+1,on)
      elif x==0 and opening:
        off,on=west
        for j in range(3):
          b[j]=flagmul(j,off)
          b[j+3]=mul(j+3)+flagmul(j,on)
      elif x==0 and back:
        extra=special[0]
        if term:
          for j in range(4):
            b[j]=mul(j)
            if j>=2:np.maximum(b[j],mul(j,extra),out=b[j])
        else:
          b[0]=np.maximum.reduce([mul(0),mul(1),mul(0,extra),mul(1,extra)])
          b[1]=0
          for j in range(2,8):
            b[j]=mul(j)
            if j>=5:np.maximum(b[j],mul(j,extra),out=b[j])
      else:
        for j in range(len(a)):b[j]=mul(j)
      a=b
    return a
  def fixed(root,back):
    a=np.zeros((len(root),op[0][4]))
    a[:,0]=root
    history=[]
    for it in range(41):
      y=apply(a,back)
      b=y.copy()
      b[:,0]=root
      b[:,1:]*=1+inflate
      b[:,1:]+=1e-13 if back else 2e-15
      if back and not term:b[1]=0
      if it>=7 and np.all(b[:,1:]<=a[:,1:]*(1+.8*inflate)):break
      history.append((b,(b[:,::13]-a[:,::13]).flatten()))
      if it%4==3:
        V0=np.array([r for _,r in history])
        T0=V0[:-1]-V0[-1]
        p0=np.linalg.lstsq(T0@T0.T,T0@(-V0[-1]),rcond=1e-12)[0]
        if abs(p0).max()<32:
          h=b.copy()
          for (x0,_),c0 in zip(history,p0):h+=float(c0)*(x0-b)
          np.maximum(h,0,out=h)
          b=h
        history=[]
      a=b
    assert it<40 and np.isfinite(a).all() and a.min()>=0 and a.max()<128
    assert np.all((a==0)|(a>=1e-25))
    assert np.array_equal(a[:,0],root)
    assert np.isfinite(y).all() and np.all(y[:,1:]*1.0000002+1.e-60<=a[:,1:]+(a[:,1:]==0)*1.e-60)
    assert not np.any((a[:,1:]==0)&(y[:,1:]!=0))
    note('checked',mode,w,back,it+1)
    return a,y[:,0]
  def up(x):return int((float(x)*1.000001+1e-24)*D)+1
  if opening:
    _,v=fixed([1,0,0,0,0,0],False)
    return tuple(map(up,v[4:]))
  F0,_=fixed([1,0] if term else [1,0,0],False)
  G0,_=fixed([budget/D,1,budget/D,1] if term else [1,0,1,0,0,1,0,0],True)
  if term:
    assert 0<budget<D and (budget/D)*D==budget
    a=G0
    for x in reversed(range(1,w)):
      u,v,q,m,nu,nv=op[x]
      def dot(j,mask=slice(None)):
        return np.bincount(u[mask],a[j,v[mask]]*q[mask],minlength=nu)
      if x==w-1:
        a=np.array([dot(j) if j%2 else dot(j,m==0)+dot(j+1,m!=0) for j in range(4)])
      else:a=np.array([dot(j) for j in range(4)])
    u,v,q,m,_,_=op[0]
    totals=[]
    for j in [0,2]:
      cross=(F0[0,u]*a[j,v]+F0[1,u]*a[j+1,v])*q
      t=np.bincount(m,cross,minlength=16)
      totals.append(up(max((X[1:]*np.array([bool(i&1) for i in range(16)]))@t)))
    return tuple(totals)
  full=np.zeros((8,8))
  fresh=np.zeros((8,2,3))
  for b in range(8):
    a=F0
    for x in range(w-1):
      u,v,q,m,nu,nv=op[x]
      if not x:q=q*X[b,m]*(True if not b else (m&1)>0)
      a=np.array([np.bincount(v,a[j,u]*q,minlength=nv) for j in range(3)])
    u,v,q,m,nu,nv=op[-1]
    t=np.bincount(m,a.sum(axis=0)[u]*G0[0,v]*q,minlength=16)
    if not b:t*=np.array([bool(i&4) for i in range(16)])
    full[b]=Y@t
    if b:
      for flag in [0,1]:
        mask=east[flag]
        h=(a[:,u[mask]]*(q[mask]*Y[0,m[mask]]))@G0[2:,v[mask]].T
        for j in range(3):
          for k in range(6):fresh[b,k//3,min(2,j+k%3+flag)]+=h[j,k]
  full[0,0]=0
  note('raw',full.max(),fresh.max(0).ravel())
  return [up(full.max())]+list(map(up,fresh.max(0).ravel()))

def guard(actual,bounds):
  assert len(actual)==len(bounds) and all(0<x<=y for x,y in zip(actual,bounds))
  return bounds
fields=guard(sweepers(frontier(7,'m',5,5,5),'m'),[285400000000000000,87580000000000000,2686000000000000,4336000000000000,136000000000000000,3713000000000000,6134000000000000])
assert fields[0]<D
terminals={}
openings={}
for w,(args,c,cap) in {
    6:((7,7,7),1200000000000000,[735000000000000,1066000000000000]),
    7:((5,6,6),600000000000000,[368000000000000,536000000000000])}.items():
  actual=sweepers(frontier(w,'t',*args),'t',budget=c)
  assert 0<actual[0]<=actual[1]<=c
  terminals[w]=guard(actual,cap)
  assert max(cap)<=c
for w,cap in {
    3:[532000000000000,1631000000000000],
    4:[283300000000000,586300000000000],
    6:[60300000000000,95900000000000],
    8:[19130000000000,31050000000000]}.items():
  args=(4,4,4) if w==8 else (7,7,7)
  openings[w]=guard(sweepers(frontier(w,'a',*args),'a'),cap)
note('wide')
price_input=(W,H,V,rates)
"""Self-contained LP3 state, response and square check. The last line reports the rational enclosure."""
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import prod
import json
import numpy as np
if not __debug__:raise RuntimeError('Use assertions.')
chart_numerators=[326194752603003750883013511200063781, 44640818406324318566305206187851776, 26348487844067109397299701923971072, 3652761917582198652559309471219712, 4837820656369084681560630310731776]
CHART=[str(chart_numerators[i])+"/338419245289454185568890018940108507" for i in (0, 1, 1, 1, 2, 2, 2, 3, 3, 3, 4)]
STATE='fd041e65cd0c3ed244a02083e6bb0bb8b54a01a0a71e23e3cc36190e0e8ed920'
V=range(4)
L=range(11)
B=(1,1,2,1,1,2,1,1,2,1,1)
M=(0,1,0,-1,1,0,-1,1,0,-1,0)
alpha=Q(2**24-1,2**24)
g=Q(1357,2000)
factor=alpha/2**122
def rotate(W):
  y=np.arange(11)
  f=np.array([0,3,2,1,6,5,4,9,8,7,10])
  a=np.array([-1,1,1,1,-1,-1,-1,-1,-1,-1,1])
  b=np.array([-1,-1,1,-1,-1,1,-1,1,-1,1,1])
  p=[sum((i>>j&1)<<k for j,k in enumerate((1,3,0,2))) for i in range(16)]
  Z=W.transpose(0,2,3,4,1)[np.ix_(p,y,f,y,f)]
  return Z*a[:,None,None,None]*b[:,None,None]*a[:,None]*b
REPS=b'{Wp48S^xk9=GL@E0stWa8UO$Q%#btb;zoZsn_U1XKZc<WG;~Z0-d;mq26}UT?GPJKFw29d5_jooj%H*=KP>;!!s-gg&(HE7fvRs)F?ZDA)8jZYmryhM4oJ}ZWb!EVK^HmZYTwITtY99^jzFlNV~2BPfAClr-v3KcpZDK|WJsjH_)|+QZ^Ck@g`tQ*L-G>EE3dItX{<`N>>w(@dvMJ>_^WH!9ffyxW?T(Z;r?-p^zD*f*dcH9TFv)qVlZu|?;T1rGD)Ee7~U4zal8}6c6k>vH;W4!QYjmOW;QiB2rf*DH`<5VL>GOl@d8UI=c%m5_v<7akAqgv5^B$Vpk`CA-7am>XN3pd`R|`zLi^5rp7vl6;IzSo1R!dX_taHHqnA~*R54+C(-r)xr)Ebt`cog;R#}O0ztLn2C9J~_f*Ne5Or?=7?LObScpwbfnTU9%Uob%_qG^IWoDtjmUL<j3n6nhACvx880SXtaI{GqK3(pT0v|zu2`q#u^+_Z@2XhMv}^6n<B|Eh)9F{1$4T7MhStETYONWF%h=P>SR@$K)zk6{V<{%70@^Z5U7Jo6mDqtfe}tXjU_YadxW0E{xEn;z$CYeYA7Zr(#mrz!c2@>>tVMX}g;k_3?eUh`ezi5C=KC6-Gi#7+uDn+m^dGwk(7U*?~JaY~2lDC}p+l2OzjE%&Cld?*s_LlsCd(oh({+i0v0Z&z3imnI&krR)&^9MS1^1JyJ9>X7E!j8cr-xTfR?r_{5#eW>h&e0AGzKFJ?jP19;aol}6Z@t0#N$1O?XGcFSgJ#6&OGXZ1LFdRl<kBu6wv^Sb*|09~mIwyzHZ7j%(OznexcQT}aqsIIE*qPk;Tv!ZNrx}1X0fV&iI~d^$f^4c3xJS-HA4S&DwOA%8v3x7yE)Bc{c3KV1(PVq}3#UoD;sFY(b2D_-RvpDB^c8}QzJzb2*%Z24o^0B$Z``k13AUDI!)|{7lAj#&Vwn+DJIymxmK$(s1e^}yrH1};fpdK<V5T_*gVlG@9S}X({Dw)bMmn^3h>jlC0l1?wcF8+<@fHxeVFl44RN-AV;hdP3Bp!zegBSnTK+D3*=o~%+lE#xP?2nmFww0-1W#^riAbN4osL6v}T;o%Nz|{o7nMK;L{;!I;L_pBYUcFdw2%il<s3PDQ#E$TvWQSR9{UH@DmrE73;EQ2p+;qQG$K&U0<%d-+7qDzA)d(jYOC+xEkAVXfwR0`eZEau+r-63j((3_~Fe))E&wK39SKcww3`az#NM^IP5LB?Jj>`)8cI3{!!<?Vc(YaAh4i11RuB_FVRt!M;02Zcg7&wJ%M6^Lz0blK>nJ*<pH@d*elVUdP)Yrz7i{Qn{WdUH9M01k=@VT;zV6_e0<$T!Jh!R>-OxOj@R*2rl=b;p5YjTjE6M?7^eiI)2G6D#@5-F13@A^j-?{U0RD>^>d+DMw}Fqx85o5RsG;h7H(thiU+2}HKLrp|`w)p_+Wfd04EkvMR&3I_Y=)UTilUprGRZOX8skP^J;zO}j}mgKB>G`{fQ@By$Xux8p+dESic%u}70I-|s(@B1~U5}sYqW_zq8u?xT^I2hlA<_bG5e0Ob58|gU@D!S)VvCZ(`g@pi%kv}MmcQe<B!U^xLKD9ifSuWv<rH|aMO8E3`C17n=RdX$I(_}v(A5`SUAzN=fY0W6$r6|M+C*sj9zqRJmsz!jwd}T)l$7O-uR3o2cq|4@a0sJ0Y{3(I=vl?$1sY$Rq2N^Oc)l4jn&p_fe6dh9gAo-Q9s<+I)A@@SP6Y>SY^v;o&Q-GjCPcgu6;;07tFpGAhBS5UA+;wO}9zUG!Yz~+qM^+v33`N=ihZkc72DE{eSqil#m20X?4QliRKVs*y(O?3{!VWszf~}jmf#&QYvq85L<i=Dxmbd5L4jQRuL8}3<=EJK#T#l4X{e_+_WxI>2r+UkeeGIb>t>>3FwP>Sml!A-Z9Z@{}k$2oC^(6s8y|Nnu>`}*CJ7EvRyxbX!X`08E{;=UWh9-jmK$`agPiHizASx=tw8St61Wf;x+8*+D+(<qwVf8D=C!JuVUu-NYTBR;ivZ8(CedfyR0AVk;+`Ln<jr(l%PFsr;4)xxU(e2U9vF&uw79UD;=ws}P|E~6johT!muyRW#+4)O?IEy4Xkc(%PUMA3E&QjO~c|6y4V|&6ru+#Yforz7`lZ=g9;z>w3#|yEKpAsXg+^>;sv|Ovs0)yu`Fqwu?H@JaXd#Ym9WAArEAh!f0J&w-F%3B$+kZ~`Poo`^SqvZ&;{@=ESBcC0Cn4Z}W;xX?@sDZmJLw14UVX?i7OA1LpW*Z+Z!BYN6>7*t6A8LT|RtZM4wHT=k8Fc+a331o7Z9BhRNC0|aQNDmLSkhrFw-e2Z{RZ5RRL-p81|mhp_L0IYBJfsc9e0%uN(RV;sGd|x$5g^8e^!lGuknVfB#d^>OXfFm^;kts2UGZ#p4vk~wyQ3fcQ*sU+(xe=88YY?7+f&)A{Z~@6#>$u9~<5a)n*pDLh1QXLH^X_jKT1S*?MAekq_+g)-@rW?!@A%u8xfZk?CNiN#Hxd%;5oFqk{{ZHUEkwc>QqhYt4%8n(>7a8#GOcBJ-(ni%FG{KL20`Ic*I}8+jd3e*FYa2TrJ_u8XA7H|YxU{^c9kfD2fEq)gL~+U83G;{i2*VmNjB$X?z`TQT$r0jzX8d>Duqv`}%UW<I8FcMNX?)F7pP-5<tSo-96yH;-{!C6j0+$52r6X4ljMtbxYT#gettDhm>Mr5R#*y~7jA9w1B`Wy|lImw$;i4z?#&L+Z+r6pP6eb2WuLmREYpgCKqKoH{syN-SB;h@el|-42d9K8hBmDO|NKU~0p}Sfrecj)Us5Z%X@QKwQh@4a}vkX1)7C28WvSwV40~+~_M|wyW&-s9LtcX;Z!-ZI^w^R#}?06`t9BF_?sSUs7kC)m_h*BE%FgO2|D+WUlutgU^7m%~e!O7*vNXV=T{=P*!ab;))spBu|z@(0Kp17>al)nt<ML={LKZ(Yoe>U=KG3{jD&VqItY!FORK~Mc|AzC7C5s>gv@^QHQ6HaE1Sr@WpQT&W{oUZu756PZvp0LX}EtmbWpA7tx1Csj!R;k||k(j?JjyXrtB%ANUm!F9u5<Srp5Z{P4wF(Q;F&hhV}GN<`QLbNmNxx`m#4Nj;8#|Cnx4OQD1iL|L??GTUEv@4wVd@Nxj+!x+qpm+(6SL`#x;26gu{b{!j)+lJ63r)R$04`zDgg?toeHHw;t>7s);glvJzs=0CmyXNu@SGYFs+Z<bvQ`*=og#qa%<k9gLgl)3{w8JG<-x4Q(=u5o+TZqqI^xuvcs;SLbdeivNK#O{*dZqCifvyXgRK+Y|v-uqzv$0IyCIs}jW~wlX<FsS{y&AM}_ud#i*F|h;tv2XjiDh&^nlXGYGEd^AQB02l_V2e}&4ju-tBudKC#7e$MG6bU@ztNJe{}8_TLoB1xE=Lldo)C?eve_c+AeGCNg*b#gQ`lH>1Ih<9=MVppUKz0o!D1Zxpg0Jcx=!`Wk$6~RfNy*beB*ThHCkXA+J4@W|1{Idz3x{qI(Nsh9-}ME(@=?q)|A<5kJ*2OK9WA{P$7W8y^|pctHIw@G}a_{J?YKec&j6se(gTH8*g6XB?-@Ge5$&onNyk>|t3DiGtAvEczeRP+7{?b3dK=;l5XMJ$aO@q}*JmIm-!c>@Y0`!Fof!w6&m8xvwZN0f<5jM-x;n8>b*d9UU2t@c)MLrUvh@4o+KzYt&u9^QJ1jt?%A%PWEU-qm_41dCQCunHXiaU~`x`s%^!4k5kHjEd-wv`TG5=!Hi6AFY~Xg<6o#<&HD4J1h);ZFLo%WF@MdmJLgc<t5;G;AQAk81+@bh?tq`cs9Gbr`KM!_(omx>i%x~&$4fxAOG0&}iC$JpwoSyd6+ezg?^Ht<xM|>)pyMWrt^1wGR~ZzW?yzI#`>?yl%9hjw^10%9x^`@)U<3FD`snBe_Eo!YHz7N%(Y=nXw9#$44=HKDGEzRXD^kG&Ww;9d3$a;w3vde^zFVJ+Pu@eed-Pfk>PoK&(0zr)PI&s~_(A^u`SuWq1x?n{@uFdX;;0+alp?r_$Zw7&4Xe4bPG@NFm^uZdg%m?_7e1JuTwP;y&!-BB60&un02z)k*m(&_2_o#Jd7>Xa%WyWI+twLgo*oj4PDIMW2g!i_8+-PMSyzoDy38_b!MLyuniGf9p*pf~7<4m5`zQz>lVwO2<NQepFP}H1Ypzf8c7D`_ml<TQftd7urIu?vs>XH>NPGxRKZ@ecuC$#{T7518YsOU$FSzKY6I;C6rPSB<4Aq_0g~7MtbE4qJ5)X(6NQU<l=t$en0od%!-Kmedu4*J%Qe|FmU;bOsbMMs`pYx1BxWTT?5>*h=MFnD5v~(=Wul%rN{Zjm98ICFr_+2W6x$F#qrx!dhJ#aIY3i^fxA=<cel6R2Fk2#t+Ah)ifmc;|38?y7adPmdUuWA7d9xfvjzUnIwOw&4ZliA@Pw(Yfd`EIj|W%9oJ`vhT#d;WT77j`CwIUFqjB$yh9B_LdeDe+M!6kX|e)4n&fo{joZR2zkp-X3`(kI6`oKxuIANv~Y<0R>+iU-zL5I1d$}0abc^3-s{ErvtrpN9by2X(A4|Mx{mNMGlgl0oNEgAgpmcHG<`ZF_Xf#>p^XU#9E#-EPZbTEI0`mMpZI=y-rkhfn`+eC!_7ti$6dSigZWxmkBw{%c4M|6+C*dY~C1UK{0`1M*`)QbDeg4VU@G7CYe`K*`LD*1EU2np2^O9_5-dhY{^W&fFZ%Ud+CTbFghYhYg}@wW6^p+Xb&&3-|5F`HO~?<n%zm;(KPLYMT+?8FNYUel{dGm_3~g<&9YW?F5UrEXKHwM`4z?gi<b0-bc<FgbND1Py<ZAs;LR=Dx-YzjnB|ub<1hrb(@6iLFa{|0{G*3_pRcu=zt~4ZcVF%}BY?m73BjSKj=hI?00oK8rBO894eri?=Q-cKeq|eml4)T$JyaDF;}ux8#^@4tZi!rm+TXs(->Yl=SuqAqxc+8HvwB(-el|vuV!RyL8{IYrWS&FJwY#}KlsVOI=;M?IP$#BEC9}rZ^wjHJ_7EY+PPLjoWe0V7A|OeENX)CVR~%4OMz0Os;`g^w0i=hC!+n)T%<dC~1l%UF+<$^=IinXPJtGrD8|UZ$VREo)ay`C~)MNP{ChN-SkLM2giL^FFeJzpX7j(%&tpXi_qMrp>@#y#6Ie43hPVb~EjyAaDQ8L*X4AT;u&|9xbHP2=aKUY!*p4(0A+aBo@AC8b>N|kMz0c#I>YS3S|QXC45lg&u1iDZ$WS^=*NPlplh-(R@o)bEv?So2d?inF#ly-a0}Vj>;uY~*QVM>rJ3Z&+AY-Ddjq$y!A$;KA4*OQQ?4@kzu=YI(>{2ynVDh~GlXGweKaBgUqxG7ddnW(C$f%VOOlr^KuaJkt@mC=)8>JfzMhaagAf6_S{3o&FNVMS7F3e%78Yr-kGm>CGjW|8ZVE{{-JbSwwv7V8{90Bsyl1Ml$yN5dtkO6#6-I@z1f9j7!)xA-KiWJ@$Jp`jr0k$E+_>&rsw)J)Tk$`e(!89)v__dClM6FtUJJ$wF?x65=vUvKnDtLrTnK{(rrHvjd+2ml{~@sN9nE+q6%Pf{Pfa4l)??SzBBi8WC9Lp}bUX*-Q8{F{4Hg^|yzY9e|umYtd49GkGg(0K%(wtRU|q)cYnOSUs;ICJ*j?D@g`MvjR%I!s-hZK3CzO&0fS4@4qI;K&fjbDJxJwZU<$*>mDa>sE1m9aecH#m}9ukw#9aHhb9IbT0$j-{-}J^@d{<UcJ3iiZ89$2iVv;;zVy9-EasW32WbE?ByZaF51Clnq@B>1YNZ@%b<SfyRWB^<aRgc@3_!-KZC~DgjPijny$)&Mt*ox1Ydx<89Vj?$SDt#+n#pP0pC7RLe>q6}BU3y^AQjnu4^>2mM~d5Tx#nNgH+5+&S#J`v{X&f-027$+Vt;_M4E})}cUG*50S{ID$W?-0kE$G=d8kUwPL01!T+ZtS9*VdZpV9FO2t4|BYqQkr7|?ReP^;FjO~yORwGNL)feyST?KuOEpqhbn#DU<S6CS=k2raepW)Eg0)G;U&i8OI2v`x-gkIIQzh6(lY4lgOV0qvBk=XG)5d6A0?hku9ID$bx2`ND^)eL$Ehxr7{G`6H_DrV8yhRQ8)!W`>%h+#<DHi6~I?dQB3(m3Ml{$mjj;IaO>&136<x<n57>mw4yw>gNJNUO?$?=5O}l8bQ<oE#=w!<ikBEo2ryCU}<t14=uJ!es`?gs8H2((W7UvJVQggWqYU{IJ|YTrRkkJ`CMqz(-W`edQF`USrGOrau$>3TVb7l<@5KW45O#Q@)ecBmO2XWE+Lc>hc;MfHK?5}rrBh-ki8H>UhjQ0s&fH?5Ff$ta>wMY9JfZAETDLhEujN7y(2cgvh$oJryc^yvGMxdq&!Q&e4N6opXfukvb%O|Cx+l>B6U0O<;dkxZuu+VvF)52m8#!E!Z=XRb24KkUs=@Qtw#lP<~|KfSKct6roz1I&m4L_ILS8dSYrCeAlX5~Db$!HwV98x7;fU=dwi$gM7g39urHjR#U&33h_>xv0X=$7v9h`9$`S~t8H&P#_$YFm8ut@sFixO)<ntxZ!VeljE<?k#!7I?pJ+c1<bu$*uE*`)rDV6e>L*It&<2v_HBs-`$<x8^qqS4bz<`6^hjKX7kQt{X!d!uSA8uV4*R6_i9Ity6K{Gp>9F<VY8$Z(nHn>uSZW4G;Og=X^98%6}(M~N7O+5pnmU<}WHYw1bA(<?2Av$kOHNnHh>flGyB>zbF+LEz#LCpYvUL6OLz(xOVs<?~_u;z^T^LPs=}e<qSea(H*l1eTybn60nVgOdr=w*jyM%_}H&`WguyeQ$42vJKK~x(FCfugCVx1#io=y3hUFZZb^a4y((aWX$V)JM@O5uxBBRcK0(%sU<6F!<~CejWd)*!_CriJ^IKhmG1>E%l+Gf2wh6<!?poQdj40&eTnYQ>^{a6wgUPcFH2&e%*CR)ED<~#Ozdqf?v7TE^p3)>UbblSQRhV$<ytMjDFIAGLsIA+hDy0SR6&5DH}4&oz-`4mF^B8a&ttE*6z6ji@e%C}Gdkgo89*%IM<X9B^Z?NEc($^EsO+M8>yvCy8L`O8)g=rVhSRj3rLD;kRnKpR*7_Cwg7}|oos40%$Gj#B-a0q#)S$Ppmxvgey;A%TyrOz6SK5F6BpbyK3$Wo4%U&q|vOt!i?`;UE^jwhq^x_NSP?2~iN~LM$crWl6YK%}QO_JK9cP>@&vbK<ZugA|yEWBSNvy;t&iUf&RSjI*%XjpV_*M2SZx{=k|p@|VsMyHG6ryb@}!A`L1{=(xZ?GZm*2W${Bml(-V6mXHyuNZyqf+Cx8th)+L#O-zqwRY2;JF41N_c=Z%hiD1vMR=jBa_W!GBs{a36~@-oOz?21aj8n4u_>DFy2saXc%`!<DE)Np*b}8kttD*RAXTDTQ<i;qQQv$P%iGHPF#JjdP5c)=K>%v!@huw%<OBr*cZdOpe;Z;G^&WO$YE@vZvQEBzk9bV#D#IWy;XXnPemvB{z?VE#Dr@TNMQ|kT<>s69s6~z$BXznw*cXB9>gvZ0i-4Uj>z#yo=`wU5Uk<4;Rv`Mrklv5jOiFKSqCiLCX$mh*hCVr*urR(9)K5z-^9pUI*A|i~mHGp{ncJe0N3Z8X891=z&Ye{9HP3l#p}bso!TUxdsmnqCXoV77_{5P>*hqOzztdsQy%ECjnC1i3xnY7Gpj=eM6W96evlL*Hzsb_b*VYQTo|-E#K>L>lXag`hfrRZFNc+=X_+!U;mLmsC&4>;n&t^_x1W2?C%DQ}^wcU&Cd65@&)MZ4if<g2X-!P&kp;22@qJzMoVOdeGMCc8prql@<+iVSB2-jE2Xaq&+RF(4Yvm<6N+@?3fP{4Vxj$}v=>Z!_jNs@(x)NR+HgQ$U}C_&<e$;+qY)~WeUGCFd>P_wbZDj}972yFjrFkb_HLz6FMZ|&wsGid?ZI5}{B?&w1_Tad67EUn(%N^K}FL-oE*0OGaqB=>4mzJC|Q@5q56j>^Ed!i046)g7%tIjgfv0%MX8BA)`PaXe!w+`<9%bC(Q)e|dqeh1+IYrO}Ito1)PF>_}7Mf?~)AciKw~Ls<m$z;ijA@DUXHGq_7PQs~%*JWCA6V==WaWDbVsr=n*Dj&WxXb?Q$vTrzhO#gPY~U;jaj@+sN$8t;Nlhj*-SYqGjJ2ncGjlHtB&a<?jxlAo#5)lOT!BbygIL7;g<F@mm8%5DUFDKIzQz#>cho)?+TzkmPyMdRQ0XmCzx>YPNdCC)w|em#)ko-E8XYM6DBJ2L&}Q&ukzOfxa21#41W3^oUgG--w$OrKqY;j}6B*+=yZm+ed^YCPDSngfm9{2t=Z?DBObpKA-3Uet$Z&*H=LEy?_nMQn$<rRzXEGsm8RL-Nyi7j~=QHXh@1rWTOM7|$M_=pulolv$1V#ZalMimw3NEO7aEtE{%Cr&&Dh;i}^)j)v62I)$-9P{2*vK@k0oxR5n#(jY+|@;8bFk%9shLWkv?-Y@iurs2i17vB8(7n#fbK@lD(y4uo9IRj#wG7!nG7^Sx0|4iEa9NGGA|9@kuFbRE<s?HJqDc2@36>`DqR6O9)%~3pE_fFCtyd?ChZ-YdC#c#k~wzhuCt3)H=3DzJ^q=B~R9}1Q1<s`F(wxS~^zTe`ac#AG#EPZ79a)5F@154FPQUz`zMec+fl*&Da{!8`{?gwgYqe3;PX9&B0U`YFw+WbpyKBIea36pVy6Bd6rynqRmr8>ySy<36klh+v3TKgO`gH91QIK6~-CexGvH3aMz>^9+(Ni)`LFx&nG4sR8_y|>%ck)#P}VWS*=b6CLY9$y~DyHQjb$RxB8Ip(ge12Z#D*o44IBb87Af1gi_Ut)8DUd*afPANm^j-0I*dl<-e(yHyGb%(3vr)5ZHS_OV3^@_X%(QW+2vsF((K(qX2?^Do=Fj@>MF<ymwj!Sw!1&rV!-xcI!%a`$G|Kn}+KU(-sObtrkfYFo^+BdUzWZT-Ka+alZX-#ec``%W~Xpky|I3`>0<JW-WMt}~MFLO!jg73fa=R!>Y(4OGW4mg^s$^m`Oq~;t@q@|%A+U7@48>UrC1D(447~(tzoM^4B`$-eM7ylg68t@tp0>F<f^7Nwg3Bf47Rj8{&Xt$V{^`Yi3KgLiU1Wrk;Cp+UH)WBPZBIsr^kT(G+@FL?K43o+w>31lA0L=3?|M6#fK5MnLFJ}0;g$muY?KYQr)ZN8-ol!9hPN0DF-d8#QdrK3)!0f7|A05}SSnF^woOF=P*SkBjpk_*7`Er<QB%`H9GcT1VU3RRbXFcFR5&vJuk~GsRF(lg^0S{i$6q;%=%Ml&J&O#91h0*%nhr^ASR!Q-{*x~Yv6_Neey}@b@$VI7Y{A-_>apa|1(~+nIBasF!M(rK9Z+Gv5grNM1^RHqQP_!HfP-}g4ZKFvae!oX56-u%eb7N9opeU5{NZ|`%Wx(J((n-|1P|}*@U8HAdlxb9^<6;jZ*j!DJ_wfM=t($E~dY>B@tfLqo5=nty>!W3s<G3%FS6uV2z;}daAfq`eZ}Y6#B-!SdInCDV?fz4#oL~CtEG;>}Z0J@z)=DG5l5%0l*m&y)kOx(=ADf7BrY#IzUc3QA5g;D(c&_WLkcuPO1qC~+6MKzXH9L?F7cy1h6Tx|;I%`E_xqYfP!R#GQ<<u;y#&d;Rq<xt#BGB+<<k3k}KnN~B?sMfTK&C7k!}6RT2;bMWetRA)mmIuB$|-Vr82Fr0r6Lb~Xoc}DKtD%xWBPLCfDXGiSd=ybR$fCbo3Wn6H2(e=M&!xhmp`z}guRYR5|^V!y|AH4bgVRM;Ass+ry>l*wNbL(3h@ZF$7`ic0@VS@l_4?Yd`ri+*K(HdRi-Z-!^8v9@8&#gl;pK!HtAN=BZ1>6-d3C?xRt3Y$tPi+&@YrE4pXm{{+Q2C8Ej0V&GShR8l0s!aa5T&06v9b1aB3h1&TV4jg(R&N|P<i#r3^mh)`-_p54ofapDR(+{7+J!AVQ$P9H?t5@>+`UhFXm9QkLf_U#(Mg*_Avr8mseSvUu4pN}vZu?&YYI#lV`vrNsTUgr$9KC^pz21W}<n9dk0>DLA;TIaa78b4LDISK;B-cDNuF7>=ic^ds%X1^stYqU+FJt9UN<F&(46FRj65#fGf3De2vgXr<*b&|P+5*^k}O_R|n;D5!}k2YopV0L8d{pO7WmLSZCDOIMWvuqftIjyD84)r=knau^T8v+lqE-rR^`6up{G26%dqHpEPB?&Lf*S53r_M;}>{pm$#fVa;QHH4SjG%Iq{r94h<N3JS{vN5+`TMD1?b>I!MEf7qvuh^dQVpWK3u?$+UnQLLl;Mq?=T0H>R(VUS*9wj7`n|^z8d}{T!OBI^$6Ya1wtbVY&H10`ZY&WxVUbL8?1|&FHN_?C^{2R3PEJ}dc9&)>IQ#bLOq>tL=xjRp>9viE`9k<@9v2*hw-k-_3Ghn@lSLe%TAZfu=m{fRws)6#JF-;(ds>V<yS4*%0b~afG<`roFnnsiMS_I;#9WZNb#%3P-NPtIp(i89ny`)d5B3h*YO51X^M1Ll058aB`F>LXq)&JQ125Z0lEio7k<Q&%}NlT<yEzk?xpsR*16zCA!LNjCUxj$CXX5sVyTd?}d^h+>=r&n1!t2i%TTvk>C-Y;FYq%bj>L9iOf1lmhOd>&Trci|_`*;`O-4<8m$5dVotqaYXLT?+OMM4kr4iJOFYcd(-Gu?C5!hB}jz0utLh7MGwOih}8;sZpY%mel1Cz&u&1$YBt=OkO@VB|%BKl!#HEs8$22=CbI~AO<ML#&Ca#PS~nIcymM{zi8bE@KZHS0udjNmkI8DwR=qlINo#09~(%Cu6Fr2#ZK=TuF)n8|D{3Xw(Gda^KzpwG@E|ID%_MVOM-L7>S&Q<wqS^aLGRbjGWt8!ufKnAv;n>m<)+Czw+SNbO-6HEFp=~h?(AuLY(Th4aZTa^9p?CZ<&XGklIl*ZkDR{l{Mn-BbRN4@iv(021dOXc;JVGX`;3Ce*`h9j2E|$cJB0n<LST~=q=?vR;UT`J{WCdv@iS^cGl7H41r?aR?>^8xyQI52g{-t}UQV+RADOakM=R36u6AXFSTzO<)Ur(aI4CUx6Wk=z(C>$eD2LU?lDn7<1#I=fMD1v+(pMX}1bPFzL$_w7^4o*CNQ~#gF-r`)sDxhOIs|j`1)cZ&92^c<AV|BTbEmR=Bb|ybcQ#m5hsY6@ZKv>HNgnHLLo0J-E4mMZ3Q3o<m$SXdsKu<m;E^Q3>J0sTl~TOGbV5hn1<Hi<;jd5Ko#mb<YN(|aI)CIcn?Z|q6}_I!tq|fAB&l%S8o4uL#;>82EWC4Ody1b|!S`yN1f&`jzsH9pp1wCWOjp}zMB`FsDebs9UZ#Hz_7)!Uq*X(E$gC#<cR6H?XPf>fd~r~LPnaSd*D)N#D3O|9_Ab_SQH_BSVnH;ayC>+m#E}T`_z34|)s$5w&4t|B`-FZWox0emSI#jJ>JK}yH$Wg->&hIl7cr?svh|~2p%bXls$=b4A{;zmT1>A{Ni7=&pGrn+jw!vccZ%EqjPc%TtrbOj2eqwx1!p^m^a#)y5wkP&A<9I8s2{HvlC53<k6|8dt>r;1RbRgM^CcRgPfK54)}52-lBQjFp(GI}b!Jj)f{ZMO)wM|A*FDVBp4)K1ZErO$`|2}Q;sBS2xNO=R|EFcyq76TLb3Zeyq85xYq`N{Y*?Us(XbAsAT3%0BVMMJtcXsyw_+{M!ryDyhV#)jWewiGqF{x$hvO5|Fn2RBj*uLT&5E<_P1Z`uL$qr4Q+8soGsj$QUN+<M`0JniCc#%L6-ga=YH)40yel;w3`1cxixD%pS=}S!zqRVy+Qc00gMqww5Lj7xLNx6_(E|Wv@|A$k3fB<XD$hp>B+BEN;f(sY-#8uAxSsc{qu6&j9<dLN@Iff{?k6FH(Du#J-hnx0nN=nk^T@7TxrphmIux3Z;)cN^gq>>u?zq%17OJj}^E60ch@!=rOuu63uKR24M;t-8r#VsccyEGg9yxerJc$#R$&WpvP?jj^2lB5418Q5)WpX&yyEi3KAX8@D-2hG^3JloH*?qOt&{el`zFC#RMv@%`*wRLi7xeQ0}ZC<tE8sd%D!4&jRyi5W82IvU6vA^_C$~6qL%pmlG6i#OQG_iKeYrhROVE)E0lavfGm147GnA$lee)as6I9f%HE9%IG>%YfGQa#~-a$8k%&alk9W1*>f23u9n=NB-QtW=Ox%*^3}mSqw(B)=eV-N}W%<Z9#Sb*TYsZ3D4l{bdkXrKjIx9aF?P474iq88NAQ@eAhg@jg+NBf-4>Mr`BPuwbz+U6tNJ38q>AT09p$;Us+_2>tMY@c2sY_yEQr0-A||N=N4~_p@JGG|i7lFBrA?e*`^8Tt#IZ)r{`wPj2ij`@!f%s^<ttJ*sXbfX#`|{bj)Qu`&Zax(C57iaZJ2Q0mpLnM>^g<Q8>@0H~@=>#sp2c&Z*-{&%GXv}PYW>i3J|$7m&Rtv2Tr3fIr2fEH8~KS%CqHc6eQDZ&3%IqG^fS?F7~wUZhmjO1HwH&yPu__k%`3pU9H&`yd<Pd<FpMr@FvI<y(hbyUrUf$c+R2fVw9%wME9Gi|eoAWb#zZfJKzv8?XE)9h1qi*i0aq6-{{*3TlTpkC#%fd5QePnj(<O}|xcrFrxLY$HyaVZ8Si6^}fP`$@}gR)RiwD~!(J$`hq8b!UVz)S_d%H;ZuyMSs%o$V7ky0bnBUU%mMVN<P)GR^JJ^7_;NZrsAZoP2w@qAt&~mL$Xe#tp6*mCN@6ff(YWxk&o+{-kLa3it!H%a#6q){#_w@z2;=}&wy@}e$2gf=eolh{pPcY{|K+<A8b3F)!ou&A3Xq6{P)+g*<Uo&`%!w;qLmzTpUS0^=B3RMeClU6o#zOX8iGG#aJo$yy*;->u>$BU)N{8~bP4b`7B!<Cs1jLhKlv_V7!vOe<zJ?yvBkGkd~y;7`idTW^vIJ?8;nieYnWxgs~BiH(%fBe7&Q#vC^-8P38dv?g#0^Wq3epRF7hYLHBE)uYuSaJv=CCrSUp>JVc#O-XUkbZ2<3YY0NOHDWPg}`4MOBPcuo5s4tv1^aLXl)8cFba-^iQS)@%*C-zo^1a9?dn_6G*B><m0;yqw+Zgn&Z5I()&=_ydQym(~cEdX_8S0SjQ5N^DRxYbtro@Ao!3!K*^6AIMfMRBI0Mj(+XeEBRD}B&)#@l)yD|=%0#D+1;MPO0I++X(N>AJUzT*6ms~U)|Ik8aBAb*w9Qh_Ivi<81lr}xx3HgF*Ey!8Yk*nR;_!r+(srThT1GU8uujq2>N&k7CuD)rvpCrIG%EKD0xFdSa(OZ|N5Ce-uG`;^wbjD(6u$Nt`Na=tjl9>KkIZ)YItuN1{}=&YWXdPMg`SxssaDmB^?`s(ekRuwC(^R5unti)s^V1@$Mf=U$^#KvsYKnzn%|{)TWKig_Rj6XcM4ySt%|D1Ws}(jxN`9rwE_2azsYT!&cb1`p}i506;m0t)+2kqal?0+|4+CNpkLO#Z5QBiym$E0gq!>uLozUC*0wa~E(H$BFDxWALbOFu!#+7!zi6DT8@iz2554=8s#xk9_PJn2ZK+V@D7+n{oDx}la$&e92P=y`yyD1Yrkp~iVn??LxXb@$53ky8Y$NvgC_xtPv3#KrDeA-tL|SthO(*Dm56>eeh_0l4)?NjK-frcB7iIf%JJn&4%vzlTHA%)70pmeHiwNK@3FK6Z>6A$b2}sp$st=?AfsUSWX&TuA{p}|hm@BNwwGW($q5^6q@(EGJCHC8YXKc<LHK<;>z$mOQ0wRLhEPFw0wtMAREH-%ct*glw)!*ZG2EW_0uEBeU-Ldjipbh?>5R4Iw{k?i%-b~tL-^6eVXiwn^*4$GRJ|AQvoZNoAD@%El*n)N9uSs+e^0Lt=Lt%_C{5*gEztjxPpOswmXs^~F*hlJK#v~_9WCx7f0G{Ww)jgFIe#p&8Wr7OD2xJmLW^gshj>eOTN#TPXicFl}PbZbVh4W@8k|JVEcJAQ0Et@irIXS+$-eqUT_Z+s$CMoC;Gf>Vz*>0vDSu>$zzyFtjIti)h%ii)+d(}P=uPt866USc}ZOVSo_XUlZT<-`iVAlrV%kwEneT$8mlW<@OFir0^%G%?BdAc@GQ?+1|@u1dheB&mzeIh3$#igfI?&amrV<z;_m~TE+FbjXw^xfHBijl8tv=cz%wtW3%H=E8dgGz87Xk^0z1ZckAz#M^q=Jij*8ytQ;R9tvrs(3Bh+9XgwiYiUB>00?foHO~79_8cKN(7L$ik3r5pzt;H_YTp(DO=r>7)No(A<Yet8CTW}f`XXSTAMI*PywTNA&R@a@wokFs1kXtZ24ssTY^jZbOe_#WdzCIw!8wi{eCt)RGJh9SfNEtrjCHV8+ISQk{xPL7LEY2DV0!b*7_W$Edmh7>4lg+n&YuWwGckkq|SGhElsa=_do1J3ZP2OjG+Sj0C+DR8IAmi4#s#+Kal6x>FG~Mxf{MQc$_(FK6}84t+N0=-C9ik*;iEDRU5?4#WfV-%&t||5BimR4u*8;H1h`)VR($-JiN?|iP}!kH?semHiupGUQ5b}cH-gxdr~vF$Ev{6+#*|?9TCo@`L~JIWDaUi>b(&&Hkw_!@3ezN)z21HB#*(6FEjU=p$iZYm3)9wE~hu=QQPFWw=E4EpU_`E7yf*&*^jzf=o5@RK2I*Dx*=&!X`uN#vWFDH3%ei)6QBCwZFAzr_#1OvW98oTYrB)<9Df%cpth^fwt8?1?bjxwYbFZii$S~~6)*DxD=2+%UP`51tKUqE>{<IXh7qk7sB@l^HCHAxGtmlMSYQGC8@(z%?c;k#G?Zhby<>uxuB-6AhJ#C>X%_O=&d_r6Rah|KoNqxLzm^BZ@$Ml|))Anq1ijt#5+V~ZV#zKfoqp=cLJ6)<Dp<vvm~{{HwAl1395mhNQ+(OQSG`d6#pajran5m38!Gux9b)tIQ--gt+=WGvr+?2`J>g9It2j_4=biL6U*6QuJozu=&5g3dZ2?yg>$zNF84CH4ht3v{eHvGLuPI|haglGsVeTQV6tHg>&%P)#nm`?W9B>fo<WE9UpbW?Q<s(5l6WO<J+K);>hdw26W|X=FRkxqwMXI^!NiK3VZCQGfaK`xXc->Qk><GL?D8V5>@ieqswqG=jMRb_T`b=<v&+q7vG!LS%n5<ln8TC&D*twtPzelVT{8A11ub#O&BM-u@7f&Aur|_zrUI&+b=njB!nu`bXv8NY$t;D>P>dyMti-r>uj|##lZKetjoYdW^r?Ok7JhWFn7Cf5AAt=L4EKMa>p3g5AL|T(?{%oRIbY}Yf^OK*!6;14&iE9uM4ihxqYPt5khBB?5O^KJ@=GhB6hILc#%ef04KjtvhxBwFh;g3TUPNM<vm@d<i3WiN^e0y!7U6AP{8I^YX1aUnTKD-_R6@q^m{+vnChZ?zVFJI8x&h~dRP87Zc%aKSCYc4OA*u+9BWMXX8Ff)j2kS$h+_P|FW@`mb7h>xcybz7meny~lo1U|Os;`IB%LL;xs|C!7774<r=6D!fDWgLCXu1-8gB5MMwn`P$(2^B|lJj7)Yek%~8n-wv4uxG$pwC#W(4`)Bc8|{^fE*J$jnf3`PVIfBE7nzxx$V}4;!uvoX(BiCIx=UD$-OcUMyu2q|J*<F`pMH@FvH}3CNOUD+ohNO-sl0kJ!JKva;RYBZ0&8Ay=(_9Pw<NHvbk|JUgb8MOzDrt`cQ1(vGKTh`!U)(=_<BW7a&;!-Hk!zr-5F&{Ik&)Fq5pjlPW3+3Ih9={%DEeqohA3j0|MWKrkrcX$H@F^XSw6?0Ki-KsaRgO!#I8^{8ELg@GS$8(PWP*fPoZ>29=N{$Oi`ICA7x|p_Nu`|H>A0XWE$o>P?^gouCGGp3PtKL0xF{)s$FzmG0&pGeIO-HCEfAg<FnPBmOjnqZ$YP5@X#?yLndwy{`qTI`eSLorUs~gA)zA;P8Tl?(Mz<U@tp)*Oz70bru7i{!NCEOVX%n{cVI~9j)^hCM8~7;`vo55k$PWD!)p4+;s9u(y8()9cCpb5+Iy(2oz%}i*m3PPVbpC<fnJ>%yE3lmJ6;$SLdym<HKD!#9>B3q&7RA*dV1I&vnhm@e~HB|K$|4xuxAN_g|FIBQ+te!whDRp4)=*jrd7~89mcBtAW3Vg#*}g5kcI&77!0984SA-#I=OUjtFaD>#x~=^vELZsj`b2+X2qEP|>bVF_jPm&=+rzkVaF|@g%sksh5M-=fgMrhia2k^vX=d`!7e5&Uyhf2$fNTk|c$cgdOh?AX(B%j}dLk{VfobY=AH`q^AuuQb0Eng6-<Ca*6j}6C_P1(|!G~jh&Tg4ToWC@NOnyOl+9q5D%g787IHP1o$sMv#@{$1J=nQS%DiRul@ap=4%-8sK7?rj_@CWU3}7OCNHNVVvw+Fvyh~FCUrMQdpht66`ZTOR#@TKodHXL26KcmiHF{WF0^7stt5jo^HR)IWFWB2B<=#!o(@Wcq+xqQb~^EagM<Z>ul0fC*W<$+(G&{6-P!imL#v(7q54W!20{v7@po6XT-bA5`|o<!_pEHAh`*p;<)*6*1dbmd=a)03h33C3`BK6K;w=Zwi1dbtbq2gr<SD_@q`j|-u$se5$H{n#RFi{ATh%V#jopAApD4wk2SDCm$<L<mx6XPR{ecx~Pta|)lws)J^9`q{G`=arN4sfEyGc1CM`lSCk=v1HKD@FlT?@>TGN|hqQ5&k}owvtDsz4I(1(*FRQ{F8h$cTP^=AzUAsCkqqA#!TltR)1|^7tt96cLM8?NdG<)Pq3&964kZ7M(9r1|w{W@EXODugW)(-ZWv$DCtq3FwU@)`giK-P!{*+^op0sQ&q<m!yzy)PNC-(oSj-UOcXW4*bq&5ZYewCdWPmp3QE$HAvEUby}v>qDK)Kvd%^<63++wfY7X{N0~$>0am@uk+C&!jlVukda_w-p!8NQJep^s@NDL8*S2tz<B`}a0Rat_myooTG*noEs<9lg1^jZnt9}~~3D{1RLIEdt_PACF|@wsR;4Pvz&I}1J~hfcZ?h{%<lYd*op)kR!xX&Di}Q3E&bQi<UjF;bS{PCW=WUl4kpqZ%}Z>!LiUq>eMr!JXR+oBbkPBe%tC-IPfo^?2mJzM%dV`TK`>FN>x}@eU}93!R)5>d&7zE;0zc{ex3?TlHUF_2WGJh24$~ZL$btw~WosNLBuQqe!FeF<OWWZ!;p4#wt<vl(my_cE}KfpiQKSqA@v@nw%pt1DPUCVpP&b;%$tgn$Sh^>|XRj44GfUPck14l^WEQLVTbXozwMr;h56dGureB9ycG(BbcJ8QDD+lGh<)b+zs&|D1?D69``%fWiUTzp~Li_`qkl8IG|%>1Uw#9*&)3G;j-W=8gKoc;y(MCIuvWM)xM;HHE36UHrBReI9bSWh`W9@^egzITsOOAok^+6yPzLBf1}2!Z^hY}?WtI^M23k<8Y@aE{N#cm35l+M=aTS6z~Bf0fpkZbHaODK8ukBpi+$rvxS<pwG2deFQ??h7R2~3s@OYurd#Am1|M`ER44TAH2p%&`u@*4@$qUWs5=|640dkS+DVvF08AEDuCJgt$2%UGLpl3r>&Y8kAm#hf><Ybo$by`Q|c=Gpb=yG@xi>d=#Vr}5^nV%`tDLiFR5f{7l2;)(^$3h)(0k#yZV&Ts3FC=AHYA9`U*PB5Fl{um*U!t`)4~CwfX5b$Kr09CiJXhAuFG%};JYBF29RD*NXKvQHL-M~%mK@wI*RCfzC50YY+)X}WCPoK@gseG++Yx4?0%9$8?Hc02w(+96X#(IPCp_KR<@>=}1GM4g!FBAic9ZeZ&%(7-X&Ur@FcHt0E=>!ZjF2)y2D?B)D!z!h$?eA>8vdvq*=;<0<l<Glrnz#k=4XKXmK0lui%l$lVaO~Nc@8eO3+OlyNAw}RKndA}4)m$T%q{Y9catLDZkyvL@Q{Mfy6PnnnPd>^nJWf}jg~ts)VDG{T}uJ+8M7UHcW*oOUwm6EKOYi6DtcX;aHc51DbOmOlf%d%M&kNc>`T@*$MgKV<`*HXx_t!}{6rQ5W{p&l*JyT_@+qr1+&JR@@I|SLM5iV22;P{Urh1ED>QRi282rYASzE7@v(*t<3!u1uK`iU{9s>M5yB9PQnD1vbZG$=I1+Mg}bdRSU+c)DWtuhC&^RR$Q65o>``Zw`(TLG(`@$M5EwfcQ$ATXEgwx4%F>GKLPe(Nqtc%vf&zP%KU2s&c0t4YZiSi$$v)@mNCx*{Nw(3>2u6sWXE8VEzzHM>mSjH5vamCFZxYhrzI=5ut?rg+bk28A?C+k}FMQWHhjUcyM~Kq{8Fei``nUzj%yy7-z<OQx$3-#IXc2O?#^8rH2r;noZ34_NAla5MA}F+(@K%%n)u!}|6!H2?qrP@aF%<$$HI00FmgfQ<<N&bwaKvBYQl0ssI200dcD'

def recover():
  z=decompress(b85decode(REPS))
  F=np.frombuffer(z,dtype='<i8',count=1848)
  pos=F.nbytes
  base={}
  for mask in product(range(2),repeat=4):
    d=int.from_bytes(z[pos:pos+4],'little')
    pos+=4
    l=(2,3,6,13,30)[sum(mask)]
    k=16*3**sum(mask)
    a=np.frombuffer(z,dtype='<i2',offset=pos,count=l*k)
    pos+=a.nbytes
    base[mask]=d,a.reshape(l,k).astype(object)
  assert pos==len(z)
  W=np.zeros((16,11,11,11,11),np.int64)
  p=0
  for t in product(range(5),repeat=4):
    if any(t>t[j:]+t[:j] for j in range(1,4)):continue
    mask=tuple(int(0<j<4) for j in t)
    d,A=base[mask]
    v=F[p:p+len(A)].astype(object)@A
    p+=len(A)
    assert not any(v%d)
    part=W[(slice(None),)+tuple(slice(x,x+2*l+1) for x,l in zip(((0,1,4,7,10)[i] for i in t),mask))]
    part[:]=(v//d).reshape(part.shape)
  assert p==len(F)
  for j in range(3):
    W=np.where(W,W,rotate(W))
  assert np.array_equal(rotate(W),W)
  return W
def decode(W,chart):
  h=sha256(W.astype('<i8').tobytes())
  h.update(json.dumps([str(alpha),chart],separators=(',',':')).encode())
  s=list(map(Q,chart))
  assert len(s)==11 and min(s)>0 and sum(x*x for x in s)==1
  assert all(s[j]==s[j+1]==s[j+2] for j in (1,4,7))
  assert h.hexdigest()==STATE
  C={(p,tuple(q)):int(W[(p,)+tuple(q)]) for p,*q in zip(*(v.tolist() for v in np.nonzero(W)))}
  assert len(C)==51174
  return C,s
from functools import lru_cache
from math import isqrt
state=STATE
S=1<<272
A=Q((1<<24)-1,1<<24)
c=A/2**122
g=Q(1357,2000)
B=[1,1,2,1,1,2,1,1,2,1,1]
m=[0,1,0,-1,1,0,-1,1,0,-1,0]
d=range(4)
p=range(16)
r=range(121)
zero=[j for j in r if m[j//11]==m[j%11]]
V=[B[j//11] if j%12==0 else 0 for j in r]
legin=[-1,-1,1,1]
corners=[(3,2),(0,3),(1,0),(2,1)]
bonds=[[(1,0,g),(3,2,g),(3,0,Q(1))],[(2,0,g),(3,1,g),(2,1,Q(1))]]
def contact(i):
  return [(a,b,3*k) if i>=2 else (b,a,3*k) for a,b,k in bonds[i%2]]
def verify_geometry():
  cells=range(5)
  def phys(x,y,t): return ((2*x+t%2)%10,(2*y+1+t//2)%10)
  edges=set()
  diag=set()
  for x,y in product(cells,repeat=2):
    for a,b in [(0,2),(0,1),(1,3),(2,3)]:
      edges.add(frozenset([phys(x,y,a),phys(x,y,b)]))
    for t in (0,1):
      for a,b,z in bonds[t]:
        pair=frozenset([phys(x,y,a),phys(x+1-t,y+t,b)])
        if z==1:diag.add(pair)
        else: edges.add(pair)
  grid=list(product(range(10),repeat=2))
  assert edges=={frozenset([(x,y),((x+1-t)%10,(y+t)%10)]) for x,y in grid for t in [0,1]}
  assert set.union(*map(set,diag))==set(grid)
  assert diag=={frozenset([((x+(y%2))%10,y),((x+1-y%2)%10,(y+1)%10)]) for x,y in grid if x%2==y%2}
  assert len(diag)==50 and len(edges)==200
  print('physical period test',len(edges),'square bonds and',len(diag),'dimers')
def spin(a,q): return 1-2*((q>>(3-a))&1)
def swap(q,a,b):
  return q if spin(a,q)==spin(b,q) else q^((8>>a)|(8>>b))
def invcheck():
  ladder=defaultdict(int)
  for (q,v),w in sites.items():
    assert sum(spin(a,q) for a in d)+2*sum(m[y]*legin[i] for i,y in enumerate(v))==0
    for i,y in enumerate(v):
      if spin(i,q)<0: ladder[q^(8>>i),v]+=w
      if y in (0,10) or m[y]==legin[i]: continue
      u=v[:i]+(y-legin[i],)+v[i+1:]
      ladder[q,u]+=(2*legin[i]+m[y])*w
  assert not any(ladder.values())
  assert len(sites)==sum(2-bin(q).count("1")==a+b-x-y for a,b,x,y in product(m,repeat=4) for q in p)
  print('total weight zero and raising operator zero,',len(sites),'nonzero ket entries,',len(ladder),'ladder outputs')
def h4(q,v):
  return sum(2*sites.get((swap(q,a,b),v),0) for a,b in [(0,1),(2,3),(0,2),(1,3)])-4*sites[q,v]
def floor(z):return (z*S)//1
def upper_root(x):
  y=isqrt((x*S*S)//1)+1
  assert Q(y*y,S*S)>=x
  return Q(y,S)
def dot(u,v):return sum(x*y for x,y in zip(u,v))
def inner(u,v):return sum(u[i]*v[i]*D[i] for i in r)
def inside(hi,value):
  assert Q(hi[0])<=value<=Q(hi[1])
def turnwire(i):
  p=[0,3,2,1,6,5,4,9,8,7,10] if i%2 else range(11)
  g=[-1,-1,1,-1,-1,1,-1,1,-1,1,1] if i%2 else [-1,1,1,1,-1,-1,-1,-1,-1,-1,1]
  return [(11*p[a]+p[b],g[a]*g[b]) for a,b in product(L,repeat=2)]
pull=(0,1,4,2,5,3)
@lru_cache(None)
def moved(i,j):
  if i:
    X,Y=turnwire(i-1),turnwire(j-1)
    return {(X[a][0],Y[b][0]):[X[a][1]*Y[b][1]*v[k] for k in pull] for (a,b),v in moved(i-1,(j-1)%4).items()}
  if j==3:return {(b,a):v for (a,b),v in moved(3,0).items()}
  """Compute integer two-leg reductions before multiplication by c."""
  k,l=sorted(set(d)-{i,j})
  table=defaultdict(list)
  for (q,v),w in sites.items():
    table[q,v[k],v[l]].append((v[i],v[j],w,hx[q,v]))
  M=defaultdict(lambda:[0]*6)
  for (q,a,b),block in table.items():
    ratios=[spin(t,q) for t in d]
    uv=B[a]*B[b]
    for x,y,u,z in block:
      w=uv*u
      for xx,yy,v,_ in block:
        e=M[11*x+xx,11*y+yy]
        v0=w*v
        e[0]+=v0
        e[1]+=uv*z*v
        e[2]+=ratios[0]*v0
        e[3]+=ratios[1]*v0
        e[4]+=ratios[2]*v0
        e[5]+=ratios[3]*v0
  return M
@lru_cache(None)
def single():
  norm=sum(prod(B[x] for x in v)*w*w for (q,v),w in sites.items())
  hh=sum(prod(B[x] for x in v)*w*hx[q,v] for (q,v),w in sites.items())
  tau=1-c*norm
  h=g*c*hh/4
  assert tau>0
  rc=[]
  Z=[]
  F=[]
  for i in d:
    M=moved(i,(i+1)%4)
    acc=[[0]*6 for _ in r]
    for (a,b),e in M.items():
      if V[b]:
        for t in range(6): acc[a][t]+=e[t]*V[b]
    R=[E[a]-c*e[0] for a,e in enumerate(acc)]
    assert 0<tau==dot(R,V)
    assert all(B[a//11]==B[a%11] and a in zero for a in r if R[a])
    rows=[sum(B[b]*(R[11*a+b] if a==b else -abs(R[11*a+b])) for b in range(11)) for a in range(11)]
    assert min(rows)>0 and max(map(abs,R))<=tau
    print('side',i,'minimum positivity margin >',min(rows)*10**20//1,'* 1e-20')
    rc.append(R)
    Z.append([[c*e[k+2]/2 for e in acc] for k in d])
    F.append([g*c*e[1]/4 for e in acc])
    assert dot(F[-1],V)==h
    assert not any(ar[a] for ar in [*Z[-1],F[-1],R] for a in r if a not in zero)
  b=[sum(co*inner(Z[i][j],Z[i^2][k]) for j,k,co in contact(i)) for i in d]
  assert b[:2]==b[2:]
  for tag,x in [('internal',h),('horizontal',b[2]),('vertical',b[3]),('tree_energy',h+b[2]+b[3])]:
    print(tag,float(x))
  print('tau',tau,'exact tree energy',h+b[2]+b[3])
  print('tree comparison',float(h+b[2]+b[3]+Q(3,2)))
  for L0 in rc:
    print('distance',float(sum((L0[j]/tau-(s[j//11]**2/B[j//11] if j%12==0 else Q(0)))**2*B[j//11]*B[j%11]/(s[j//11]*s[j%11]) for j in r)))
  msgs=[[[sum(co*Z[i^2][y][z] for x,y,co in contact(i) if x==k) for z in r] for k in d] for i in d]
  return rc,Z,F,tau,h,b,msgs
def core():
  verify_geometry()
  print("C4 projection")
  invcheck()
  global residual_input
  (rc,Z,F,tau,h,b,msgs)=single()
  residual_input=rc,tau
  L=len(zero)
  idx={j:i for i,j in enumerate(zero)}
  n=L*4
  mat=np.eye(n,dtype=object)*S
  rhs=[]
  for i in d:
    source=[F[i][a]-h*E[a] for a in zero]
    for j in d:
      if i==j:continue
      M=moved(i,j)
      assert all(not any(row) or (a in idx)==(z in idx) for (a,z),row in M.items())
      for ia,a in enumerate(zero):
        source[ia]-=b[j]*E[a]
        for iz,z in enumerate(zero):
          e=M.get((a,z),(0,)*6)
          val=(c*e[0]+rc[i][a]*rc[j][z]/tau-E[a]*E[z])*D[z]
          mat[L*i+ia,L*(j^2)+iz]-=floor(val)
          if any(e[2:]):
            source[ia]+=c*D[z]*sum(e[2+k]*msgs[j][k][z] for k in d)/2
    assert sum(V[z]*source[l] for l,z in enumerate(zero))==0
    rhs+=list(map(floor,source))
  proposal=np.linalg.inv(np.array(mat,dtype=float)/float(S))
  K=np.array([[int(x*float(S)) for x in row] for row in proposal],dtype=object)
  norm=lambda matrix: int(max(abs(matrix).sum(axis=1)))
  eta=Q(norm(np.eye(n,dtype=object)*S*S-K@mat)+n*norm(K),S*S)
  assert eta<Q(1,2**25)
  Y=np.array([0]*n,dtype=object)
  for _ in range(10): Y+=(K@(np.array(rhs,dtype=object)*S-mat@Y))//(S*S)
  res=max(abs(np.array(rhs,dtype=object)*S-mat@Y))+sum(abs(Y))+S
  err=Q(norm(K)*int(res),S**3)/(1-eta)
  assert err<Q(1,2**234)
  print('m=0 system',n,'defect',float(eta),'max component error < 2^-234')
  u=[[int(Y[L*i+idx[z]]) if z in idx else 0 for z in r] for i in d]
  nu=[[Q(x,S) for x in vec] for vec in u]
  assert all(abs(dot(V,v))<=sum(V)*err for v in nu)
  assert all(abs(v[z]-v[z%11*11+z//11])<=2*err for v in nu for z in r)
  def edge_norm(x,rad):
    return upper_root(sum(D[a]*(abs(x[a])+rad)**2/(s[a//11]*s[a%11]) for a in r))
  bound=[edge_norm(nu[i^2],err)+sum(edge_norm(msgs[i][k],0) for k in d)/2+abs(b[i]) for i in d]
  assert max(bound)<Q('7.08')
  perimeter=sum(bound)+abs(b[2])+abs(b[3])+Q(3,2)*(1+2*g)
  assert perimeter<Q('32.218')
  print('boundary local coefficient <',int(perimeter*10**12)+1,'* 1e-12')
  return u
def field_pair(i,j,f,u,msgs):
  k,=set(d)-{i,j,f}
  inputs={}
  for t in p:
    for a in zero:
      v=Q(u[f^2][a],S)+sum(spin(k0,t)*msgs[f][k0][a] for k0 in d)/2
      inputs[t,a]=floor(D[a]*v)
  acc=defaultdict(int)
  buckets=defaultdict(list)
  for (q,v),w in sites.items():
    buckets[q,v[k],m[v[f]]].append((v[i],v[j],w,v[f]))
  for (q,top,_),allrows in buckets.items():
    byindex=defaultdict(list)
    for x,y,w,n0 in allrows: byindex[n0].append((11*x,11*y,w*B[top]))
    for xx,yy,val,n1 in allrows:
      for n0,rows in byindex.items():
        z=val*inputs[q,11*n0+n1]
        for x,y,w in rows: acc[x+xx,y+yy]+=w*z
  return acc
def corner(l,u):
  rc,Z,F,tau,h,b,msgs=single()
  i,j=corners[l]
  missing=sorted(set(d)-{i,j})
  M=moved(i,j)
  raw=[field_pair(i,j,f,u,msgs) for f in missing]
  rep=sum(sum(rc[f][z]*D[z]*Q(u[f^2][z],S) for z in zero) for f in missing)/tau
  T=[[0]*121 for _ in r]
  J=[[0]*121 for _ in r]
  Zs=[[[0]*121 for _ in r] for _ in d]
  wc=h+sum(b[f] for f in missing)
  for key in set(M)|set(raw[0])|set(raw[1])|set(product(zero,repeat=2)):
    a,x=key
    e=M.get(key,[0]*6)
    repT=rc[i][a]*rc[j][x]/tau
    val=c*e[0]+repT
    der=c*(g*e[1]/4+Q(raw[0][key]+raw[1][key],S))+repT*rep-wc*val
    T[a][x]=floor(val*D[x])
    J[a][x]=floor(der*D[x])
    for k in d:Zs[k][a][x]=floor(c*e[2+k]*D[x]/2)
  tab=[T,J,*Zs]
  assert all(legin[i]*(m[a//11]-m[a%11])+legin[j]*(m[z//11]-m[z%11])==0 for t in tab for a in r for z in r if t[a][z])
  assert max(abs(x) for t in tab for row in t for x in row)<S*1024
  err=Q(1,2**234)
  assert 2*(16*11**3*2**8*(2**16*err+Q(1,S))+121*2**16*err)*2**16+Q(1,S)<Q(1,2**170)
  print('corner',l,'legs',i,j,'missing',*missing,'max raw coefficient',max(abs(x) for t in tab for row in t for x in row)/S)
  return tab,b[j]
def turnkey(l,prev):
  t,b=prev
  X,Y=map(turnwire,corners[l-1])
  i,j=corners[l]
  assert (i,j)==tuple((k+1)%4 for k in corners[l-1]) and b==single()[5][j]
  return [[[a*c*t[k][x][y] for y,c in Y] for x,a in X] for k in pull],b
def square(ordered):
  def project(t):
    z=[[t[a][j]-(sum(t[a][k]*E[k] for k in range(0,121,12))*V[j]//1) for j in range(0,121,12)] for a in r]
    out=[row[:] for row in t]
    for a in r:out[a][::12]=z[a]
    return out
  XY=[]
  coeff=[]
  for k in d:
    t,b0=ordered[k]
    XY.append(t)
    coeff.append(Q(b0))
  groups={e:[j for j in r if m[j//11]-m[j%11]==e] for e in range(-2,3)}
  def blocks(key,x):
    i,j=corners[key]
    return {z:np.array([[x[a][t] for t in groups[legin[j]*z]] for a in groups[-legin[i]*z]],dtype=object) for z in groups}
  QY=[[project(tt) for tt in t] for t in XY]
  assert all(abs(x)<S*2**12 for q in QY+XY for t in q for row in t for x in row)
  raw=[[blocks(i,t) for t in q] for i,q in enumerate(XY)]
  cut=[[blocks(i,t) for t in q] for i,q in enumerate(QY)]
  def mul(X,Y):return {z:X[z]@Y[z] for z in X}
  def close(X,Y):return Q(sum((X[z]*Y[z].T).sum() for z in X),S**4)
  R=[mul(cut[i][0],cut[(i+1)%4][0]) for i in d]
  w=close(R[0],R[2])
  assert w==close(R[1],R[3])
  site=Q(0)
  link=Q(0)
  for i in d:
    succ=(i+1)%4
    l=R[(i+2)%4]
    site+=close(mul(cut[i][1],cut[succ][0]),l)
    link-=coeff[i]*w
    for a,b,z in contact(corners[i][1]):
      link+=z*close(mul(raw[i][a+2],cut[succ][b+2]),l)
  mark=site+link
  eps=Q(1,2**165)
  assert 23*Q(1,2**170)+Q(1,S)<eps
  assert 4+sum(abs(x) for x in coeff)+sum(abs(z) for i in d for a,b,z in contact(i))<64
  assert 64*121**4*4*eps*(2**12+1)**3<Q(1,2**90)
  print('coefficients in rational basis', 'square',float(w),'site',float(site),'link',float(link),'mark',float(mark))
  for x,word in [(w,'ordinary'),(mark,'derivative')]:
    q=10**25
    lo=((x-Q(1,2**90))*q)//1
    hi=-((-(x+Q(1,2**90))*q)//1)
    component['local_grid_1e-25'][word]=[str(lo),str(hi)]
    print(word,lo,hi,'times 10^-25')
    assert lo<=hi


  assert abs((site-link)-mark)>2*eps
  print('negated link control rejected')
if __name__=='__main__':
  W=recover()
  sites,s=decode(W,CHART)
  hx={(q,v):h4(q,v) for (q,v) in sites}
  E=[s[i//11]**2/B[i//11] if i%12==0 else Q(0) for i in r]
  D=[B[i//11]*B[i%11]/(s[i//11]*s[i%11]) for i in r]
  assert dot(E,V)==1 and [x*y for x,y in zip(E,D)]==V and max(D)<2**16
  assert max(map(abs,sites.values()))<1<<62
  u=core()
  tables=[corner(0,u)]
  for l in (1,2,3):tables.append(turnkey(l,tables[-1]))
  square(tables)
  print('PASS state, response and square')
assert len(component['local_grid_1e-25'])==2
def restore_ports(data):
  raw=bytearray(data[:7301])
  i,j,k,l=0,7301,8389,17135
  while i<7301:
    kind=data[i]
    i+=1
    if kind==4:
      live=((0,2),(0,1),(1,3),(2,3))[data[i+1]]
      flag=data[j]
      j+=1
      pairs=[data[t:t+6] for t in range(l,l+24,6)]
      l+=24
      if flag&1:pairs=[v[3:]+v[:3] for v in pairs]
      if flag&2:pairs[2],pairs[3]=pairs[3],pairs[2]
      raw.extend(pairs[0]+pairs[1])
      for h in range(4):
        raw.extend(pairs[2+live.index(h)] if h in live else b'\x00_\x06'*2)
    else:
      size=(3,3,28,22 if data[i]==1 else 12)[kind]
      raw.extend(data[k:k+size])
      k+=size
    i+=(1,3,3,1+min(6,data[i]),2)[kind]
  assert (i,j,k,l)==(7301,8389,17135,len(data))
  return bytes(raw)
def fin_data():
  from base64 import b85decode
  from hashlib import sha256
  from lzma import decompress
  data=restore_ports(decompress(b85decode(b'{Wp48S^xk9=GL@E0stWa3;+NCkC;K6;Hd5}@&Nz<0Hh4x%_O(Zb6~U!eGwwB{BSK3SOx@H^6!cT?P)*|*8qdt@<SsOF?;C8MYcPSe%ASfx6x-vRbJ~upgnWf)XxrhnGQ#PN@nI=BmVkOzVA$D;E%_vc0`Cuy{^atr8(~#m;d2LodxpuMCEgn<Bp-gAwk5mq@OVFHCSYIJk6_6m47jzbK0x=hF)Z^-NLS>Q?E~sTk779-EI6PeL^Qg8Hokn$>q3e!r_{yhqBmg&2W)NwCW+3p2GEtg=lY<*-A_;@z(PVM0~3qfct2!A7mJDd~fem3ls|<v~*UG{P6t&ZOF*Pv?waXwsGPz;><JY1ca~YckQYh25V!_rK}>+tO-7ve~Qfh;34k(&PTZ)mcsBLyhk<3BLR#a95!RGmE@O+W)uMcz|PRo^~FGZ2qJT`xSlbc#JT~*od;-ds%#ww<+><UM;a3&{akis8ok+bC24vN^4NV!B!$Ti{A_|ou7r?HfNY52c`XC(TO^f-*v1ovvXySJ+}>niWaGgjNh<puRH)SB(aPUIoc7lP8A*IrtzqGD6%;ZDI!nHb+H(9JBL-j_a_FBHAsY00Tg<IHC-n05P^%*ENsDtv%$3(89y=B71c=eS7xYjU0!LE~3Tia=90V98XUiZ_O`pm!F<i#&(m>*2@IeXml9jKOC<fkD!xQ`Ek_6f*AeD+sy7z)I8HRJrTC?0^@pW--?6i5}NRlq}-d);U<g8M>8BoaWyq*(01arwPE+cHkaVgw8+D4HZtA?(+F2;1a+(r&>3<s=aN;GK|?RR&1)9@`($7ONaS>fQ3Ej-X@4e~e0M6B0~I}q6n%;~xnoqQzWhkH14*s0juf2v3uU<|eXuaNSu+QOv#I)q;rbBt4#lD5IyBR7tE5=V>)d++17CD$-A*A>2H4j+O=nO6|Td(BV6B3O~Dep^NJ4W|AI&GVe*ul9RF+$Ar$i&Tf*X-nbgjng-~{HZyyL?D3TNPmvA^tm=_gNPvnUcl%U1tPLlIfO#!xJSNRtn{8gA5oi}T#;Pv%{5P+0GP=t@~lO=yTP2+G?4BjR)%Il*ffl2PNp(I+S2l}cMG9lsuF#%wNH$*@R}rw+rE#ClFG2>U3acDC7q5csOMARFi&WQ<c9P!BEd1pbsWwlae+1vnXJc}^7s|dFP@MHTneKXXLoSjON(c~-3Q~1vpGk!=7bM3n|&#(yy4@KU21N@gW&<hFDJo}&h4yY6?Pojtavtq!foc&ye~#Kpq&Bx9#zF4f6YovhVmlq9%&;)D-KG~_R9Af^VEh;<tckx5Oob6T@xBD{DCjGPf9ra3KAxxWiE=sqK>uA7iQq6lq>4<hyOM7LvlUEvJ>YYUM$1;2q|5p{s>Zez=Ss)TA~gaqQ;jS8HY4bN2Utbe{BvATg}BCrsH}*$5S`nINA{%rqvu#fiQ!P;_TV#bVIP7*Ioe>eF=sC<15&hnFaPrRa@3Q<<Xh0!OF%I2|$14m35Lc(k}3q!-4TLGmT1vNZalNmr&i#hQS05J%=`{X6^>dv&*#X!ySV5&o{nPA>jsM_jJU%qd7ysiR_1g-%HIxMC<S$DlD9<L}GC`DKV~=qr>87R)(ClK+&6-IN}A;Zbfst4HazA4os%;Al2y>@M=#R7Nkr60K|*F^QvY#F!ABq9?pghuK)jU_ge;PgJ3<O%EJf!h}48I#kUaw!?vnYy=)4uw{uDe708fProUsm52-I;9ZiyeS6)iifX8X=Mq@IoE{etCW=wNf#^E^7(#Gs^_Bsb7wfdbB)&M;&%#Ns@6F@zfTkCOjAx1{!d&I8Zul*W4eP?P~n{27sxN=v9F#l-JX(|E#)M?EbIKy`YS~R65m~Q1dk~ykx)TbApsQq*mh(U+7Lf(PIeSYpAC!XIWDuS(2Rbfq<`PWkmZZ>5=2Sj<PA61ghvS3(43=olNDpjwzSDrqvO-684BZ{Bhlwa)1RJv5#lJbYGH$H+Pk+f_vqI%@*CZPf!w}BD#5G|^p2#<1$l1-QY_~XQl)(Am$>{RT}1gyIz+kn5dH}~Hu2`;!QG~n0MK|8%NT)8kZMX;}tiL>So7w^O-0gn)4E#N619l`#U=VwG@Ku)xcG?VsZ@`2S=eJwAyn|d2A8i3nD^bJR#N<Zb}+O&2|)dnit^uF_b;Myntf9mMe28rU-<$(Q!!Qq)$9Deohwv$AuKs#_#BbPmF-l2~aekPet^X|ldhW@H(E;y?A0nQPM&IolsB1}NSlM>V*2R3M2!j>(yY#N@9Oj#3Y-{5($eF4u2LA|G<LQO-7g(*~Ane7YNz%Zywv~deMopuEvgYz1rXquUYEQN4>Vwd9ybI|P+NVaE)m*qTrTLs4XRAGk!cy*5=#BC&sm<clH&^c%4RXddbXp>PZ3aF@HwyqJ3opbF7cz-3>^!UIlTxZU3o+6midqlZn2^dw^Zsj#T@AO?<H&YXUT2>J<mtYXtLDg?h<G?vu9m0xr9VN}BfvV-nr;we(qp#i^KJ$Z7=nJ(-M3<4h5r06%^mo6B0ubOu?kN>f$+@Z?tYMbNFRtXdwZy!;$dTTqs#4knSI*KYe=om-LlMgO3sRas#{`RLih?VZ%unG5eCoo$dj$9lDAHNIWmL>|JW&Dog9yCtvG*Ta)by^?{ti<<?YN;^_3Q<KOKwNsUJ?=7BAbp>ByvtHqVpIe!vSF|x~BHppX<USFM|K-9)iziG#bKvYg1-VRYG3HI2QseS-$r0AQ1q1<$oIO3Pg%ge$}jYn-n6v9H3Y48*;81o2W3|fxiI|T_izRHxpq+O~dg#nP>N6BJN3?B5;3*DcevwG^mJl)~)+SXgTsn7v(wk$unYNG}%ijI#-@sCNYPg5~GVI@(PqUzEu`?1y!HGc7hN71|h`dOY6N$q_Hw(JhRUgjKj_1s>YiLOk$Iw^bb1*VPs9YP2LElcS)4+nw)0bM)*If3Op(<wj4`HDFx=S@LrUQ{va<m+`r_(nd{sA)8LqRmV<TH17S~1C*0fF>TKD!i5c@(?b*PJ8@x-;G1JxPM?uaon|#n3pf>*RRG$WV1oiAiF+b%czqX{o43ApMCLyDPsWGELs#|P&FaqPXa-T9QDVf|Rmv+i#WeNfxm{!mq_mN2EQ0e!ivFjtp9qSD^=BVy*_rShyM0kgK_5B!<?Ln`juTAS%Dw2IjBCN7NM^VWDU|^Pnc$`vi;NPm%4^H~E@05qDOD*^56!<S5{pHduEA#c1c-;6E%VBm%$Z2xI%9VV%mNQ5|BZTJHna*WT($%o7LMXXwfe|sWc8$}o534haIW-g&5@sUoycaiyKR`=<ND~8(8%2a8`>dEK@ZWC?<J2eqF_rpbA?N+hj(E^XzkOJA0Xl<BFt0+%hv}RMK{8~PdJ;M~{Qx@ay5_U?P;kVE(*;K3Yu2)<;?!zBz~pS^?v#PDykuCN)7T6b4&q$ndVqLZZkD-D^dPnuYJ}5`5zb(J4Lu4|t+xJTH{%;DUSZ;eD;Mov@smr16|n8{Ka`m#EZ4Gf0{;6a)D;WnX$Dl``MTMOgg5*12z)_ow311c0<5EZv@Px6mRj4Yp1Ye!MWhG0^^tBp<vM8ElHh(CKoUJeKurbqjHrw>$#4klU}!{@vNMHV>dJ7ZUHDBg5lQGI_c{SX4fWXS*OWuk-urJqY^3zS-R1euyejo_>N+_Tx%k9a=tX2So0l8sDlQsABLP4EL;HCl)a!FNw6{XWMxc#!B|dBs@!&)8hB_-9_u4>W78PPeL2`|XQ*Qjj)O9^o^+$49enrwW5U5wH>NcQ%cOFWfCN2>3p!DE=+1Mk@>2T~S6m)A6RGMb69j-4kJ}9r4pNr2s!Tg5Z?mmuUUcg<-#Jx(4J97$qG3BH5+^5f=tE_`h4wsB2D(W_vI)SLQL{si)A$<PE6#lYh5KRzp?4(RYf3mBm^>)3B{H3ejEuaLW+Hzl;SAvqqs!oKCm&e+d6iU7yekzFF!hx9LfA%f`R*afL;1WwSl)p=-Wq`n!j^(g!2Lh6JK7O4!^wNV42d<pp+_r!wX0Zg$2ICsKQ5v(Q+ISO-JNqf#H{uiU6tHsL9xkQ65o%O^4q*(`=UmJjc>J*lb`(>>`ynCUJjVc)k;rS5Z<dkYQ1bXE9$YE_F7^!5-ia5bwhfz^YxYP0bSz1<C$g9hcPjudgbzv4n?yR3ns1mgV$keGTAM(Ewh<8tztWm1!Olq$GhIBRm4BB8Ix1fMZCH4a$r07C=mURCNSZy<&5c4Ys7XI@>hR~kPn?+NB-}}KrY*Y$EXLY4=>el}>jrubI0JS+ZJif<t4Q=2NnduRzC1KDlr_x03nzh>i>+(Mu_KR2DZLH^Q9>t(p#PU$iGLQ_M3lcDx+jl=IFUS`jB8<e!O@U9keq&|R?k4~X0!<4K;$z(SU0@9ATX09?7utc+?u}b9L9bn-~(jzz?wawzh2!n&K&zyXtb!F(t|Tf$-kxNB)s#={N35IeGv+zh&z3-#oA?)(J|2x)om-TMK(0^ZWmAo%$mqSL<dPHZR}1@@q|QlryunfcjOL%C}9jc9)ZiOB8BSh!K0m}!Bg<bxMyVTl3nZpT{rscg`MI^-K?-Vq%_ScYM#N2L5rj71yhY+>J_Yx954Y&;HJ=d-`BO!c<7wTC%mE|OwY7Yjzu+{SEaM@?&B#W<QK3~A*Qhm=Jv(2s|YryUk&}pn8V|q9ZVW5ZuQyxejoA1>;9PzL;9tn;Tr+)@M7P?(h8Y-G>w&BFn?$7bZUNbI7;QnT-dVNzFYw>Y7|H@tB1{)kQw3!v3`Fy>6KR{w&jZFC*Evn-|@co2&g0+DKX&V%`X>xLQ=u`sk!=Im!lw)w^Bfup!K)hTANbIKEIoj(=C?F73TQ8{I|<qND%-qK8dqs*E?$Ys<W65O?2`S)m_x;WoJKPv*LVo8?==m`&Lg6OTwHh88-;k&$FR(=V&ZXP;7-1V>*$iA*)U=Y!^9Pag_4@8lefpY6r5(k=hkeywTom-U5|rqZlc|xwZ9GC8c?mHikSjcmPkk+TR=e;>ff-gWEVKZlqz^NS8<my_V>PPB-3W%o;(Ov1=68{j!Rc8R%lZ0h^)}jQ&&W#yvVbRxWYyVQw2J;QF6Q7Q3E(gjfeRxD&ZojpKGoTDBS$Iu3O%92`$PUnji{CamBkMr6SVLf+f_CN#Lypi^QyXkLrZP-W``f7G*Qf1H@(um~^{MPiH6V>7HTKjf%O?Z_>!m19T*vxJD8g@FZ#h+DSJ>|2aQN!9+tG{UVBsAw%x<pk~}LrJcksUh_6Zvp_J&8P90bPfvWFtcp4Ge~X)Gk6f2ej46Odms0KaBij~73*mRMnSLWiUT#SPW6djOC>34D-QC%2Ez?bV<Ec(*U$RY$my6nujfKc)9gUFnA!`58JzGnFqlSvn{2j&wM2}8(-=o^tCXhfsE}iXp*n>VRcB+cEmPP`;7l1{^MWNvq?OAZwz|04a;kyQ8DkSBE_CHDSgIpjA+<Yxa&sWiLbA`0H>2(GZf-sy=zlDnr62<pOl6y5kz-nNXYASeg=fL=^@NQ5W{PDK5a`DXUuN_TgpLU%!2F7Uj|6BD4z%PPb!91lDK#4gXv|Ty$~b}?!|X1F%bVjLe;OaCZ!yGHxpd9N`jAjE1V#~35jJnuVBQM_ai{4Jg3!rAMv#u#T}#+*ZK6-ZXF=d_6}4&>lCS`ZNtANUWP#sg?>SMM@(o(M)DURJtm@b1+GRGz5O$&Vd!w-daRe^VLq8Jk*04Y^`04%-@bT<dzP>FX>R%#4v^T(h`2yPmElU2s)JX2R{!&?EZmigTakd?(c-hpI#GOZZwc#~1K6}*J31b%2aRI>2bl^7?fMVOCeup^bb6=#CJef5|b^1GQ!_3^;O&l>D<8<QZ^te$p`PZPd6q4%&_p#{4cSJ&BOizCMi;W_W{iqQLT*PIZtKdS}E|q<a4CZTL?ldJ1D9p>@bTboqmk)l*AR%wJ1VNf`BL5L^UvtYpnmKN`mI6TIqje^FZ@Yt|o#;p0y(y0{<wce&$eYR#EE~5NVi#s9UXF|W6QZ6kH(F5KBy+b=g^%ww@PI2(Ztlq@P$o!RXTe|6{LGyBI6EvkAHcv4o!MvOx|!7@0|eoRqy3@IN)u~#cd`c5Sy)fesSDaN$1s{xV|4LeSIGhz>BWz}-&iQ(rNW=!HRJ}Wc%qDuurJKIy%+YPI;!0c&zl{qtbqa6HQ6tx&FHtun8VnFsV5Bg?r;hAA$*BT4MyTpymYagWA0Wg?sSh~9`87oK=U<HzoQP9{_Fel@pYYU4kfTM#YH`>>6_TU84DQN$mkz_+k%5t>u7po{I~Dk6enBE&l-i8i1&Y5lb?M}wcfkZ9FCx+EZe=B8Km!pP~XZSBui`wlmmeNzFt~<vf}YJhNX04N&2#a;wDq)0%yt*Tt>#oXITqhf<$WVAN9WPe~nY^N(X<`PswAsoH3V&9Ci&WcJIZw69cT)N=;5lZxiYvGcBF|#e`Ckp`S{8Gd*-7vpjwRw~t~W?Pl=E<xj$pitkX}Yh)&Yd*Nq1qq|7*iS~i|uy)wf?}r@mAWSWVzh(Lwf7$k0YV%5lK%M{hGQ(8@T!25`c>nix&jv0fNlATuTayF8;T>&wMWJ4UjLCn(6>5ZXF^t~tSzb8An;d77HdU0(zQ}_Ef-079_m%}O3O&oKQ6KO(dy20haGia3g^;C_@{wNy*$mjI<H2}8S^X=zaD9{5T_9(LGMVfii&nwn82K;*a)k|>cQaNm_kp!RDr4FfZH80bb5Y~>ub7K>R)~vDOMSo@P<ihjpB=QKMXF!(j#FUoa=cEGt38YT@B#m|Z5fF!595btv(P6mI=~l4vIf;I0Ll#Bx!II(i1pxBWIG#Wr5Gk+XhRp(x$+@7G9B>l)XzjG=M9QbaW2MFb50*`{e4TN&85EB7E~imD+G%yde3WI3Vmfm-ej?*g^qp{A_K(jnb!LaoCetpTaE9^%>)<1g9a%^m7Z7_bfv9sbAHB91BYD^Pf?$|cr-D2E75a~keN0cgwi23*)4?dK&Wb%i;I+>O@hyft?D(m;zz%mj-X=^;wsa1s{7ho%sjHjVSLdY(5Ox<_%R+uR9V4|YE|g$-m>L#;=IL#dDoAn?ODgZey?C*jOVX~kyDzr*1aVv#;HH>68-lBB`%f973POyV4Eri=;y&A2fV8UH23Gqmwo#@VSy<T)^kdf?;s@Nj_3^!-HPz3v2$|up**!7n0*tVU^{iW#qlSo7o3h;jFs@>nw!wm6#-`ezPePOD7_6mfWP7<{SN0f=V+>`Rj7LwTEIV3c*GOqZY*`yJ-cckePT#p#2XQEWT7hM4246b70%2aG_RpaPn?G_+-766S`jy}9YKgh0%bD#dMjb)uw;|CBB^Xl1i>ERur%td7R?&zibj5j)R_&qW!(qb04n89<$gi?x_77t&t9#(+%{*f{)S^T*dNj!!9qQp(6GL<I+8^kwgQ*nAYw9?k`yL{<B0EX&J4R03}}-%y6?+cR|VXnC3c@)V8BrADK$ic5a61sN-^IM4&4k!tgScsnjGe*f+GTKBVlgt+Z2MUJ%WK?ymFyT2;p<J<CMadnoAw|*H815BJ34O;ey2KBb%<(vlfZ)rXPfH2S50%W2B|rxp2LeFla5DdaTl<#=j?-07DivLvWp-^eu5ujd}y)$9?HUW~#6MPP$`X;9H`1*DR^?*hmskbCm0_ADmd|v6O)H`KgIv-_NU#Kd<7M-v6(yuHP`sQc8qED7^G2#!saYwkn!WOkTC3e%>P%p_}uGy9KlgY+i`Rm?kz4jT5mB@#ZmX8uzUSgItw6vO*`L(xgEx!tqo)ap+eaN||0W6Un$~trD5eqO=>nY$|_LDOTc=S)<QUk0J+0pYCvN#YfkVpd&USKMg;}2A0p0TLiLBx@tXOF#Lx|y+CS9g#DH7cFS#zm)r{kWhnE=VOR_pOQ><b^uI0_@wDM)Jp>+H^p0j@0AiWeG$J!tc0?py#UT7F38M*5X8oWel}nO5Fl}6kup*^&hvoNrf_buL(vijT49V)!Pnsmm2r^bo@_{4I<94qukCkGTZ>)dZ-<!ojj;<-H5)VIQ<2mImUXMqGF)5{KLdc#AEe0^Po7H~>R}W=P5x3)`+N`}pMEr)sA{~qvtMqpBFphtX{|Dg@a^w4}b3$0B;nK+Swp<s?i$17?OJUO;mG-&wSd0eVV|NTFi$Tq*aM|Ni+UIV_5@`?}b-!L~b>fNQ>q|3})C4Iv97aaa7!`^aAd~2lZBUYsFRton>S|$VLlax!Z%bgqj;t^1?7MjYel|cMl@RKBeqk~@9OgWG@<?wjREliXk}eJ_?Zp)0@$?T3#@NltDA3E+0)+pErZ3mf^Zs0mwvE@dhNJP7DID7W3JzicQzyshK{bG_R7XMXemY3z0wt9eN=#d46D%~bylaCVzynTCF#+pxaNVz*;AfUOgk$kdy$kLX$m8jyI4wCeZ3&8O^}-(-r`3<YNUB?+rk|Ig*7-nUWq?FGi`*A%^iP9J8TdvoLpPc2U@tgA#ok!=s$TVNU_!Ws$hC9V-Al+u@pP-`NtBXFreZSQ>BM))gCHe;O?Dkp;7T`^7R$iFJ&af`@&`55Xb#1@nwa(Hg}aB=vKob#&LxB>ZSO<<>>RYbh;;3$c7EPlN-nNvKCAJ3#vfJcrtdVfJemf}z~_Tjn!bChhk|zNvg`<R`=>XLTV6-mm_`IpB`$by6b!*7QrEvxziJK@4wf-}V^m#+Zk6EoOC(0TK?>U!c$K!s-5@t9GEXKUZD0VK9)@?d2v=i0&o==jbT=gmu*ItU7TtgEk0N8>gN^1zgL`_OJR2jBKaG%bPR{Z>J9FMCaIgv~jzJ~e!i~gIDY6vPsk;6#4$zjxLkTaUB?bV-FtIqoK{W%?#KnJZa55Sb9>g}u<!iV{4B$`KbGhRq_A#k4$asU|SReLE=cs_7;cd=S$C&38ckl&g0uw`UmV?u+lv5xKN&yJv>3{o7ez<R8FsJ&QT$<f{(}rM-wa(OJ&?($Uno#P?v|3t(L`m>R-1%$1rPWj)&;0WmO*q?KAs_`LKkMsKLqw;EP-Yj9AK$bRH+J2dd0_Ay#!509B1)f4CGx8{3X}DYb61mARXTtdik?eU4j0PCXnDk>LIs{_Kcm_(FSf<@Qvi&|WH^nMQy{JWK=25M+<2!lzwvB*keVwS8mRfQ&4Q1j#*>djD}ML{fFslH6JC-IcDu0|*PWJlLdB3JynDy)>S)J^GghYA&`ehtH!h*o(fJFrQ}t50q$)17YM(ZXg7?BkT_pKo^qNIm-S^t67EQ|R3=N2`4JH+olB!1rh{OO4IwWYsBTtUc{ur-zU&xj1?uz-<vpIQqWZQ9iD(7syEsfz?G)^7Os&OBZArjKRh_Q7Etd0*O!ds1zgf#<%E&vJ;`IOyk-jBx=F5rl>wxRBE;Z~U;DXTxmae?tTSP4re%8*6B#DIHGd;NExUCr9_1)7gp_b8PP1I8F2&yhAOhAa8oGs%4PT<u3|2GDnN{CGDlf~=?1Pu|uV7`8U*T3{kOMl$3~FE&Kh<~Y`}{J5r63Iqf;dXp@8w(|Yt9eC<)*+nGxSG8o6m~{L-W&RF<r$JRRwXry<y85&myk|u?ys5opX=tqlRXt^=9oQC`AvZBYZKM?>kTNd`%7>@VzxX~ER>QD7l==J8WGoUdS~m5^Uy7yiD#&IlAQUr=&C&y!zV;tc$N|O0ErC;i%=JtDX-yk2C&yFI?)9Xa=fWmRIHF~Jk$ASMPZnxNSIJ5veg>1!1yK^8Yl&;B>V@Zmg5VK~Pq7KLkUkPQ0js=bMlO3zF}g-v#0!AlQF#>4%vmyoMN_V>MWRVsbI;s6d^Y^#^*Ht6`E+v{bLB=t#EhBn1jZ5b{A+vJi8P_q924y8RAMY)zPOzIa|u^=yj?SMpF(*l!(;iA-S2DFTkM2=A2VgiFmjy`O~qOSMzkaI0-sBa&~9pf3#}KQc(nEn|5un8v#Ee!+4rAg)F9&Zw`Mwj-qKsaGx80;clj$<O~<=E!e(>8@zKC3m&xxA0<?bwf4ynpO%XZ4e1T*IJw{2q=CC$IBx$DJ887$FPNKHM6pJhZ`ZHHTO~TIr-j#A{IWf%PTX>PJjCqSi@CVY2t_8A4RE2d(p>vQGk&U<A{c}LsarX#?o#gF>h9n~p;|~DPhl<<K24lpMrn!;WE6%o`2Bsu{HPuC|+J4KkTT&N6r=jfXsJ6V(C;zCBDpO|*sPa{GEiQ%xGHQxJ9G+ejD%pg55Kd`Ync1nWUXV-PRs`_xVzeUv+bIPpF-#qch7)Cns>zvx6kZNUCdCc(Bp&7bskL3@Q$T2FL_Py)ffOIiMh~EWZc48eJ6$hYVJu>t#5A1s(W7S=puz^cP4+N=<VjXt|5A?qZjbfeO_@Q(b53^7l&nQw&)fQm)fLsE0dT!lL*`l^Acc~sztnX)nN5))B)WDAfau7WK%p`z8=8DJSemge<>yWN-2U)2v&*9bYZy#gV%cf%Y-?R+(jhs9T(!M;y=#9O$(=4N9sUF@BId=_x7nJFK7&jt$isvPFfEKs&(?3rDkv6@Ebo>P)^QB*{ZIeK@Akc}aLn`gIve2U#rBb4(maHg$~t!w17y%23aF3`<Pm2O1MMw`%8c900qQ^UCaF~NE@1ymRiIgXy~3DNWc(oeaM>iZ2Hts6#NrbHkdC3Nj6=3XJEaAkBBrlfuB*B|Q-DLUq#vCxUIwTX8#@jc_htia;sR52%H-bEM7kijNe|T%c%p5jf_x^w=A}%-mydJm+Tk1~s;1-Ejg}EAMCK~U(2B2?zHzD`{y-&ot~kdp&d>HB)R_w@>MwD)j7%lt#OUK@`uXUVVcEGVblZDlu@AE`RXGG+O0UnU#o?p+F9xxz_+T9$Ew$6J#lpKo4^*~G;qdtyS#Y>q3mrgGn$*m*nSp_zG_F`0@Ib&BIK<Y)kVR2{R3s=iZ&VGI1a+pM43q5Ef{!5VzRJHD8};~yY7A{;!Gd%3umNr@$+JIwiQhI|yR3?IIl*gru(BZ|8;^7CU9Stdm6$n+-rdu}KoQ>a^L5T&D$JCOrw7}U+FSKiRO<V*?EEg{9C!s`7tDH>pDFa1qWY<Tns_+0#<!#nVCo_;9#y#s2<^C(>HV=?+c-(*>=9r=Ucc=Pxf8PAn78YW8pCLIp$<VAr+E8<(%rD06>ge@H-NngQwuKFc3K={9}S|rY;<6u6)x*PO~UnpiwwG!-@242J#Tg3RFQ1`SVxlE>8hKxRc;PoRqMf*x!a3Fi~KA+aOG;;Uz|3B++dc7OQGvV!>603yU0H{asT3<m)xOsK!^N78K;PJJI@7-Jk({*er*`QL=D?o7o#!1E{l=X{>PHlv5~D!$@Xg`EUI@04bb~E=&$e@MvJfyXy!u)6`JmJ+c^qYBM&Z62ejMjl6?o>!+vv&hsR(LS~W(7JiZK%BPXfrXImf$>Z^gaxCFc57ypKMGZ8-wJ6&fMkaM@2p;=L`TtiTD!({FnK{O@rHE{Or{K`2qE(0O{2I;S<X@FM<7qUlC<V{6X6N5Wu$9;^CF#YrT!0Q>i;<U9{s|aR7q!QS&HQ>gRRbKxNXtV~d`g|jjx^k-AX>jb$Ah|uyMt+CMHSeHQ`nWgBgXa3%1Em4VN8T#ShV<j5O!wmdO_kY0YH9OSOPc#sI#Jhz_{y%5_+oz(z>==kl4LT_7SgO3VXhi_ZQ>5j&u=Hoi=M_S0-p>cWzatfNfnsQE9e`NLLL@ycJeCH3K?rljU?5N`F-p1^Vp1Vw<)9KKxIdPQ<hIZAQ@`K2qrx;$b_>oHZEqpPM_g8{Sj_^pq@&;MoChAr-?M&ShQQAh5@6Fv+!g<iE7^Dl^8S4o+v3BTllSn1>yj(KbNM~V%4sCsHcY-aC%EQV?LCiE<9t&9$E4yS~mM_hWXM*?ACk`Hc8S#-kE?{E1obuYa7_8RqM9Bb$s=-GE1v11T-IA@(7{Tq%kI&>UyymgMEEg*~)oWMt53=&d<a?mHD1)r&8S$lSagPSr0{uo^ym^?BUeP2G1VzeZ2AXj#6ac7N|NaN}qciu`Z2M2gziEQD&o7jFrUh_@0e*Sy!dD?G(CvuA@d{eK(;J+tX7RrEn<3ov~Wf^s=8RStdQ?h?9oqtpX2BE0%oz6G%=~=G~ui8EB(-tPj%!Zg<}yq$L!bn`dkGyTJxIZwO88!%-SHV6MYOb2=4(29SGt{wlTD0N1ppHmpizEjhdna_4Zm0Xx@iP`8j~)c1%j#S#uj2j>Y>>MV=0XRNO|8&B9enEDe!(ZN#i*kl0PsopjOT0&o4*X!?`5~g4XIP_o>p%wsDXbEht41_&93}v_38JeINB+tCE&Vc?Zee@ega3Ii#a_^<BOM<Zd36Ni>o?Cp%<-OHUvkQ}>BJ8Qx21QeY3?RBDc0INajI5YY1*sV*8beUOmU_)lk79k?b_%2t5o0rXKr!d24;ccbIkJK;GYwF0`pV_i30P8Q*8OLZFq7T<#brZTdnMl0KY{d<+yYpz%<j~4){2}r`k)QdbivHDo0J-546>6;Ugdz9P^ej-yUJt5@V(A`&-wGV5XL_=VlQ2h(kE*_`m=E^iZz=IxNd+tP!J~;=__kKN8!nu8PUv2@dpHe9q<m&wvECwb1edtCwnG{tVrxhl&&VIGY3U|syFB>a~razJS+MAt_bZ-IQD~He)=Zwbs-`Ht3w#`4D!YXNY!OclmIOj%K|7~@l9v+4l{86>DFOFoQ|wvN%y_k>vvIVoi?`BhMoi!fMdTococ89@W)tSwXW14dDx`$8kLBMq6V-vi78YK0#)=9mcu6NWGFWRYIevWbddM4$uV(2R;(SOwt?PVdErRkb;2EclWOnW8W$ZX3A(r-@$}Kyx~vvYo}1<#4vAYEDkb7kB#VpQl|u<ue%5C(bgBn{@(x7^6)G1$ryYy~1m3DAK1=E&LyhO`M~Qew05kQ|a@2$Q!O?_I>dWPdaTZPVDWFDT--WCN?v0%Lux={-D_qY>;{v@k-ns;*BcJHfK8)`NY)I+jSmq9IK0n)zLRB-!ed<V!&^C41^Vr9Gs6ny!fq#vJd2~Z0GUs?CsAlwm6AI>v-E33uB9V;Hs*m$1qrRF5!W_P^jrG(DZC2}PZs-6%+`Cdo6gmGY8=&2elT6mxZYK!+HHRi$r{9odF#b&;4~n9wvSRlka#0l}#6b8EK795)D>u+w8;E+0nG^dyDtZ{+v{zD`zT`{uc9*`vO2m^8ctg{484_*N%@eKbghl<2fa0<I!+GbWzfDvt_MqYg&^%>XtuikAPXMRG9~Eivr|s_Jp9NkV1#Kg)9U!upMEdyB>EvI7Wd|F`2pnYJMl4LCNXYWz3@I@QX^svyf^hwJbwBts7jg?_ppq($r|Xo;(IQjqBrkY12B+(M)<P_len*~iJ4U{0eWXr6n<P4wsLn~=wA0ao`cEyx;~1_aHjWNRJiy!U=gF26(pZiCHm7NE!K?FNOr^hR=pQeOfXhRh!wZOu(w|D>?(p<_x0(XH3Bm_=c+KGKu#TN!sytf$Jr(>ZMDKWO#aQmhKNUT>GY!n1xpvUiErU7FoNB}^V(2)?qW>Cur)%nj)Kv5E1YXsN_6o9yCY+H!B=vp}Z3x)41rNcEaZCt$?TLx5sI2vKV9~Ce?j27(T+XzIs!<MjzCbt<is%At?)lF&YrU~4T&7{r{yBDPAsa6D0U_$XB9h3Xo|YlsoRjk6jlYffqfQBUMZloJl@6;9ldtpmo~hu%zU1-Y60CHzD=*A-qtGz^S&WM|gUd(Mj|4h@=^GX<r=7%d{LqHWydBsIs!O=57fAfXnOYPbVAN3MP57dG7wp{ONl#`-Yg0$3Z!kdI#vrl)6!o}Cf*>N+%rq44qIW@(;l|HUFRxLBxF5eUfQ{Hys4Q9(G|ircFe`-(J<VhPSYhz#o({VFNoEi;+g?sh)S8%7kQg4DOu8m7!*oryov`seN`10yEJ=8EnCr)J*6iHFdA~<ZNesozuiZ0lTN#p-e0en3Gxt=EC+6g`_bQISj>*d{&86yJ;9A5%V?xB_yJ@m9F6Meaqo^*%g{pHR$G7p%!MDlBANl+NV9|ZABaPz>WY@11tH`G4`i7@w8y|voE)yE##L!;EcYlGnYnI(u3C5Gfil5o>T~ko55I8b%vjs)Rhp|Da4k`41UK-gOBR&K*4;Mvp!|)<hxe&cFNve(FST>9WZB%%|l{`+WJSu<eP10c9R1?oap*{&PAV5N?YmGbsd&HeP*u*4yxTElxIs9hp_1f3iHwcxV1bNu;^8m=%>2|c6Wtu|fmo!tN)ZNsx3`xdsY(b1slA+bfs4pj&g2bQbyWGE+Ug~Ui)kD?z|45+BDlp<&v>;yWpbbxml|q&gSiHMoj;^ib<(1E{Bsp~iGf!H<Y`p~QgpEF^5{EUwE7Xwm|3!rF53ifxi`=8X9P9dPBGLwV(;O}Z74>D6OEl(0p$Te4Gdq;6at{$XN~Z93ej6v3XCEiUVztdD_#rG}n18ZLP=Z$YacX0SY8~TRHXTtEv*326<Q1ILcm`T^p;6z>osr`*MwXbG)j9Y!$|s7|B{eF$zR*5jemVR@H~SGI#SI>o3;h5P75)}bxT@nK<bD88%N2kFd_`fens0@0Ir(cc`*ng!oMAGSYhQiAvKc9C{a4%q4e%4VeY8E=50%!wFwe*}G-fg{+)*VrWgOXvm(&x<<t--vAz`q(ceirjR|zUGnO!N(K!3b<M+-F|n(dBc3i<^>A3v4GHgqKy@g+elOQOG>4Gy$+M17P_C2^p^zr7zYQc+F-z02f4u>4-8O)n4S%$vXug0>mhhL4R6C?UtxVX3^Q(!Lu4qYawE<zf5!BXh`e)yE(GebDwEXLMr<IW??Ac-?1DaR}3)nf?L^QpJ{d1)<7YPSI(>kPf5I$YtaEFb0IS6JiW+!5HZcPIKWZeVsdFql$vY9GWL~{894m97YAz0lmR{BW<Ao^{Oyk#Hs0!GvM;HZZIal;~Nxvvs)R%t&mB(-t$&-1Yy#SBI!g*Nhov;9E3nkW>o+AHmddEgmtAs^r}QcmOM(69prZHqfo1puY%TV2Qfrw6tH79l$xSC5}kUht&+taiOvvGkM0FX?RJ1m70iL&U683Uw-)eNt3A1gTSO-1wCH8X=&q1W@106M=c(iY_+N32I*6nuU79lX{A)7K*y8^79mqdSdMv4xt)gtJi&qKB$l$l7Mph%OC4FPCM7ib1>J~r#xOMOPnsoqBke>)ojPF|>1eX8g0eQQUXh}s~jTE+gxVZ6D`liQ7q)x)fr8TmYL~Ih^y;UpAXOt_8g5!H30<_HBN1aZ6wS$#^2qk8f$g|n;ov+Y?w}}Wu6-NvL6X1e{04Dtj;%8MP0{|WtwWz(#h#;Bk;VBA`?%bkeS~avb)<DA8`w#uoq-;z4)b{8%n0oo}2;;px3J(1vL5w6HZ>mhxT;@q}D)r6Qvs6*~hub6FZ7}=g<Bv-zOS3)}IYJBU9xw}Wh67G=@1s5BgWOVvYH6T1LH|VGzDONoSo?4@EZ|zT<PZ*K0+ZpvYyS;cOZoqK6bC4{d6+kcW(^>Zd}i`{pOO-Ma;pnrTY*@FC7%2N%J&n>y+%cF<pQJfFOKS~CvXgz?pTEJ)OMT!(xd#G#&&&gZ-MNunIo=W5rNotIl7XgT3O5##17G-^e9kvbRHcBfm6vt(Cm!+pLlY&X4qWob}DCJCTNnu(DVgbN)z88II{i&f>>3xs0L6f)!C;~VZVObF*XO%cNc$pl*z184*r}?1_Pc8Wq9-bjzV$p^$AHY&MucqsvdxrGBd0HBLSz+>|XE6Ad;r6e>uta{xxr)`^=)Vg+#(ay6xC*6Z|7vAu9%K30CGq`J#)77`H`-(@b-FVun~?qGEmbAo4uK{~nF;()8X4$@5Vs7AGB|->Gno1hQv#hy2=1)KN5lT|QR2R%XSjMlLf5J03<FKR2R~nN+*2t;@AYVH1tQgo>vm64TRH?0B9dP|&uF%-6iDN`S;jNy^PsO|N#a`7$O3uEabbmqgGWXFQ5oGJh5a+N@$d7ytkOx(`~g%)w7400E9-@6iGPv*~;^vBYQl0ssI200dcD')))
  assert sha256(data).hexdigest()=="e460c6e26d6fe78fff7006cb1505de2b1165b9f5dec5580576457a75a44b4436"
  j=7301
  i=0
  group=-1
  rows=[]
  while i<7301:
    p=data[i]
    i+=1
    m=[1,3,3,1+min(6,data[i]),2][p]
    a=list(data[i:i+m])
    i+=m
    if p==3:group+=1
    if p>=3:a.insert(0,group)
    for k in range([1,1,6,4,12][p]):
      full=k<2 and (p==2 or (p==3 and a[1]==1))
      n=8 if full else 3
      v=int.from_bytes(data[j:j+n],"little")
      j+=n
      if v and not full:
        s,b=divmod(v-1,8192)
        v=(b+1)<<s
      a.append(v)
    rows.append([["CENTER","J","PAIR","GROUP","PORT"][p],*a])
  assert i==7301 and j==len(data) and group==488
  return rows
import numpy as np
def fin_boxes(w, limit=17,pair=False):
  m = w*(limit-2+(limit==8 or pair)-w)
  assert 2*w <= limit-2+(limit==8 or pair) and m<=64
  src = (0,)*(w+2)
  layers = []
  ids = {src:0}
  for i in range(m):
    x=i%w
    dest={}
    t=np.full((len(ids),4),-1,np.int32)
    for state,j in ids.items():
      hit,l,d,*rest=state
      for a in range(4 if x+1<w else 2):
        e=a>>1
        u=a&1
        deg=(l!=0)+(d!=0)+e+u
        if deg==1 or (not deg and i==w-1 and not any(rest)):continue
        side=hit | (int(x==0)+2*int(x==w-1) if deg else 0)
        joined=l or d or w+2
        z=[joined if b and b in (l,d) else b for b in rest]
        if deg and not a and joined not in z:
          if side==3 and i//w+1>=w and not any(z):t[j,a]=-2
          continue
        lab={0:0}
        key=(side,)+tuple(lab.setdefault(b,len(lab)) for b in
                 [e*joined,*z,u*joined])
        t[j,a]=dest.setdefault(key,len(dest))
    layers.append((t,np.array([int(bool(s[1]))+int(bool(s[2])) for s in ids],np.int8)))
    ids=dest
  need=np.full(len(ids)+2,99,np.int8)
  for t,d in reversed(layers):
    need[-2]=0
    cost=np.minimum(99,need[t]+((d[:,None]+[0,1,1,2])>0))
    d[:]=(d!=0)
    need=np.r_[cost.min(1),99,99].astype(np.int8)
    t[:]=np.where(cost<=limit,t,-1)
    t[:]=(t+2)*128+cost
  q=np.zeros(1,np.int32)
  n=np.zeros(1,np.int8)
  east=n.astype(np.uint64)
  north=east
  for i,(t,d) in enumerate(layers):
    step=t[q]
    r,a=np.nonzero(((step&127)+n[:,None])<=limit)
    nq=(step[r,a]>>7)-2
    n=n[r]+((d[q[r]]+a)>0)
    east=east[r] | ((a>>1).astype(np.uint64)<<i)
    north=north[r] | ((a&1).astype(np.uint64)<<i)
    keep=nq>=0
    if not keep.all():
      stop=(~keep)&(n>=(6 if limit==8 else 8 if limit==11 else 12))
      if stop.any():
        yield i//w+1,n[stop],east[stop],north[stop]
      q,n,east,north=(v[keep] for v in (nq,n,east,north))
    else:q=nq
    if len(q)==0:return
omit=set()
from functools import lru_cache
def fin_prepare(data):
  assert not omit
  return tuple(t.copy() if i in (0,4,12) else t for i,t in enumerate(price_table(tuple(map(tuple,data)))))
@lru_cache(None)
def price_table(data):
  from bisect import bisect_left
  from math import isqrt
  Q=8192
  lo=hi=2<<90
  for _ in range(13):
    lo=isqrt(lo<<90)
    hi=1+isqrt((hi<<90)-1)
  low=[1<<90]
  high=[1<<90]
  for _ in range(Q-1):
    low.append((low[-1]*lo)>>90)
    high.append(1+((high[-1]*hi-1)>>90))
  low.append(2<<90)
  up=np.array([(u-1)>>30 for u in high],np.uint64)
  def encode(n,p=60):
    s=n.bit_length()-1
    assert n>0
    i=bisect_left(low,n<<(90-s) if s<=90 else ((n-1)>>(s-90))+1)
    return (s-p)*Q+i
  global nugrid
  nugrid=up+1
  def decode(c):
    r=-(c//Q)-6
    assert r.min()>=0
    return (1+(up[c%Q]>>r.astype(np.uint64))).astype(np.int64)
  g=[[0]*4]
  C=[0]*4
  J=[[] for _ in C]
  port=[]
  ids={}
  unit=np.zeros(16,np.int32)
  pair=np.zeros((2,16,16),np.int32)
  link=[[0,0]]
  sq=np.zeros(65536,np.int32)
  arm=np.zeros((65536,16),np.int32)
  tail=np.zeros((65536,2),np.int32)
  rect=np.zeros((2,1<<24),np.int16)
  for row in data:
    k,*v=row
    if k=='CENTER':
      d,c=v
      C[d]=encode(c)
    elif k=='J':
      d,i,j,c=v
      J[d].append((i,j,c))
    elif k=='PAIR':
      l,r,d,*z=v
      pair[d,l,r]=len(g)
      g.append(list(map(encode,z[:2]+z[4:])))
      link.append(list(map(encode,z[2:4])))
    elif k=='GROUP':
      i,t,*a=v
      m=a[:-4]
      assert len(m)==min(t,6) and i==len(ids)
      y=len(g)
      ids[i]=y
      g.append(list(map(encode,a[-4:])))
      b=0
      for u in m:b=16*b+u
      if t==1:unit[b]=y
      elif t==4:sq[b]=y
      elif t==5:arm[b//16,b%16]=y
      else:rect[t-6,b]=y
    elif k=='PORT':
      i,p,d,*z=v
      port.append((ids[i],p,d,z))
    else:assert False
  assert len(g)==588 and len(port)==1088
  global forbidden
  forbidden=np.zeros(len(g),bool)
  for i in omit:forbidden[ids[i]]=True
  pp=np.full((len(g),6,4),-1,np.int32)
  faces=np.zeros((len(g),4,3),np.int32)
  count=np.zeros(len(g),np.int32)
  for j,(y,p,d,z) in enumerate(port):
    assert pp[y,p,d]<0 and len(z)==12
    pp[y,p,d]=j
    faces[y,count[y]]=[p,d,j]
    count[y]+=1
  tail[:]=faces[sq,0,:2]
  bridge=np.full((len(port),len(port),2),1<<26,np.int32)
  for l,(_,_,d,x) in enumerate(port):
    if d<2:continue
    for r,(_,_,f,y) in enumerate(port):
      if f!=d-2:continue
      for s in range(2):
        v=(x[s]*y[s+2]+x[s+2]*y[s])<<60
        v+=sum(c*x[4+2*i+s]*y[4+2*j+s] for i,j,c in J[d])
        bridge[l,r,s]=encode(v,180)
  return (np.array(g,np.int32), np.array(C,np.int32),unit,pair,np.array(link,np.int32),
      sq,arm,tail,rect,pp,faces,count,bridge,decode)
def fin_price(M,tr,tab,extra_info=None):
  g,C,unit,pair,link,sq,arm,tail,rect,pp,faces,count,bridge,decode=tab
  B,h,w=M.shape
  m=np.pad(M,((0,0),(1,1),(1,1))).ravel().astype(np.int32)
  P=np.flatnonzero(m).astype(np.int32)
  N=len(P)
  n=N//B
  v=m[P]
  delta=np.array([-1,-w-2,1,w+2],np.int32)
  if tr:
    v=((v&5)<<1)|((v&10)>>1)
    m[P]=v
    delta=delta[[1,0,3,2]]
  ii=np.arange(N,dtype=np.int32)
  ix=np.full(len(m),-1,np.int32)
  ix[P]=ii
  bit=1<<(ii%n)
  a,d=np.nonzero((v[:,None]&[4,8])!=0)
  a,d=a.astype(np.int32),d.astype(np.int32)
  b=ix[P[a]+delta[d+2]]
  if extra_info:
    ao,do=a[b<0],d[b<0]+2
    a,d,b=a[b>=0],d[b>=0],b[b>=0]
  assert (b>=0).all() and ((v[b]>>d)&1).all()
  E=len(a)
  ed=np.full((N,4),-1,np.int32)
  ed[a,d+2]=ed[b,d]=np.arange(E)
  D=pair[d,v[a],v[b]]
  assert D.min(initial=1)>0
  us=unit[v]
  origin=P[v&12==12]
  x,y=delta[2:]
  many=[]
  for t,offset in enumerate(([0,x,x+y,y],[0,x,2*x,2*x+y,x+y,y],[0,y,2*y,2*y+x,y+x,x])):
    loc=origin[:,None]+np.array(offset,np.int32)
    loc=np.minimum(loc,len(m)-1)
    code=m[loc] @ np.array([16**i for i in reversed(range(len(offset)))],np.int32)
    gid=(sq if t==0 else rect[t-1])[code]
    ok=np.flatnonzero(gid)
    z=loc[ok]
    u=gid[ok]
    many.append((ix[z],u))
    if t==0:
      which=np.flatnonzero(count[u]==1)
      c=code[ok[which]]
      sub=z[which]
      p,f=tail[c].T
      ext=sub[np.arange(len(sub)),p]+delta[f]
      extra=arm[c,m[ext]]
      if extra_info:
        good=extra>0
        sub,ext,extra=sub[good],ext[good],extra[good]
      assert (extra>0).all()
      many.append((ix[np.column_stack((sub,ext))],extra))
  tid=[us,D]
  typ=[bit,bit[a]+bit[b]]
  first=[ii,a]
  plus=pp[us[a],0,d+2]
  minus=pp[us[b],0,d]
  assert (plus>=0).all() and (minus>=0).all()
  big=[]
  pos=[]
  neg=[]
  hooks=[];off=N+E
  for z,u in many:
    if not len(z):continue
    assert z.min()>=0
    T=np.sum(bit[z],1,dtype=np.int32)
    tid.append(u)
    typ.append(T)
    first.append(z.min(1))
    j,k=np.nonzero(np.arange(4)<count[u,None])
    p,f,y=faces[u[j],k].T
    edge=ed[z[j,p],f]
    if extra_info:
      k=edge<0
      hooks.append((z[j[k],p[k]],f[k],y[k],off+j[k]))
      off+=len(z)
      j,f,y,edge=j[~k],f[~k],y[~k],edge[~k]
    else:assert edge.min()>=0
    big.append((z,j[f>=2],edge[f>=2]))
    for keep,out in ((f>=2,pos),(f<2,neg)):
      out.append((edge[keep],T[j[keep]],y[keep]))
  tiles=np.concatenate(typ)
  root=np.concatenate(first)
  idx=np.concatenate(tid)
  L=len(idx)
  Z=g[idx,:2]
  if extra_info:
    special,port=extra_info
    Z[:N][special]=-27212
  def pack(rows):
    return ([np.concatenate(r) for r in zip(*rows)] if rows else
        [np.empty(0,np.int32)]*3)
  l,t,p=pack(pos)
  r,s,q=pack(neg)
  common=np.minimum(bridge[plus,minus],1<<26)
  allcross=[(l,t+bit[b[l]],bridge[p,minus[l]]),
       (r,s+bit[a[r]],bridge[plus[r],q])]
  if len(l) and len(r):
    order=np.argsort(r)
    start=np.cumsum(np.bincount(r,minlength=E))
    for k in range(int(np.bincount(r).max())):
      j=np.flatnonzero(np.diff(start,prepend=0)[l]>k)
      o=order[start[l[j]]-1-k]
      ok=(t[j]&s[o])==0
      j,o=j[ok],o[ok]
      allcross.append((l[j],t[j]+s[o],bridge[p[j],q[o]]))
  edge,comb,rate=pack(allcross)
  if len(edge):
    ct=np.bitwise_count((comb&-comb)-1).astype(np.int32)
    root=np.r_[root,(a[edge]//n)*n+ct]
    tiles=np.r_[tiles,comb]
    Z=np.vstack((Z,np.zeros_like(rate)))
  assert Z.max()==0 if len(edge) else Z.max()<=0
  outside,normal,layers=fin_dag(B,n,root,tiles,Z)
  if extra_info:
    assert not forbidden.any() and w>=5 and not tr
    po=pp[us[ao],0,do]
    assert po.min()>=0
    slots=np.where(do==3,P[ao]%(w+2)-1,w)
    ci=ao//n
    out=[]
    for mode,prices in enumerate(port):
      def gm(z):return nucost(z.sum(1) if not mode else 2*z[:,mode-1])
      A=gm(normal)
      S=np.full((N,4),np.inf)
      S[ao,do]=gm(outside[ao])*prices[po]
      for j,f,y,k in hooks:
        np.minimum.at(S,(j,f),gm(outside[k])*prices[y])
      H=np.zeros((B,w+1))
      H[ci,slots]=S[ao,do]
      marked=gm(outside[:L]+g[idx,2:])
      marked[:N][special]=gm(outside[:N][special])*.114
      seam=gm(outside[N:N+E]+link[D])
      r0=gm(outside[N:N+E]+common)
      if len(edge):np.minimum.at(r0,edge,gm(outside[L:]+rate))
      seam=np.minimum(seam,r0+.2*A[a//n])
      bill=np.zeros(N)
      np.add.at(bill,a,seam)
      marked[:N]+=bill
      marked[N:N+E]+=bill[a]+bill[b]-seam
      off=N+E
      for z,j,edges in big:
        tmp=marked[off:off+len(z)]
        np.add.at(tmp,j,seam[edges])
        off+=len(z)
      assert off==L
      pay=fin_mark(B,layers,marked)
      assert pay.min()>=0 and pay.max()<1<<55
      out.extend((A,pay+.1*A*np.bincount(ci,minlength=B),*H.T))
    return np.array(out).T
  normal=normal.min(1)
  base=decode(normal)
  marked=decode((outside[:L]+g[idx,2:]).min(1))
  seam=decode((outside[N:N+E]+link[D]).min(1))
  separate=(outside[N:N+E]+common).min(1)
  if len(edge):np.minimum.at(separate,edge,(outside[L:]+rate).min(1))
  seam=np.minimum(seam,decode(separate)+decode(normal[a//n]+C[d+2]))
  assert max(seam.max(),marked.max()) < 1<<54
  bill=np.zeros(N,np.int64)
  np.add.at(bill,a,seam)
  marked[:N]+=bill
  marked[N:N+E]+=bill[a]+bill[b]-seam
  off=N+E
  for z,j,edges in big:
    tmp=marked[off:off+len(z)]
    np.add.at(tmp,j,seam[edges])
    off+=len(z)
  assert off==L
  pay=fin_mark(B,layers,np.where(forbidden[idx],1<<55,marked))
  assert pay.min()>=0 and pay.max()<1<<55
  return base,pay
def fin_dag(B,n,root,mask,Z):
  assert B<=8000 and n<=17
  order=np.argsort(root,kind='stable').astype(np.int32)
  ptr=np.r_[np.int32(0),np.cumsum(np.bincount(root,minlength=B*n),dtype=np.int32)]
  layers=[]
  q=np.arange(B,dtype=np.int32)<<n
  F=np.zeros((2,B),np.int32)
  Z=np.vstack((Z,np.zeros((1,2),np.int32)))
  Z=Z.T.copy()
  for i in range(n):
    take=np.flatnonzero(q&1==0).astype(np.int32)
    x=(q[take]>>(n-i))*n+i
    start=ptr[x]
    cnt=ptr[x+1]-start
    stop=np.cumsum(cnt,dtype=np.int32)
    u=np.repeat(take,cnt)
    j=order[np.arange(len(u),dtype=np.int32)+np.repeat(start+cnt-stop,cnt)]
    t=mask[j]>>i
    good=(q[u]&t)==0
    empty=np.flatnonzero(q&1).astype(np.int32)
    state=np.r_[(q[u[good]]|t[good])>>1,q[empty]>>1]
    u=np.r_[u[good],empty]
    j=np.r_[j[good],np.full(len(empty),-1,np.int32)]
    q,dest=np.unique(state,return_inverse=True)
    dest=dest.astype(np.int32)
    G=np.full((2,len(q)),1<<26,np.int32)
    for k in range(2):
      np.minimum.at(G[k],dest,F[k,u]+Z[k,j])
    layers.append((F,u,j,dest))
    F=G
  assert np.array_equal(q,np.arange(B))
  outside=np.full_like(Z,1<<26)
  R=np.zeros((2,B),np.int32)
  for A,u,j,dest in reversed(layers):
    S=np.full_like(A,1<<26)
    for k in range(2):
      d=R[k,dest]
      np.minimum.at(outside[k],j,A[k,u]+d)
      np.minimum.at(S[k],u,d+Z[k,j])
    R=S
  assert np.array_equal(F,R)
  return outside[:,:-1].T,F.T,layers
def fin_mark(B,layers,marked):
  price=np.full(max(int(j.max()) for _,_,j,_ in layers)+2,1<<60,marked.dtype)
  price[:len(marked)]=marked
  price[-1]=0
  q=np.zeros(B,marked.dtype)
  for A,u,j,dest in reversed(layers):
    z=np.full(A.shape[1],1<<60,marked.dtype)
    np.minimum.at(z,u,q[dest]+price[j])
    q=z
  assert q.max()<1<<60
  return q
def nucost(z):
  e=(z+1)//2
  assert np.max(abs(e),initial=0)<1<<20
  return np.ldexp(nugrid[e%8192].astype(float),e//8192-60)*1.0000000000001
def gap(W,K,a,data,cost,scalar=0,stop=0):
  x,m,s,f,h,A,D=data
  x,m,s,f,h=[np.asarray(v,np.int32) for v in (x,m,s,f,h)]
  G=2<<(W)
  F=G*2
  b=1000/999
  j=np.arange(G,dtype=np.int32)
  cnt=np.bitwise_count(j)
  def cuts(j):
    last=np.full_like(j,-30)
    top=np.zeros_like(j);tie=top.copy();cut=top.copy()
    for i in range(W+1):
      on=(j>>i)&1
      d=np.where(on&(last>=0),i-last,0)
      cut=np.where(d>top,(1<<i)-1,cut)
      tie=np.where(d>top,0,tie|(d==top))
      top=np.maximum(top,d)
      last=np.where(on,i,last)
    return cut,tie
  lo,tie=cuts(j)
  rev=sum(((j>>u)&1)<<(W-u) for u in range(W+1))
  assert (m>0).all() and (s<=(cnt[m]>1)).all() and not (m[x==0]&1).any()
  bot=m+s*G
  top=rev[m]<<((x==0).astype(np.int32))
  tf=f>>2
  tags=np.arange(4,dtype=np.int32)
  ask=(3^f&3)*F+bot
  C=1 if scalar else 3
  if scalar:
    coef=scalar
    def inflate(y,d,n):
      t=(d/y+n/4)/(4*coef)
      assert t.max()<1.e4
      return y*(1+t)**4
    A=inflate(A,D,K)
  single=np.zeros((4,16,16))
  marked=np.zeros_like(single)
  for u in range(16):
    if u.bit_count()<2:continue
    single[0,u,0],marked[0,u,0]=cost(u)
    if u.bit_count()==2:single[1,u,0],marked[1,u,0]=cost(u,0,True)
    if u&4:
      for v in range(3,16,2):
        A0,D0=cost(u,v)
        single[0,u,v]=single[1,u,v]=A0
        marked[0,u,v]=marked[1,u,v]=D0
        if v.bit_count()==2:
          u0,u1=cost(u)
          p,r=cost(v,0,True)
          if u0*p<A0:single[1,u,v],marked[1,u,v]=u0*p,u1*p+u0*r
  def nxt(t,i,z):
    M=t%G
    L=np.where(t>=G,M&lo[M],M)
    R=M^L
    p=3<<i
    io=(M>>i)&3
    code=io+4*z
    out=(2*(z&1)+(z>>1))<<i
    new=out|((M&~p)&(np.where((L&p)!=0,L,0)|np.where((R&p)!=0,R,0)))
    V=(M&~p)|out
    good=(code!=1)&(code!=2)&(code!=4)&(code!=8)&((new!=0)|(code==0))
    if i==W-1:
      if z&1:good&=False
      V=V<<1;new=new<<1;L=L<<1;R=R<<1
    V=np.where(good,V,0)
    d=lo[V]
    def cut(q):return ((q&d)!=0)&((q&~d)!=0)
    two=(d!=0)&~(cut(new)|cut(L&~new&V)|cut(R&~new&V))
    return V+two.astype(np.int32)*G,code,good
  states=np.r_[j[1:],G+j[cnt>1]]
  def trans(i):
    p=states if i else states[(states&1)==0]
    mats=[]
    def emit(t,r,u,v,sp,typ,sz):
      u=np.asarray(u)
      if not sz:
        mat=t,r
        return mat
      y=single[sp.astype(int),u,v]
      d=marked[sp.astype(int),u,v]
      assert y.min()>.01 and d.min()>.01
      if scalar:y=inflate(y,d,sz)
      flag=(i==0)+2*(i+sz>=a)
      mats.append((t,r+typ*F,np.full_like(r,flag),y*b**sz,d*b**sz,np.full_like(r,sz)))
    for z in range(4):
      r,u,ok=nxt(p,i,z)
      if z==0:
        t=ok&(u==0)
        empty=emit(p[t],r[t],u[t],0,0,0,0)
      ok&=u!=0
      t,r,u=p[ok],r[ok],u[ok]
      if not len(t):continue
      sp=(cnt[t%G]==1)&(cnt[r%G]==1)
      if not z&1:emit(t,r,u,0,sp,0,1)
      else:
        if sp.any():emit(t[sp],r[sp],u[sp],0,sp[sp],0,1)
        t,r,u=t[~sp],r[~sp],u[~sp]
        emit(t,r,u,0,sp[~sp],1,1)
        for z0 in range(4):
          v0,v,k=nxt(r,i+1,z0)
          if k.any():emit(t[k],v0[k],u[k],v[k],(cnt[r[k]%G]==1)&(cnt[v0[k]%G]==1),2,2)
    src,dst,flag,y,d,sz=[np.concatenate(z) for z in zip(*mats)]
    u,v=empty
    if stop:return u,v,src,dst,y,d,sz*y
    plain=np.arange(F,dtype=np.int32)%G
    hit=((plain>>int(i==0))&1)+2*((plain>>(a-int(i>=a-1)))>0)
    lift=(tags[:,None]&~hit)*F+np.arange(F,dtype=np.int32)
    entries=[]
    for k in tags:
      p=(hit[src]&k)==0
      entries.append((src[p].astype(np.intp),dst[p].astype(np.intp),y[p],None if scalar else d[p],None if scalar else sz[p]*y[p]))
    return u,v,entries,lift
  ops=[trans(i) for i in range(W)]
  note('gap states',W,F,sum(len(o[2]) if stop else sum(len(t[0]) for t in o[2]) for o in ops))
  terms=[]
  for i in range(W):
    keep=np.flatnonzero((W-x)%W==i)
    ix,ad=np.nonzero((tf[keep,None]&tags)==tags)
    z=keep[ix]
    hit=ad*F+top[z]
    ok=(cnt[top[z]]>1)&((s[z]==0)|(tie[top[z]]!=0))
    terms.append((np.r_[hit,hit[ok]+G],np.r_[z,z[ok]]))
  assert len(A)<8000000 and D.min()>1.e-80 and np.isfinite(A).all()
  def ends(level):
    out=[]
    for p,t in terms:
      good=(h[t]==level) if stop else (h[t]>=level)
      z=t[good];g=p[good]
      y=np.zeros((C,4,F))
      for d,v in enumerate([A] if scalar else [A,D]):
        y[d]=np.bincount(g,v[z],minlength=4*F).reshape(4,F)
      out.append(y)
    return out
  if stop:
    assert not scalar and 2*K<stop<=25
    N=stop-2*K
    V=np.zeros((N,2,4,F))
    sums=np.zeros((N,2))
    for level in range(1,K+N+1):
      term=ends(level)
      back=V
      for i in range(W-1,-1,-1):
        u,v,ii,jj,q,r,e=ops[i]
        X=np.zeros_like(V)
        X[0]=term[i][:2]
        X[:,:,:,u]+=V[:,:,:,v]
        for t in range(1,N):
          for k0 in range(4):
            p1=k0&~((i==0)+2*(i+1>=a))
            p2=k0&~((i==0)+2*(i+2>=a))
            L=np.concatenate((V[t-1,:,p1],V[0,:,p1]*(t==1),back[t-2,:,p2]*(t>1)),axis=1)
            Z=L[0,jj]
            X[t,0,k0]+=np.bincount(ii,q*Z,minlength=F)
            X[t,1,k0]+=np.bincount(ii,q*L[1,jj]+r*Z,minlength=F)
        back,V=V,X
        z0=np.flatnonzero(x==i)
        dh=level+h[z0]-1+(i==0)-a
        mult=(dh>=0).astype(int)+(dh>0)
        w=V.reshape(N,2,-1)[:,:,ask[z0]]
        sums[:,0]+=w[:,0]@(A[z0]*mult)
        sums[:,1]+=w[:,1]@(A[z0]*mult)+w[:,0]@(D[z0]*mult)
    sums[:,0]*=(2*K+np.arange(N))/b
    sums*=b**(2*K)*1.e6
    assert np.isfinite(sums).all() and sums.min()>=0
    note('finite gap',W,K,a,stop,sums)
    return sums
  z=np.zeros((C,4,F))
  def row(V,T,term,level=0):
    for ar in (V,T):assert np.isfinite(ar).all() and ((ar==0)|(ar>1.e-190)).all()
    total=np.zeros(C)
    back=z
    for i in range(W-1,-1,-1):
      u,v,entries,lift=ops[i]
      B=term[i]
      Y=B.copy()
      Y[:,:,u]+=T[:,:,v]
      X=B.copy()
      X[:,:,u]+=V[:,:,v]
      for k0 in range(4):
        p1=k0&~((i==0)+2*(i+1>=a))
        p2=k0&~((i==0)+2*(i+2>=a))
        ii,jj,q,r,e=entries[k0]
        L=np.concatenate((V[:,p1],T[:,p1],back[:,p2]),axis=1)
        Z=L[0,jj]
        X[0,k0]+=np.bincount(ii,q*Z,minlength=F)
        if not scalar:
          X[1,k0]+=np.bincount(ii,q*L[1,jj]+r*Z,minlength=F)
          X[2,k0]+=np.bincount(ii,q*L[2,jj]+e*Z,minlength=F)
      back,V,T=V,X.reshape(C,-1)[:,lift],Y
      if level:
        lh=h-1+(x==0)
        ok=(x==i)
        for g in (a,a+1):
          b0=ok&(np.maximum(1,g-lh)==level)
          r0=V.reshape(C,-1)[:,ask[b0]]
          aa=A[b0]
          total[0]+=aa@r0[0]
          if not scalar:
            total[1]+=D[b0]@r0[0]+aa@r0[1]
            total[2]+=aa@r0[2]
    return V,T,total
  T=V=z
  term=ends(1)
  for i in range(60):
    X,Y,_=row(V,T,term)
    if i>=4 and (V>=X*1.0000002).all() and (T>=Y*1.0000002).all():break
    V=X*(1.002 if scalar else 1.0001)
    T=Y*1.0001
  else:raise ArithmeticError('no comparison')
  note('gap passes',W,i)
  out=np.zeros(C)
  for level in range(1,a+2):
    if level>1:term=ends(level)
    V,T,q=row(V,T,term,level)
    out+=q
  z=(np.array([4*coef/b,coef])*out[0]*(27/64) if scalar else np.array([(out[0]*2*K+out[2])/b,out[1]]))*b**(2*K)*1.e6
  assert np.isfinite(z).all() and min(z)>0
  note('gap bill',W,K,a,scalar,z)
  return z
def narrow(rows,r=2,W=5,K=12,lo=18,callback=None,bank=None):
  from collections import defaultdict
  from fractions import Fraction as Q
  assert r in (2,4) and 2**27212<10**8192
  tab=fin_prepare(rows)
  g,C,unit,pair,link,_,_,_,_,_,_,_,bridge,_=tab
  perm={1:[0],4:[1,2,3,0],5:[1,2,3,0,4],6:[5,4,3,2,1,0],7:[2,1,0,5,4,3]}
  G={(o[2],tuple(o[3:-4])):o[1] for o in rows if o[0]=='GROUP'}
  P={(j,k,d):i for i,(_,j,k,d,*v) in enumerate(o for o in rows if o[0]=='PORT')}
  turn=lambda m:(m>>3)|((m&7)<<1)
  pi=np.arange(len(g))
  R={};sg={}
  for (t,v),i in G.items():
    m=[0]*len(v)
    for j,k in enumerate(perm[t]):m[k]=turn(v[j])
    a=G[13-t if t>=6 else t,tuple(m)]
    R[i]=a,perm[t]
    pi[i+99]=a+99
    if t==1:sg[i]=v[0]
  assert [v[0] for v in rows if v[0] in ('PAIR','GROUP')]==['PAIR']*98+['GROUP']*489
  for _,x,y,d,*v in (o for o in rows if o[0]=='PAIR'):
    pi[pair[d,x,y]]=pair[1-d,turn(y if d else x),turn(x if d else y)]
  pj=np.array([P[R[j][0],R[j][1][k],(d+1)%4] for j,k,d in P])
  for t in [pi,pj]:assert np.array_equal(t[t[t[t]]],np.arange(len(t)))
  tag=np.array(list(P))
  dl=tag[:,2]
  assert np.array_equal(dl[pj],(dl+1)%4)
  for _ in range(3):
    g[:]=np.maximum(g,g[pi][:,[1,0,3,2]])
    link[:]=np.maximum(link,link[pi[:99],::-1])
    for d in (2,3):
      x,y=[np.flatnonzero(dl==j) for j in (d,d-2)]
      z=bridge[np.ix_(pj[x],pj[y])] if d==2 else bridge[np.ix_(pj[y],pj[x])].transpose(1,0,2)
      bridge[np.ix_(x,y)]=np.maximum(bridge[np.ix_(x,y)],z[:,:,::-1])
  port=[]
  for i in range(3):
    def lg(q):return q.sum(-1) if i==0 else 2*q[...,i-1]
    L=lg(link); tests=[]
    b=np.zeros(len(pj),np.int64)
    for d in (2,3):
      u,v=[np.flatnonzero(dl==j) for j in (d,d-2)]
      A=lg(bridge[np.ix_(u,v)])
      for l,j in enumerate(u):
        if tag[j,0] in sg:
          for h,k in enumerate(v):
            if tag[k,0] in sg:
              A[l,h]=min(A[l,h],L[pair[d-2,sg[tag[j,0]],sg[tag[k,0]]]])
      tests.append((u,v,A))
      x=b[u];y=b[v]
      for _ in range(5):
        Z=A-x[:,None]-y
        x+=(Z.max(1)+1)//2
        y+=(Z.max(0)+1)//2
      b[u]=(A-y).max(1);b[v]=y
    b=(b+b[pj[pj]]+1)//2
    for u,v,A in tests:
      assert (A<=b[u,None]+b[v]).all()
    port.append(nucost(b))
  assert all(5*q[-1]<(1<<60) for q in rows if q[0]=='CENTER')
  def gm(z):return float(nucost(sum(z)))
  from functools import lru_cache
  @lru_cache(None)
  def cost(u,v=0,sp=False):
    i=unit[u];j=unit[v]
    if v:
      z=pair[0,u,v]
      a=gm(np.minimum(g[z,:2],g[i,:2]+g[j,:2]))
      d=gm(g[z,2:])
    elif sp:a,d=.1,.114
    else:a,d=gm(g[i,:2]),gm(g[i,2:])
    for h,m in enumerate((u,v)):
      for k in range(4):
        if m>>k&1 and not (v and k==2-2*h):
          l=tab[9][unit[m],0,k]
          assert l>=0
          r0=port[0][l]*(gm(g[i if h else j,:2]) if v else 1)
          d+=r0**2/(2*a)+.1*a
    return a,d
  if isinstance(callback,int):
    assert 5<=callback<=W<=16 and 2<=K<=12
    T=3*W
    L=(1<<T)-1
    def bits(x):return ~(x|x>>1|x>>2)&(L//7)
    s=np.empty((1,0),np.int16)
    f=np.zeros(1,np.int64)
    for n in range(1,K+1):
      parts=[]
      ids=np.arange(len(f))
      last=s[:,-1]>>4 if n>1 else np.array([-1])
      for j in range(1,W+1):
        z=f[ids];pos=last[ids]+j
        x=pos%W;k=(3*x).astype(np.int64)
        d=(z>>k)&7;l=z>>T
        m=(d>0)*2+(l>0)
        b=np.where(l,l,np.where(d,d,(n+1)//2))
        g0=(z&L)^(d<<k)
        g0^=bits(g0^(d*(L//7)))*np.where(m==3,d^l,0)
        for r0,u in enumerate(((m==3)&(bits(g0^(b*(L//7)))>0),(m>0)&(x<W-1),m>0,x<W-1)):
          if not u.any():continue
          v=g0[u]
          if r0&1:v|=b[u]<<T
          if r0&2:v|=b[u]<<k[u]
          c=(pos[u]*16+m[u]+4*r0).astype(np.int16)
          parts.append((v,np.column_stack((s[ids[u]],c))))
        ids=ids[m==0]
        if not len(ids):break
      f=np.concatenate([v for v,t in parts]);s=np.concatenate([t for v,t in parts])
      del parts
    assert len(s)<8000000
    word=sum((s[:,j].astype(np.int64)&15)<<(4*j) for j in range(K))
    if bank is None:bank={}
    if K not in bank:
      code,ids=np.unique(word,return_index=True)
      val=np.zeros((len(ids),W+3))
      if -K in bank:
        q0,v0=bank[-K]
        j=np.searchsorted(code,q0)
        assert np.array_equal(code[j],q0)
        val[j,:8]=v0[:,:-1]
        val[j,-1]=v0[:,-1]
      todo=np.flatnonzero(val[:,0]==0)
      for j in range(0,len(todo),6000):
        t=todo[j:j+6000]
        a=ids[t]
        p=s[a]>>4
        y=s[a]&15
        ld=(2*np.bitwise_count(y&12).astype(np.int16)-np.bitwise_count(y)).cumsum(1)
        sp=(ld==1)&(np.roll(ld,1,axis=1)==1)
        M0=np.zeros((len(a),K*W),np.uint8)
        M0[np.arange(len(a))[:,None],p]=y
        v=fin_price(M0.reshape(-1,K,W),False,tab,(sp.ravel(),port[:1]))
        h=np.arange(W)
        sort=((h-p[:,[-1]]-1)%W+W*(((f[a,None]>>(3*h))&7)==0)).argsort(1)
        v[:,2:-1]=np.take_along_axis(v[:,2:-1],sort,1)
        val[t]=v
      bank[K]=code,val
    code,val=bank[K]
    assert val.shape[1]>=W+3 and np.isfinite(val).all() and val.min()>=0
    a=callback
    I=(s>>4)%W
    l=I.min(1);r0=I.max(1)
    hit=(l==0)+2*(r0>=a-1)+4*(r0==W-1)+8*(l<=W-a)
    p=s[:,-1]>>4
    x=(p+1)%W
    h=p//W+1
    del I,s
    k=x.astype(np.int64)*3
    d=(1<<k)-1
    c=(f&d)|((f>>T)<<k)|((f&L&~d)<<3)
    del f
    mask=np.zeros(len(c),np.int32)
    best=np.zeros(len(c),np.int16)
    cut=best.copy();prev=best+W+1
    for i in range(W+1):
      e=((c>>(3*i))&7)>0
      mask|=e.astype(np.int32)<<i
      ix=e&(i-prev>best)
      best[ix]=i-prev[ix];cut[ix]=i
      prev[e]=i
    A0=np.zeros(len(c),np.int16);B0=A0.copy()
    for i in range(W+1):
      z=(1<<((c>>(3*i))&7)).astype(np.int16)&254
      A0|=z*(i<cut)
      B0|=z*(i>=cut)
    split=((cut>0)&((A0&B0)==0)).astype(np.int32)
    del A0,B0,c,k,d,prev,cut,best
    key=(((mask.astype(np.int64)*W+x)*2+split)*16+hit)*16+h
    _,i,u=np.unique(key,return_index=True,return_inverse=True)
    v=np.zeros((len(i),val.shape[1]))
    for j in range(0,len(word),60000):
      t=slice(j,j+60000)
      z=np.searchsorted(code,word[t])
      assert np.array_equal(code[z],word[t])
      np.add.at(v,u[t],val[z])
    A=v[:,0]
    D=v[:,1]+(v[:,2:]**2).sum(1)/(2*A)
    assert A.min()>1.e-40 and np.isfinite(D).all()
    return (x[i],mask[i],split[i],hit[i],h[i],A,D),cost
  st=[(0,(0,)*(W+1))];ids={st[0]:0};go=[];kind=[]
  def canon(p):
    t={0:0}
    return tuple(t.setdefault(x,len(t)) for x in p)
  buckets=defaultdict(list)
  def key(x,p):return x,tuple(map(bool,p))
  for i,(x,p) in enumerate(st):
    buckets[key(x,p)].append(i)
    l,d=p[-1],p[x]
    k=l or d or W+2
    t=[-1]*4;m=[]
    for z in range(4):
      u=int(l!=0)+2*int(d!=0)+4*z
      m.append(u)
      if u.bit_count()==1 or x==W-1 and z&1:continue
      a=[k if j and j in (l,d) else j for j in p]
      a[-1]=k*(z&1);a[x]=k*(z>>1)
      if u and k not in a or x==W-1 and not any(a):continue
      q=(x+1)%W,canon(a)
      if q not in ids:ids[q]=len(st);st.append(q)
      t[z]=ids[q]
    go.append(t);kind.append(m)
  go,kind=[np.array(x,np.int32) for x in (go,kind)]
  zero=np.where(kind[:,0],-1,go[:,0])
  M=len(st)
  def compat(i):
    x,p=st[i]
    p=(*p[-2::-1],p[-1])
    for j in buckets[key((-x)%W,p)]:
      t=st[j][1]
      s={next(k for k,z in enumerate(t) if z)}
      while True:
        z={k for k,b in enumerate(t) if b and any(p[k]==p[a] or b==t[a] for a in s)}
        if z==s:break
        s=z
      if len(s)==sum(map(bool,t)):yield j
  fwd=[];rev=[]
  for x,p in st:
    t=sorted(range(W),key=lambda j:((j-x)%W if p[j] else W+j))
    fwd.append([0,1]+[j+2 for j in t]+[W+2])
  fwd=np.array(fwd,np.int32)
  rev=fwd.argsort(1)
  def reorder(v,x):
    return np.take_along_axis(v,x[:,None,:],axis=2)
  q=np.zeros(1,np.int32);s=np.empty((1,0),np.int32)
  cap={};history={}
  if bank is None:bank={}
  flag=np.array([[i>1 for i in p] for x,p in st])
  for n in range(1,K+1):
    pieces=[];t=q.copy()
    for z in range(W):
      good=np.flatnonzero(t>=0)
      if not len(good):break
      i=t[good]
      a,j=np.nonzero((go[i]>=0)&(kind[i]!=0))
      X=s[good[a]]
      pos=(X[:,-1]>>4)+1+z if n>1 else z
      pieces.append((go[i[a],j],np.column_stack((X,16*pos+kind[i[a],j]))))
      t[good]=zero[i]
    q=np.concatenate([v for v,x in pieces]);s=np.concatenate([x for v,x in pieces])
    del pieces,X
    assert len(q)<8000000
    m=(s&15).astype(np.uint8)
    words,ids,inv=np.unique(m@(16**np.arange(n)),return_index=True,return_inverse=True)
    inv=inv.ravel()
    note('word',W,n,len(q),len(ids))
    deg=np.bitwise_count(m[ids]).astype(np.int16)
    ld=np.cumsum(2*np.bitwise_count(m[ids]&12).astype(np.int16)-deg,1,dtype=np.int16)
    def lim(v):return K+1+(v*np.arange(1,n,dtype=np.int16)).max(1,initial=0)
    A=lim(ld[:,:-1]<=ld[:,[-1]]);B=lim(ld[:,:-1]<ld[:,[-1]])
    sp=(ld==1)&(np.roll(ld,1,axis=1)==1)
    assert not sp[:,0].any()
    cols=(s>>4)%W
    hit=(cols==0).any(1)+2*(cols==W-1).any(1)
    del cols,ld
    v=np.empty((len(ids),3,W+3))
    typ=q[ids]
    fresh=np.arange(len(ids))
    if n in bank:
      w0,q0,v0=bank[n]
      assert w0>=W
      j=np.searchsorted(q0,words)
      assert np.array_equal(q0[j],words)
      v[:,:,:-1]=v0[j,:,:W+2];v[:,:,-1]=v0[j,:,-1]
      fresh=fresh[:0]
    wids=fresh[flag[typ[fresh]].any(1)]
    fresh=fresh[~flag[typ[fresh]].any(1)]
    note('split',n,len(fresh),len(wids))
    for j in range(0,len(fresh),6000):
      a=fresh[j:j+6000]
      z=ids[a]
      y=np.zeros((len(z),n*W),np.uint8)
      y[np.arange(len(y))[:,None],s[z]>>4]=m[z]
      x=fin_price(y.reshape(-1,n,W),False,tab,(sp[a].ravel(),port))
      v[a]=reorder(x.reshape(-1,3,W+3),fwd[q[z]])
    if len(wids):
      t0=np.arange(n)
      bins=((np.arange(1<<n)[:,None]>>t0)&1)
      packs=np.where(bins,16**(np.maximum(0,bins.cumsum(1)-1)),0)
    for j in range(0,len(wids),50000):
      a=wids[j:j+50000]
      z=ids[a]
      x=(s[z]>>4)%W
      y=m[z]
      I=np.arange(len(a))
      t=np.zeros((len(a),W+1),np.int16)
      for h in range(n):
        k=x[:,h]
        b0=t[I,k]|t[:,-1]|(1<<h)
        t|=((t&b0[:,None])!=0)*b0[:,None]
        t[I,k]=b0*((y[:,h]&8)!=0)
        t[:,-1]=b0*((y[:,h]&4)!=0)
      # Select the first active component. Use the original slot order.
      H=np.take_along_axis(t,fwd[typ[a],2:]-2,axis=1)
      first=H[:,0]
      assert (first>0).all()
      def get(code):
        q1=np.empty((len(a),3,W+3))
        size=np.bitwise_count(code)
        key0=(packs[code]*y).sum(1)
        for h in np.unique(size):
          b=size==h
          _,keys,vals=history[h]
          l=np.searchsorted(keys,key0[b])
          assert np.array_equal(keys[l],key0[b])
          q1[b]=vals[l]
        f=((H&code[:,None])!=0)
        cnt=f.cumsum(1)+1
        cnt[:,-1]=W+2
        return q1[:,:,0],q1[:,:,1],reorder(q1,cnt)*f[:,None,:]
      A0,D0,U0=get(first)
      A1,D1,U1=get(((1<<n)-1)^first)
      v[a,:,0]=A0*A1
      v[a,:,1]=A0*D1+A1*D0
      v[a,:,2:]=A0[:,:,None]*U1+A1[:,:,None]*U0
    history[n]=(W,words,v)
    if n not in bank:bank[n]=history[n]
    if n<lo-K:continue
    assert np.isfinite(v).all() and ((v==0)|(v>1.e-125)).all() and v[:,0,0].min()>1e-40
    last=s[:,-1]>>4
    ex=np.minimum(r,(deg-2).sum(1))[inv]
    A,B=A[inv],B[inv]
    del m,deg,sp
    stamp=q.astype(np.int64)
    for u,L in ((last//W,K),(hit,4),(ex,r+1),(A-K-1,K),(B-K-1,K)):stamp=stamp*L+u
    lab,a,idx=np.unique(stamp,return_index=True,return_inverse=True)
    idx=idx.ravel()
    out=np.zeros((len(a),3,W+3))
    for j in range(0,len(q),60000):
      b0=slice(j,j+60000)
      y=reorder(v[inv[b0]],rev[q[b0]])
      np.add.at(out,idx[b0],y)
    cap[n]=q[a],hit[a],last[a],ex[a],out,A[a],B[a]
    note('grouped',W,n,len(a))
    del v,idx,inv,stamp,ids
  if callback:return callback(cap,st,go,kind,zero,compat)
  del s
  adj=[list(compat(i)) if any(p) else [] for i,(_,p) in enumerate(st)]
  mask=1 if W==5 else 3
  ix=[];iy=[];wrap=[]
  states=set(int(i) for a in cap.values() for i in set(a[0]))
  for i0 in states:
    x=st[i0][0]
    i=i0
    for z in range(W):
      if i<0:break
      for j in adj[i]:
        if j in states:ix.append(i0);iy.append(j);wrap.append((x+z)//W)
      i=zero[i]
  i,j,wrap=map(np.asarray,(ix,iy,wrap))
  ans=np.zeros((2*K+2-lo,2))
  b=1000/999
  w,N,k,data=W,M,K,cap
  def group(n,v,rot):
    q,hit,last,exc,a,t0,t1=v
    ok=(t1 if rot else t0)<=n
    # minimal number of completed rows, cap at w+1
    h=last//w+1 if rot else (last+1)//w
    f=(hit>>1)|((hit&1)<<1) if rot else hit
    keys=(((q.astype(np.int64)*(w+2)+np.minimum(w+1,h))*4+f)*(r+1)+np.minimum(r,exc))[ok]
    lab,inv,nx=np.unique(keys,return_inverse=True,return_counts=True)
    inv=inv.ravel()
    q=lab//(r+1)//4//(w+2)
    sz=np.bincount(q,minlength=N)
    ind=np.cumsum(sz)-sz
    e=np.array([np.bincount(inv,u[ok]) for u in a.reshape(len(a),-1).T]).T
    return sz,ind,lab//(r+1)//4%(w+2),lab//(r+1)%4,lab%(r+1),e.reshape(len(e),3,-1),nx
  for n in range(lo,k*2+1):
    z=np.zeros(5)
    for t in range(n-k,k+1):
      na,ia,ha,fa,ra,ea,ca=group(n,data[t],False)
      nb,ib,hb,fb,rb,eb,cb=group(n,data[n-t],True)
      times=na[i]*nb[j]
      sel=np.flatnonzero(times)
      v=np.repeat(sel,times[sel])
      p=np.arange(len(v))-np.repeat(np.cumsum(times[sel])-times[sel],times[sel])
      u=ia[i[v]]+p//nb[j[v]]
      y=ib[j[v]]+p%nb[j[v]]
      h=ha[u]+hb[y]+wrap[v]
      ok=((h>=w)|(w==5))&(((fa[u]|fb[y])&mask)==mask)&(ra[u]+rb[y]>=r)
      h,u,y=h[ok],u[ok],y[ok]
      m=1+(h>w).astype(float)
      for ii in range(0,len(u),10000):
        sl=slice(ii,ii+10000)
        a,x1=ea[u[sl]],eb[y[sl]]
        x,y0=a[:,:,0],x1[:,:,0]
        prod=(x*y0).min(1)
        inner=(x*x1[:,:,1]).min(1)+(a[:,:,1]*y0).min(1)
        seam=((a[:,:,2:-1]*x1[:,:,-2:1:-1]).sum(2)+a[:,:,-1]*x1[:,:,-1]).min(1)
        z[2:]+=[m[sl]@d for d in [prod,inner,seam]]
    ans[n-lo]=np.array([z[2]*n/b,z[3]+z[4]])*b**n
    note('finite',W,n,ans[n-lo]*1e6)
  q,hit,last,_,v,_,_=cap[K]
  label,at,inv=np.unique((last//W*4+hit)*M+q,return_index=True,return_inverse=True)
  q,hit,last=q[at],hit[at],last[at]
  y=np.array([np.bincount(inv,x) for x in v[:,0,:].T])
  A,D=y[:2]
  S=D+(y[2:]**2).sum(0)/(2*A)
  del cap,data
  load=[sum(map(bool,p)) for _,p in st]
  arcs=[[],[],[],[]]
  for i,(x,p) in enumerate(st):
    if not any(p):continue
    j=i
    for z in range(W):
      if j<0:break
      x0=x+z
      arcs[0].append((i,j,0,1.,0.,x0//W))
      for k,u in zip(go[j],kind[j]):
        if k<0 or not u:continue
        h=int(x0%W==0)+2*int(x0%W==W-1)
        if load[j]==load[k]==1:
          arcs[1].append((i,k,h,*cost(u,0,True),(x0+1)//W))
        elif u&4:
          arcs[3].append((i,k,h,*cost(u),(x0+1)//W))
          for f,v in zip(go[k],kind[k]):
            if f<0:continue
            a0,d=cost(u,v)
            if load[k]==load[f]==1:
              a1,d1=cost(u);a2,d2=cost(v,0,True)
              if a1*a2<a0:a0,d=a1*a2,a1*d2+a2*d1
            arcs[2].append((i,f,h|2*int(x0%W==W-2),a0,d,(x0+2)//W))
        else:arcs[1].append((i,k,h,*cost(u),(x0+1)//W))
      j=zero[j]
  src,dst=map(np.array,zip(*[(i,j) for i in range(M) for j in adj[i]]))
  for H in ((0,6) if W==5 else (W,W+1)):
    F=(mask+1)*M*(H+1)
    need=((mask+1)*np.maximum(0,H-(last+1)//W)+(mask&~hit))*M+q
    Y=np.zeros((3,H+1,mask+1,M))
    for h in range(H+1):
      for j in range(mask+1):
        z=(last//W+1>=h)&(((hit>>1)|((hit&1)<<1))&j==j)
        for l,v in enumerate([A,S]):
          a0=np.bincount(q[z],v[z],minlength=M)
          Y[l,h,j]=np.bincount(dst,a0[src],minlength=M)
    ops=[]
    for L,m in zip(arcs,[0,1,2,1]):
      i,j,t,u,v,z=(np.array(l) for l in zip(*L))
      p0=np.arange((mask+1)*(H+1))[:,None]
      x=i+p0*M
      y=j+M*((mask+1)*np.maximum(0,p0//(mask+1)-z)+(p0&mask&~t))
      assert x.size<8000000 and u.min()>1e-38 and (v[v>0]>1e-38).all()
      ops.append((x.ravel(),y.ravel(),np.tile(u*b**m,len(p0)),np.tile(v*b**m,len(p0)),m))
    def step(V,l):
      i,j,u,v,m=ops[l]
      x=V[0,j]
      return np.array([np.bincount(i,z,minlength=F) for z in (x*u,V[1,j]*u+x*v,(V[2,j]+m*x)*u)])
    T=step(Y.reshape(3,-1),0)
    E=step(T,3)
    V=T+E
    for _ in range(100):
      Y=E+step(V,1)+step(V,2)
      if ((T+Y)*1.0000001<=V).all():break
      V=(T+Y)*1.0001
    else:raise ArithmeticError
    assert np.isfinite(V).all() and (V[V>0]>1e-110).all()
    ans[-1]+=np.array([A@(2*K*Y[0,need]+Y[2,need])/b,S@Y[0,need]+A@Y[1,need]])*b**(2*K)
  assert np.isfinite(ans).all() and ans.min()>0
  def up(x):return Q(int(1.000001*x*1e13)+1,10**7)
  return [(n,up(x),up(y)) for n,(x,y) in enumerate(ans,lo)]

drawings={}
def fin_graphs(w,ceiling=17,pair=False):
  if not pair and ceiling!=8:
    out=drawings[w,ceiling]
  else:
    out={}
    high=drawings[w,ceiling]={}
    for h,n,e,u in fin_boxes(w,ceiling):
      r=np.bitwise_count(e)+np.bitwise_count(u)-n
      for k in range(6 if ceiling==8 else 8 if ceiling==11 else 12,ceiling+1):
        for store,j in ((out,(n==k)&(r==1)),(high,(n==k)&(r>=2))):
          if j.any():store.setdefault((h,k),[]).append((e[j],u[j]))
  for (h,k),rows in sorted(out.items()):
    e,u=(np.concatenate(v) for v in zip(*rows))
    for j in range(0,len(e),4096):
      a,b=e[j:j+4096],u[j:j+4096]
      q=np.arange(w*h,dtype=np.uint64)
      m=sum((z[:,None]>>q&1).astype(np.uint8)*s for s,z in
         ((1,a<<1),(2,b<<w),(4,a),(8,b)))
      assert ((m!=0).sum(1)==k).all()
      yield k,m.reshape(-1,h,w)
def squares(M,n):
  a=np.pad(M!=0,((0,0),(1,1),(1,1)))
  b=a[:,1:]|a[:,:-1]
  k=(b[:,:,1:]|b[:,:,:-1]).sum((1,2))-n
  assert k.min()>=sum(M.shape[1:])+1 and k.max()<=3*n
  return k
def orbits(M):
  def code(A):return np.ascontiguousarray(A).reshape(len(A),-1).view('S'+str(A.shape[1]*A.shape[2])).reshape(-1)
  A=M
  u=code(M)
  best=np.ones(len(M),bool)
  same=np.ones(len(M),int)
  for _ in range(3):
    A=np.rot90(((A<<1)&15)|(A>>3),3,(1,2))
    if A.shape==M.shape:
      v=code(A)
      best&=u<=v
      same+=u==v
  return M[best],4//same[best]
def fin_total():
  tab=fin_prepare(fin_data())
  rows=[[0,0,0] for _ in range(6)]
  sums=np.zeros((6,52),np.int64)
  for w in range(2,8):
    for n,M in fin_graphs(w):
      M,h=orbits(M)
      if not len(M):continue
      k=squares(M,n)
      r=rows[n-12]
      a,b=fin_price(M,0,tab)
      assert max(int(a.max()),int(b.max()))*len(a)*4<1<<63 and (a>0).all() and (b>0).all()
      r[0]+=int(h.sum())
      r[1]+=int(a@h)
      r[2]+=int(b@h)
      assert r[2]<1<<63
      np.add.at(sums[n-12],k,b*h)
  assert [r[0] for r in rows]==[1927,6616,28942,100716,406185,1441676]
  return rows,[[(k,int(x)) for k,x in enumerate(v) if x] for v in sums]
def small_cases(mask,expected):
  from fractions import Fraction as Q
  import json
  from hashlib import sha256
  tab=fin_prepare(fin_data())
  points={}
  for w in range(2,5):
    for n,M in fin_graphs(w,11):
      for tr in range(1+(w!=M.shape[1])):
        a,b=fin_price(M,tr,tab)
        for j,m in enumerate(M):
          key=tuple(sorted((int(y),int(x),5-d) if tr else (int(x),int(y),d)
            for y,x in zip(*np.nonzero(m)) for d in (2,3) if m[y,x]&(1<<d)))
          assert key not in points
          points[key]=n,int(a[j]),int(b[j])
  keys=sorted(points)
  assert len(keys)==513
  assert sha256(json.dumps(keys,separators=(',',':')).encode()).hexdigest()=='a6f93c204c3e6feb4c5888fb3d7428f0e13e89485fa9f04678a936230aef9bfc'
  assert mask.bit_length()<=513 and mask.bit_count()==104 and expected==104
  x=y=0
  b=Q(1000,999)
  for i,key in enumerate(keys):
    if mask>>i&1:
      n,g,h=points[key]
      x+=n*b**(n-1)*g
      y+=b**n*h
  return [int(-(-q*10**12//2**66)) for q in (x,y)]
def bands(rows,k=36):
  import numpy as np, math
  from fractions import Fraction as F
  from itertools import product
  from math import prod,isqrt
  schedule=[42, 42, 41, 40, 39, 37, 35, 32, 29, 27, 25, 23]
  assert len(schedule)==12 and 0<min(schedule)<=max(schedule)<=48
  w=25
  positions=(0,14)
  S0=2**60
  D=2**18
  tilt=F(51,50)
  flip=lambda x:x&5|(x&2)<<2|(x&8)>>2
  def rate(v,n):
    q=prod(v)*(tilt**n*D)**2/S0**(2*n)
    return isqrt((q.numerator-1)//q.denominator)+1
  G={tuple(r[3:-4]):r[-4:-2] for r in rows if r[0]=='GROUP' and r[2] in (1,4)}
  si={x:rate(v,1) for (x,*rest),v in G.items() if not rest}
  P={}
  for key,x,y,t,*values in (r for r in rows if r[0]=='PAIR'):
    if not t:P[x,y]=rate([min(a*b,S0*c) for a,b,c in zip(G[x,],G[y,],values)],2)
  one=lambda x:max(si[x],si[flip(x)])/D
  two=lambda x,y:max(P[x,y],P[flip(x),flip(y)])/D
  cls=lambda x,y:x.bit_count()+y.bit_count()-4
  factors={}
  for x,y,p,r in product((12,13,14,15),(9,11,13,15),(6,7,14,15),(3,7,11,15)):
    j=cls(x,y)
    m=j+cls(p,r)
    if j>2 or m>3:continue
    q=0
    if m:
      den=F(two(x,y))*F(two(p,r))*S0
      for key in ((x,y,r,p),tuple(map(flip,(p,r,y,x)))):
        a=prod(G[key])*(10**5*tilt**4/den)**2
        q=max(q,isqrt((a.numerator-1)//a.denominator)+1)
    f=j,p,r
    factors[f]=max(factors.get(f,0),q/100000)
  assert len(factors)==31 and max(factors.values())<1
  def horizontal(exclude):
    A=np.zeros((9,5,5,9))
    keys=[(0,0)]
    for i,(b,col) in enumerate(keys):
      for s,n,e in product(range(2),repeat=3):
        a=col|s|2*n
        if exclude and a==3:continue
        r=int(bool(b))+2*s+8*n+4*e
        if r and r not in si:continue
        h=(int(b>1) or r) if e else 0
        key=h,a if h and exclude else 0
        if key not in keys:keys.append(key)
        v=two(b,r) if b>1 else 1 if not r or e else one(r)
        for z in (range(1,5) if s else [0]):
          ratio=1
          out=n
          if b>1:
            if b&2 and s and (z-2,b,r) in factors:ratio=factors[z-2,b,r]
            elif b&8 and n and cls(b,r)<=2:out=2+cls(b,r)
          A[i,z,out,keys.index(key)]=v*ratio
    assert len(keys)==9
    return A
  B=np.zeros((10,2,2,10))
  B[0,0,0,0]=B[1,0,0,1]=1
  B[0,1,1,1]=.102-one(10)
  for i in range(2):
    a,b,c,d=range(2+4*i,6+4*i)
    m,n=(6,9) if i else (12,3)
    B[0,i,1-i,a]=-1
    B[a,1-i,i,1]=two(m,n)
    B[a,0,0,b]=two(m,5)
    B[b,0,0,c]=1
    B[c,0,0,b]=two(5,5)
    B[b,1-i,i,1]=one(n)
    B[c,1-i,i,1]=two(5,n)
    B[0,i,1-i,d]=B[d,0,0,d]=B[d,1-i,i,1]=.102
  st=np.zeros((10,5,5,10))
  st[:,:,:2]=B[:,[0,1,1,1,1]]
  base=[horizontal(False),horizontal(True),st]
  def tr4(w):
    mats=[]
    for p in base:
      x=p[:,:2,:,:].copy()
      m=np.stack((x[:,:,0],x[:,:,1:].sum(2)),2)
      mats.append(m)
    tot=big=0.
    def loc(word,ab):
      mm=[abs(mats[j]) if ab else mats[j] for j in word]
      shape=tuple(len(o) for o in mm)
      v=np.zeros(shape);v[(0,)*4]=1.
      ops=[x.transpose(1,0,2,3).reshape(2*len(x),-1) for x in mm]
      for k in range(w):
        r=np.zeros((2,*shape))
        r[0]=v
        for o in ops:
          b=len(o)//2
          tail=r.shape[2:]
          r=(o.T@r.reshape(len(o),-1)).reshape(2,b,*tail).transpose(0,2,3,4,1)
        s=r[0].copy()
        r.fill(0);r[1]=v
        for o in ops:
          b=len(o)//2
          tail=r.shape[2:]
          r=(o.T@r.reshape(len(o),-1)).reshape(2,b,*tail).transpose(0,2,3,4,1)
        v=s+r[1]
      return float(v[tuple(int(j==2) for j in word)])
    for word in product(range(3),repeat=4):
      orbit={word[i:]+word[:i] for i in range(4)}
      if min(orbit)!=word:continue
      v=loc(word,False);u=loc(word,True) if 2 in word else v
      tot+=len(orbit)*(-1)**word.count(1)*v
      big+=len(orbit)*u
    rad=big*1.e-10+1e-25
    assert 0<tot+rad<.818**4-1.e-8 and big<100
  tr4(w)
  def nrm(x):return np.sqrt(np.sum(np.square(x)))
  def op0(i,w):
    return [m[:1] if not i else (m[:,:,:,j:j+1] if i+1==w else m) for m,j in [(K[0],0),(N[0],0),(S[0],1)]]
  def bottom(w):
    r=K[0][:,0]
    T0=np.zeros((len(r)+1,5,len(r)+1))
    T0[:-1,:,:-1]=r
    T0[-1,0,-1]=1
    T0[-1,1:,:-1]=r[0,1:]
    return [T0[-1:]]+[T0]*(w-2)+[T0[:,:,:1]]
  U=np.eye(5)
  U[1:,1:]=np.array([[1.2,.6,.6,.6],[0,1.75,0,0],[0,0,1.75,0],[0,0,0,1.75]])
  W=np.eye(5)
  W[1:,1:]=np.array([[5/6,-2/7,-2/7,-2/7],[0,4/7,0,0],[0,0,4/7,0],[0,0,0,4/7]])
  def transform(o):return np.einsum('pi,aijb,qj->apqb',W.T,o,U,optimize=True)
  K,N,S=[[transform(o)]*2 for o in base]
  L=np.array([[1,0,0,0,0],[0,1,1,1,1]])@W
  Mbound=[np.einsum('pi,aijb,qj->apqb',abs(W).T,abs(o),U,optimize=True) for o in base]
  def bom0(i,w):
    return [m[:1] if not i else (m[:,:,:,j:j+1] if i+1==w else m) for m,j in zip(Mbound,(0,0,1))]
  def flag(xs,i):
    if i not in positions:return xs
    result=[]
    for j,x in enumerate(xs):
      y=np.zeros((len(x),10,10,x.shape[3]))
      y[:,5:,5:]=x
      k=1+(j==2)
      y[:,:5,:5,:k]=x[:,:,:,:k]
      y[:,:5,5:,k:]=x[:,:,:,k:]
      result.append(y)
    return result
  def op(i,w):return flag(op0(i,w),i)
  def bom(i,w):return flag(bom0(i,w),i)
  def parts(x,b,i,w):
    ls=[]
    for u,sgn in zip(op(i,w),[1,-1,1]):
      t=np.einsum('aijb,cid->jacbd',u,x,optimize=True)
      ls.append(t.reshape(x.shape[1],len(u)*len(x),-1)*(sgn if not i else 1))
    return ls+[b.transpose(1,0,2)*(-1 if not i else 1)]
  def first(w):
    a=bottom(w)
    for i in positions:
      x=a[i]
      z=np.zeros((len(x),10,x.shape[2]))
      z[:,:5,0]=x[:,:,0]
      z[:,:5,-1]=x[:,:,-1]
      z[:,5:,1:-1]=x[:,:,1:-1]
      a[i]=z
    return a
  def pack(x):
    return x.shape[-1],[(u,w[:,u]) for w,t in zip(x,x.any(1)) for u in [np.flatnonzero(t)]]
  def gram(x,A,y):
    M=np.zeros((x[0],y[0]))
    for (i,b),(j,c) in zip(x[1],y[1]):
      if len(i) and len(j):M[i[:,None],j]+=b.T@(A@c)
    return M
  def update(a,k):
    w=len(a)
    def parts(i):
      y=[]
      for r,s in zip(op(i,w),(1,-1,1)):
        d=r.shape[2]
        t=np.einsum('aijb,cid->jacbd',r,a[i],optimize=True)
        y.append(t.reshape(d,len(r)*len(a[i]),-1)*(s if not i else 1))
      return y
    G=[np.ones((1,1))]
    for i in range(w-1):
      l=parts(i)
      if i==0:
        X=np.concatenate(l,axis=2).reshape(l[0].shape[0],-1)
        G.append(X.T@X)
      else:
        q1=np.cumsum([0]+[x.shape[1] for x in l])
        q2=np.cumsum([0]+[x.shape[2] for x in l])
        M=np.empty((q2[-1],q2[-1]))
        l=list(map(pack,l))
        for j,x in enumerate(l):
          for u in range(j+1):
            y=l[u]
            A=G[-1][q1[j]:q1[j+1],q1[u]:q1[u+1]]
            H=gram(x,A,y)
            M[q2[j]:q2[j+1],q2[u]:q2[u+1]]=H
            if j!=u:M[q2[u]:q2[u+1],q2[j]:q2[j+1]]=H.T
        G.append(M)
    R=np.ones((1,1));out=[]
    for i in range(w-1,0,-1):
      l=parts(i)
      if i==w-1:Y=np.concatenate(l,axis=1)
      else:
        H=np.split(R,np.cumsum([x.shape[-1] for x in l])[:-1])
        Y=np.concatenate([x@r for x,r in zip(l,H)],axis=1)
      W=Y.transpose(1,0,2).reshape(Y.shape[1],-1)
      sv,V=np.linalg.eigh(W.T@G[i]@W)
      R=W@V[:,-k:]
      d=a[i].shape[1]
      out.append(V[:,-k:].T.reshape(-1,d,Y.shape[-1]))
    out.append((np.concatenate(parts(0),axis=2)@R).transpose(1,0,2))
    return out[::-1],G
  def fields(x,b,i,w):
    xx=parts(x,b,i,w)
    big=[]
    for u in bom(i,w):
      z=np.einsum('aijb,cid->jacbd',u,abs(x),optimize=True)
      big.append(z.reshape(x.shape[1],len(u)*len(x),-1))
    return xx,big+[abs(xx[3])]
  def bounds(w,b,a,init):
    E=[np.ones((1,1))]*3
    P=[[1.,1.,1.,1.]]
    for i in range(w-1,0,-1):
      if init:
        xx,bg=fields(a[i],b[i],i,w)
        for j in range(3):
          y=abs(xx[j])+1.e-12*bg[j]
          E[j]=((y@E[j])@y.transpose(0,2,1)).sum(0)
      else:
        for j,(o,g) in enumerate(zip(op(i,w),bom(i,w))):
          y=abs(o)+1.e-12*g
          E[j]=np.einsum('aijc,cd,bijd->ab',y,E[j],y,optimize=True)
      P.append([nrm(x) if init else np.trace(x) for x in E]+[np.sqrt(len(b[i]))])
    return np.sqrt(np.asarray(P[::-1]))
  def verify(a,b,init,G):
    w=len(a)
    assert len(b)==w==25 and k<=48
    for i,x in enumerate(b):
      assert np.isfinite(x).all() and max(x.shape)<=52
      if i==0:
        assert len(x)==1 and nrm(x)<=4.
      else:
        z=x.reshape(len(x),-1)
        assert nrm(z@z.T-np.eye(len(z)))<1e-9
    bnd=bounds(w,b,a,init)
    assert np.isfinite(bnd).all() and bnd.max()<1000
    err=0.
    E={(j,l):np.ones((1,1)) for j in range(4) for l in range(j+1)}
    for i in range(w):
      xx,bg=fields(a[i],b[i],i,w)
      assert all(nrm(t)<500 for t in bg)
      bg=list(map(pack,bg))
      for j,x in enumerate(xx):
        for l in range(j+1):
          y=xx[l]; A=E[j,l]
          assert nrm(A)<1.e6
          if j<3 and i<w-1:
            q=np.cumsum([0]+[x.shape[2] for x in xx[:3]])
            E[j,l]=G[i+1][q[j]:q[j+1],q[l]:q[l+1]]
          else:E[j,l]=(x.transpose(0,2,1)@(A@y)).sum(axis=0)
          t=nrm(gram(bg[j],abs(A),bg[l]))
          u=1.12e-16*(sum(A.shape)+10+(200 if init else 120))
          e=u*t*(1 if j==l else 2)*bnd[i,j]*bnd[i,l]
          err+=e
    v=[float(z[0,0])*(1 if j==l else 2) for (j,l),z in E.items()]
    r=math.fsum(v)
    err=1.0001*(err+3.e-15*sum(map(abs,v)))+1.e-40
    assert math.isfinite(r+err) and r>=-err
    V=np.array([[1.]])
    for x in b:
      x=x.reshape(len(x),-1,5,x.shape[2]).sum(1)
      z=np.einsum('lij,ki->klj',x,L)
      V=(z.transpose(0,2,1)@(V@z)).sum(axis=0)
    assert np.isfinite(V).all()
    p=np.sqrt(abs(float(V[0,0]))+1.e-6*nrm(b[0])**2+1.e-40)*1.000001
    e=np.sqrt(r+err)*1.000001
    return p,e,r,err
  def section(b):
    return [np.einsum('lafj,kf->aklj',x.reshape(len(x),-1,5,x.shape[2]),L) for x in b]
  def dot(a,b):
    v=np.ones((1,1))
    for x,y in zip(a,b):
      v=sum((x[i].transpose(0,2,1)@(v@y[j])).sum(0) for i in range(len(x)) for j in range(len(y)) if len(x)==1 or i+j)
    return float(v[0,0])
  a=first(w)
  p0=err=total=0
  last=None
  for m in range(2,14):
    b,G=update(a,schedule[m-2])
    p,e,r,er=verify(a,b,m==2,G)
    del G
    x=section(b)
    newerr=.818*err+2*e
    if m>=8:
      for v,g,j,u in ((last,p0,err,nrm(a[0])),(x,p,newerr,nrm(b[0]))):
        if m==8 and v is last:continue
        total+=dot(x,v)+1.e-6*u*nrm(b[0])+newerr*g+j*p+3*j*newerr
    last=x;p0=p;err=newerr
    a=b
  total=1.00001*(total+.818*(p+err)**2/.182)+1.e-20
  note('nano',total*1.e9)
  assert 0<total<67.e-9
  return 67
"""Check the physical bond coefficients used in the finite table."""
from fractions import Fraction as Q
def check_contacts(rows,b):
  expected={("CENTER",d):abs(b[d]) for d in (2,3)}
  g=Q(1357,2000)
  for d,s,t,z in ((2,1,0,g),(2,3,2,g),(2,3,0,1),(3,2,0,g),(3,3,1,g),(3,2,1,1)):
    expected["J",d,s,t]=3*z
  assert b[:2]==b[2:]
  for row in rows:
    if row[0] in ("CENTER","J"):
      assert Q(row[-1],1<<60)>=expected.pop(tuple(row[:-1]))
  assert not expected
SELECTION={104:6546787484059210869359564549040987653272908168247626974896519517317363573004664567597346461987132351653924484151099910172376775064275661359634457150112}
def mixed_bound(rows,W,H,V,rates):
  from collections import Counter,defaultdict
  from fractions import Fraction as F
  from math import isqrt,prod
  if not __debug__:
    raise RuntimeError("Tests require assertions")
  S=2**60
  U=S*S
  B=2**28
  A=10**6
  K=19440000
  def sqrt_up(q):
    return isqrt(q-1)+1 if q else 0
  def upper(pair):
    return sqrt_up(pair[0]*pair[1]*U)
  def lower(pair):
    return isqrt(pair[0]*pair[1]*U)
  def table():
    names,ord0,normal,internal,ports,edges,centers,J=[],[],[],[],[],[],{},defaultdict(list)
    for tag,*a in rows:
      if tag=='GROUP':
        j,t=a[:2]; assert j==len(names)
        mask=tuple(a[2:-4]);assert len(mask)==min(t,6)
        names.append((t,mask))
        ord0.append(a[-4:-2]);normal.append(lower(ord0[-1]));internal.append(upper(a[-2:]))
        ports.append([])
      elif tag=='PORT':
        j,k,d=a[:3];assert j==len(names)-1 and len(a)==15
        ports[j].append((k,d,[upper(a[t:t+2]) for t in range(3,15,2)]))
      elif tag=='PAIR':edges.append(a)
      elif tag=='CENTER':centers[a[0]]=a[1]
      elif tag=='J':J[a[0]].append(tuple(a[1:]))
      else:raise AssertionError(tag)
    assert len(names)==489 and sum(map(len,ports))==1088 and len(edges)==98
    ids={x:k for k,x in enumerate(names)}
    assert len(ids)==len(names)
    singles={m[0]:i for i,(t,m) in enumerate(names) if t==1}
    assert len(singles)==11
    link={}
    for edge in edges:
      m,n,d=edge[:3];i=singles[m];j=singles[n]
      alt=[min(edge[3+l]*S,ord0[i][l]*ord0[j][l]) for l in (0,1)]
      key=(m,n,d);assert key not in link
      link[key]=upper(edge[5:7])
      names.append((2,(m,n)));normal.append(isqrt(prod(alt)));ord0.append(alt)
      internal.append(upper(edge[7:9]))
      p=[]
      for k,(u,v,b) in enumerate(((i,j,d+2),(j,i,d))):
        other=upper(ord0[v])
        for pos,d0,charges in ports[u]:
          assert pos==0
          if d0!=b:p.append((k,d0,[-(-q*other//U) for q in charges]))
      ports.append(p)
    assert len(names)==587 and sum(map(len,ports))==1424
    for i,(t,m) in enumerate(names):
      assert normal[i]>0 and internal[i]>0
      keys={(k,d) for k,d,v in ports[i]}
      assert len(keys)==len(ports[i]) and all(m[k] & (1<<d) for k,d in keys)
    return names,ids,singles,ord0,normal,internal,ports,link,centers,J
  names,ids,singles,ord0,normal,internal,ports,link,centers,J=table()
  def row_ports():
    from base64 import b85decode
    from struct import unpack
    vals=iter(unpack('<440H',b85decode(b'7XUj4Cjlh@?FIM;T?ljs-Uf*iHxc9qp#-!A*$3(fi4(8~g9h;ei4%zv8U~3IzXbFGi4&Lui4zeLj|3bC`41cinFfgyatR#=_7AcKw+zS!(FlnX1qU4m77(Kbi4#Nzi4*PxTM>x{#RZ8I&IPp)SqH8N(F+p^4F+itZU=M)i4(X5*#e0ZX9$D_e-4HQi4)-lrwEA%i4%zvM+uP#kPk@(o&|{$*$BP{=m?1ui4$K2i4%zv4+P%@zX-ezi4zD1i4z_NJ^+*i;t@v&ss+*!NCsI1i4%kdfCGsWfCbVKat0#?&JxQ6z62%(i4&g(i4$c8D+7rWxd@yGvj%krybdS`uLi^rUk2L-i4#r`@&<1PL<flz7z2qDg9IK08V4~Ei4$xCi4*Ar(h&&<i4*SzA_y}GO%3w^O#mDLqy>!vg9qaXatDb9ngxjy&=D~Pt_8yd*aC?Y^9J@0-3Cqu`380nECz`amk|>N90pPcTL#z#^#z^>5D1S3RRf6=i4z7001?y%@dfe*;spW`i4(~OCkT`VnhA*$h6srh{R2@2i4%zvL<S-fx(DC`83s}S&HyM0SqA70Zwb*0Q3!bke-GXVa0p5cpawMti4$K4JPx)7i4#u(tp-B@jsSB2&I51&>;_T?0RRpFP6yluT>t?9;0AmE(f|t%;|>D=!T_cKV+~9Wod6*V6#;|-<^a|JmI3bo)(JBK)&Z>!5&#_l%nrW`+W`gva1DY1mI0pwZV8Y801G|?u>%hSJ_FbT^Z{T2R|}Q_6%8T)@Bv!^X9>9g{sN@}D+%WTQURp^lL><X(g3{xyb4eOk^sB_jR|i7v<#pD!wwn%?Eo|cPzi+qIu2<8iUo}abpS{K{{h7S-~$T;%mf?>3k6C58v$JbQw#_Td;!V;Q~)>&ZUXrLi2)`8#sH`Ya{;;tLjn5%5&=yCy#TrZp$R<)jRv*=Lk!{plmL4HnE{IdeF%~V=>#YOTmUKzCjc7(MFDjI#R&2NX#m*(odAdcBnzPg-~-GAF96{I@d?%eCIEW@y#R0lrU@wky#)^g*aI>FRRNs<NdYPeCjoi^yZ~<jfdF+0SOF&pOaY$&jQ~sm+5k-kT?NVk@B%jkkpY(lRszuk%>h~k')))
    allowed=set(singles.values())|{489+i for i,q in enumerate(link) if q[2]==0}
    for i,(t,ms) in enumerate(names):
      if t==4 and 1<=len(ports[i])<=3 and all(m&z==z for m,z in zip(ms,(12,9,3,6))):
        allowed.add(i)
    N=len(names)
    V=names.copy()
    P=ports.copy()
    B=normal.copy()
    R=internal.copy()
    for m,j in singles.items():
      if m.bit_count()==2:
        allowed.add(len(V))
        V.append((1,(m,)))
        P.append(ports[j])
        B.append(U//10)
        R.append((U*114+999)//1000)
    av=defaultdict(list)
    for i in sorted(allowed):
      t,ms=V[i]
      cost=F(R[i],B[i])
      for k,d,x in P[i]:
        a=U if t==1 else upper(ord0[singles[ms[k^1]]]) if t==2 else 0
        z=next(vals)
        cost+=F(z,100)
        av[d].append((i,ms[k],x,a,z))
      assert cost<=F(39*t,2)
    assert allowed.isdisjoint(omit)
    assert len(allowed)==158 and next(vals,None)==None
    total=0
    for d in (2,3):
      for i,m,x,a,p in av[d]:
        for j,n,y,b,q in av[d-2]:
          total+=1
          if min(i,j)>=N:
            assert p+q>=130
            continue
          z=B[i]*B[j]
          h=centers[d]*z+S*(x[0]*y[1]+x[1]*y[0])+sum(c*x[2+r]*y[2+t] for r,t,c in J[d])
          if h*100>S*z*(p+q):
            assert a and b and link[m,n,d-2]*a*b*100<=U*z*(p+q)
    assert total==24592
    print('band contacts',total)
  row_ports()
  def bare(m):return F(W[m]*1000,B*1007)
  def scales(bad):
    assert len(rates)==83 and all(0<a<B for a in rates.values())
    assert len(link)==98 and all(0<a<=B for row in H+V for a in row)
    for m,i in singles.items():assert bare(m)**2*U>=prod(ord0[i])
    for j,(m,n,d) in enumerate(link):
      k=max(m.bit_count(),n.bit_count())
      assert (bare(m)*bare(n)*F((H,V)[d][m][n],B)**k*U)**2>=prod(ord0[489+j])
    def weight(m,d,x):
      assert m&(1<<d) and x&(1<<(d^2))
      a,b=(m,x) if d>=2 else (x,m)
      return F((H,V)[d%2][a][b],B)
    base={};contact={};upper0={}
    for key,num in rates.items():
      c=F(num,B)
      r=len(key);lo=[t//16 for t in key];top=[t%16 for t in key]
      cases=[lo] if 0 not in lo else [[lo[0],m,lo[2]] for m in (5,7)]
      for row in cases:
        ms=tuple(row+top[::-1]);i=ids[2*r,ms]
        assert i not in base and i<377
        scalar=prod(bare(m) for m in ms)*c
        for line in (row,top):
          for a,b in zip(line,line[1:]):scalar*=weight(a,2,b)
        for a,b in zip(row,top):
          if a&8:scalar*=weight(a,3,b)
        if r==3:scalar*=prod(F(rates.get(key[k:k+2],B),B) for k in range(2))
        tags=[]
        for pos,d,v in ports[i]:
          tags.append({x:weight(ms[pos],d,x) for x in singles if x&(1<<(d^2))})
        low=scalar*prod(min(a.values()) for a in tags)
        assert low**2>=F(prod(ord0[i]),U)
        base[i]=int(low*U)
        for p,a in enumerate(tags):
          for x,h in a.items():
            contact[i,p,x]=int(U*low*(h/min(a.values()) if bad!='erase' else 1))
    assert len(base)==92
    for i,(t,ms) in enumerate(names):
      if t in (1,2):base[i]=normal[i]
    assert len(base)==201
    return base,contact
  def average(bad):
    base,contact=scales(bad)
    v={};share={};prices={};available=defaultdict(list)
    cap=14500000
    from base64 import b85decode
    import zlib,struct
    read=iter(struct.unpack('<549I',zlib.decompress(b85decode('c-lRbd036<8^=HIbWWR8oa#7rQnV;1WhtcPoE9>pB2f{ew9ur*Hj^z%D9w;%7$Fy0rXf4oelfXZX=E8RmL}U=GM0uiOj&;Cyw{9Bp6h<D_j%v@y}$SOb3cE2<}o*KIX5r-%A$rEVcj<`Bw34M_~^F|g~3$j-k(ca;~LJ7`M~psO_Jc=g)BLc!Ti;ZLeueVp)NR$Ys+?WVpgkUze%OQ{$Sxr$s1fMQkgp?QEx?lv~V=!EJaISNX~~W5~OPe3U6OGNmk|;GkUMRur#w>Qhx0od#6V6_w!&Oea>0JwoYTc_ZIY3`veQaCw%uhQ?Ks&Q-+rok!(}Mk>68zaL`y9HsrY^;i^*V`@l-tK2jldSY;ut$aRpWoQ>dCOf17{NAhFkN!Ffr<>LDleE37nAj1jhISfUwZV~DtAI4j4<AaYg-W7Yu-!+}>6Uvw%S<AL5X_(}<OXBCJ)Ae})D++($MZJlz;--x>=W!^v`*<_8b2-DR7SbbgCS@}>F>ZCMWOG9tUtNi#|Ho+L4J)Y*luJ{a{b_m?gvaIzVRn+2&@o(}p&L!PA8N>KnZW&g8?v{Wk?TL1QXg}SL0s9H3pnj{i><q}*zxi^o*hfjTNXHjgCSe^X~qb4$4}sW$3})tEG1pGmG$FucoQC{r#W<h`j-7fhZgX8*%(4jCh(vk0{uH_<TZxTseMQ4@HMF!cli3n7RpYA^IV&|>iuXmzhog99jABCIGG0(<9Mun-fmRKIY+sWp^%~oGhpq3T)abqscKBb`idH_A!jLgBNw_mRiS>6#Z0#teu#(_b6Wly&SmR->g2V^Ue$8xsTs0`6Is`3|4HZEp1tvV6T``mLot!X;}&?AKg~0!aLhx}c82ByMM$+Z<@H!ieEkM?H6(EDeHBx8%1K*18M`P;F;8u>OpJ$Zw$Sw0oAG}+^8IvM_60eR|D?ZoW*TPv>A!)g`eK|^mqVrdC`#{i;c9^~!Of<;D>0*Jkc4TLQcA7Tsb&(XU936UML|paIPtsYn<_E-Ow(uEk}fQ(jivo?67%HdMDF;Ee>5gIwHl+p$CQ7%J8(S52AjTS9LqFk(^E&{ti4F{ok;A9ZtNb>pZs~AjBe@94&zbSl=;!Ah@-Y%#)e`8(l#0p@>^HRS}m9rF@{*hP~tlr@ti*Zk2QlKViRkR8VZ)hO8S0G=h@LL9?es7ZRR2F`YuDV?*gG;su{Y@AMZb;JnijH?kzX6&zKW)$e)B3KXC<q<;Im~8GQ3Fjj6Mp==G%^HQ)OZu-FlYiyD${_hm(zD@QuqXzo6Mst>);n_$neDJoVCR&gLhLyLDD$!~`f-)h8$E2fP9OndHCL4o$(aOq=)S(%c_p5BZ}JjfT71BH-*UCB1p&{i9ae~6rY>c8k-SxL~t57ZWCal7<q^3)axjaD>DR1BKbm6OA)F?#2LCenrGlAfF!JBS4#(Y!iuOW0-=5`$3`K5=FGqmkHY`ru_AOl5*vjQ+Nk+*s+tylNF;lT{?2)95@G0_rd0XzWDdh)7;9_ovO@f!!MeDcnAgk;j9%(AppWj>mXc9puA|F(mfs!QDfagms$n(#)QS9m5!$-jA7G{VDoiAUoR>eBNfo;S_r<2Tm*s@FL>okL=az3(#tNnP$qp>pohhM$yeC4$tatyfW%1)}^b-AlIHFEed`z$`gImc{m`_iTcfb#GJZ(cRac=*q}F_58Xr$bp4l2cjQKb3v*;HoEh4SZ<T|^*pTcj?&}0ou0N4c6F!FD?8Z_o^k>dmXTfn#ElZ7zNb$8KCDa7N(E)^C3?wPQj@6+DDZjjs%-IT}wHoAFf5NpI)&zGU-NP7Vf(d)84JbENQeY6pHhW*j9@l4kuo;VUO$jUZAj@D79&3%+tZ|{|Bqd80n-PD<hYh>^P&>u(=tLw+*#NG#SRh$-n6gEwoL+BB+JX?#%d0WNMGw3hofz@fl7*=<EXp(#PI40CMEgJ%%2oWVP;hBTKW?A0qa@jZ#B2-Nw0+fiJx$x!_Izgw`?>J8raNtWO}MQN;>7lMD2vM3++@h_wiY~FU`=w=Y!tKRkW(!qYWX<yCk*3In6>D~e=}v9UXEqAc21=Skdbp5+rO=aOHuBu{KA}^-L|N=T2qo_N%fK;bY6|(Vy!ES<D5lCGRLaLnbPqZ<S>Hf;Uh)X-sE><e6pSBvyPi=t<R-fQaCkz7RQ{GEZpHsgAmAu4r7tI(}G5v)3@KMm^Dp>Y0UtBiIwAO<$}dncOu>0cva&;{#zfC#s!G$W|%v7g6wG7<s`DBo8A3dc6MpCUDvYKq}4aE!-g2G*EL#R6<WV9*2zDyr>m=Imy&+PR;;<<gR1K&>dO6ajqdS@MP1GkwF7&?`-uIY|L?r%U2)<-x%DSLbzJK9|MB^M9|^!T'))))
    for i in sorted(base):
      k=len(ports[i])
      units=[(next(read)*1001+999)//1000 for _ in range(k*(1+(names[i][0]==1)))]
      assert i in base and i not in v and min(units)>=0
      k=len(ports[i])
      left=units[:k];right=units[k:]
      t,ms=names[i]
      assert len(left)==k and len(right)==(k if t==1 else 0)
      prices[i]=left
      v[i]=F(internal[i],base[i])+F(sum(left),A)
      if t==1:
        for (p,d,_),x in zip(ports[i],right):
          share[ms[0],d]=x if bad!='share' else 0
      for p,(k,d,x) in enumerate(ports[i]):
        other=U if t==1 else upper(ord0[singles[ms[k^1]]]) if t==2 else 0
        available[d].append((i,p,ms[k],x,other))
    assert set(v)==set(base) and len(share)==28
    assert next(read,None)==None
    for m,i in singles.items():
      z=F(cap-sum(share[m,d] for _,d,_ in ports[i]),A)
      assert v[i]<=z
      v[i]=z
    maxima={}
    for i in base:
      t,ms=names[i]
      if t==2:
        m,n,dr=list(link)[i-489]
        den=max(bin(m).count('1'),bin(n).count('1'))
        assert v[i]<=v[singles[m]]+v[singles[n]]+F(den*(share[m,dr+2]+share[n,dr]),A),(i,'pair incidence budget')
      else:
        cost=(v[i]+(F(sum(share[ms[0],d] for _,d,_ in ports[i]),A) if t==1 else 0))/len(ms)
        assert cost<=F(cap,A),(i,'per-site budget',float(cost))
        maxima[t]=max(maxima.get(t,F(0)),cost)
    trials=0;direct=0
    for d in (2,3):
      for i,p,m,x,a in available[d]:
        for j,q,n,y,b in available[d-2]:
          trials+=1
          s=contact.get((i,p,n),base[i]);t=contact.get((j,q,m),base[j])
          rhs=(prices[i][p]+prices[j][q])*s*t
          lhs=centers[d]*s*t+S*(x[0]*y[1]+x[1]*y[0])
          lhs+=sum(c*x[2+r]*y[2+z] for r,z,c in J[d])
          if lhs*A<=S*rhs:continue
          direct+=1
          assert a and b and link[m,n,d-2]*a*b*A<=U*rhs,(i,p,j,q,'contact shortfall')
    for t,cost in maxima.items():print('max type',t,cost,float(cost))
    print('blocks',len(base),'ports',sum(map(len,available.values())),'links',trials,'direct needed',direct)
    assert trials==34023
    return F(cap,A)
  return average('')
def check_prices(W,s,rc,tau,site,H,V,rates,rows):
  import numpy as np
  from collections import defaultdict
  if not __debug__:raise RuntimeError("assertions required")
  from math import prod,sqrt
  from fractions import Fraction as Q
  from itertools import product
  from functools import lru_cache
  d=range(4)
  nt=range(16)
  ar=range(-2,3)
  B=[1,1,2,1,1,2,1,1,2,1,1]
  m=np.array([0,1,0,-1,1,0,-1,1,0,-1,0])
  idx={i:np.flatnonzero(np.subtract.outer(m,m).ravel()==i) for i in ar}
  scale=1<<28
  assert len(s)==11 and min(s)>Q(1,100) and sum(x*x for x in s)==1
  assert W.shape==(16,11,11,11,11) and W.dtype==np.int64 and len(rc)==4
  assert len(site)==len(H)==len(V)==16 and site[0]==scale
  assert all(type(x)==int and 0<=x<=scale for x in site)
  assert all(bool(site[j])==(j==0 or j.bit_count()>=2) for j in nt)
  for ax,table in enumerate((H,V)):
    for i,row in enumerate(table):
      assert len(row)==16
      for j,x in enumerate(row):
        assert type(x)==int and 0<x<=scale
        if not (site[i] and site[j] and i&(4<<ax) and j&(1<<ax)):assert x==scale
  assert len(rates)==83 and sum(len(key)==2 for key in rates)==36
  for key,v in rates.items():
    assert len(key) in (2,3) and all(type(a)==int and 0<a<256 and a%16 and (a<16 or a//16&8) for a in key)
    assert type(v)==int and 0<v<scale
  assert 0<tau<Q(1,10**7)
  for repair in rc:
    assert len(repair)==121
    dist=sum((repair[a]/tau-(s[a//11]**2/B[a//11] if a%12==0 else Q(0)))**2*B[a//11]*B[a%11]/(s[a//11]*s[a%11]) for a in range(121))
    assert dist<Q(1,10**9),dist
  e=np.diag(np.array(s,float)).ravel()
  w=np.sqrt(B)
  gauge=w/np.sqrt(np.array(s,float))
  def openket(mask):
    K=W.astype(float)*2.**-61
    for leg in d:
      np.moveaxis(K,leg+1,-1)[:]*=(gauge if mask>>leg&1 else w)
    assert np.linalg.norm(K)<2.9
    return K
  def project(X,u,k):
    Y=np.moveaxis(X,k,0)
    if len(u)==121:u,Y=u[::12],Y[::12]
    Y-=np.einsum('i,...->i...',u,np.einsum('i,i...->...',u,Y))
  alpha=1-2.**-24
  K=openket(15).reshape(16,-1)
  @lru_cache(None)
  def legs(mask):return tuple(i for i in d if mask>>i&1)
  good=[i for i in nt if len(legs(i))>=2]
  @lru_cache(None)
  def block(z):
    r=[idx[j].astype(np.int32) for j in z]
    a,b=[sum(np.ix_(*[(x//11 if k else x%11)*11**(3-j) for j,x in enumerate(r)])) for k in (0,1)]
    X=np.zeros(a.shape)
    for i in range(0,len(X),6):
      u=slice(i,i+6)
      for row in K:X[u]+=row[a[u]]*row[b[u]]
    X*=alpha
    for j in d:
      if not z[j]:project(X,e[r[j]],j)
    return X
  T={}
  for mask in good[:-1]:
    L=legs(mask)
    X=np.moveaxis(openket(mask),[j+1 for j in L],range(5-len(L),5)).reshape(-1,11**len(L))
    Y=alpha*(X.T@X)
    Y=Y.reshape((11,)*2*len(L)).transpose([j+i for j in range(len(L)) for i in (0,len(L))]).reshape((121,)*len(L))
    for k in range(len(L)):project(Y,e,k)
    T[mask]=Y
  assert all(np.linalg.norm(t)<.7 for t in T.values())
  def norm(A):return float(np.linalg.norm(A))
  s_target=None
  seen_spin=set()
  s_max=[Q(0),Q(0)]
  s_rows=defaultdict(list)
  for tag,*row in rows:
    if tag=="PORT":s_rows[row[0]].append((row[1],row[2],row[7:]))
  s_sign=np.array([[.5-(p>>(3-a)&1) for p in nt] for a in d])
  s_sq={}
  @lru_cache(None)
  def s_local(mask,k,a):
    L=legs(mask)
    h=len(L)
    X=np.moveaxis(openket(mask),[j+1 for j in L],range(5-h,5)).reshape(16,-1,11**h)
    Y=alpha*(X.reshape(-1,11**h).T@(s_sign[a,:,None,None]*X).reshape(-1,11**h))
    Y=Y.reshape((11,)*(2*h)).transpose([j+i for j in range(h) for i in (0,h)]).reshape((121,)*h)
    for j in range(h):
      if L[j]!=k:project(Y,e,j)
    s_sq[mask,k,a]=norm(Y)**2
    if h==1:assert norm(Y)<1
    if h==3:Y-=np.moveaxis(T[mask^(1<<k)][...,None]*s_local(1<<k,k,a),-1,L.index(k))
    return Y
  @lru_cache(None)
  def s_full(k,a):
    if k:return s_full(k-1,(2,0,3,1)[a])
    z=s_local(1<<k,k,a)
    P=T[15^(1<<k)]
    G=(K@K.T)*s_sign[a,:,None]
    v=alpha**2*np.sum(G*G.T)
    for mask in range(1,15):
      if mask>>k&1:
        s_local(mask,k,a)
        v-=s_sq[mask,k,a]
    F=np.moveaxis(K.reshape(16,11,11,11,11),k+1,1).reshape(16,11,-1)
    Y=alpha*((s_sign[a,:,None,None]*F).reshape(176,-1).T@(z.reshape(11,11)@F).reshape(176,-1))
    Y=Y.reshape((11,)*6).transpose(0,3,1,4,2,5).reshape(P.shape)
    for j in range(3):project(Y,e,j)
    v+=norm(P)**2*norm(z)**2-2*np.sum(Y*P)
    assert 0<v<.49
    return sqrt(v+1e-7)
  def s_check(index,ms,inc=None,ext=None):
    nonlocal s_target
    for i,k,vals in s_rows[index]:
      for a in d:
        prices=vals[2*a:2*a+2]
        if a not in ((0,2),(0,1),(1,3),(2,3))[k]:
          assert prices==[31<<58]*2
          continue
        if inc is None:
          mask,=ms
          if mask==15:bounds=[s_full(k,a)]*2
          else:
            X=s_local(mask,k,a)
            bounds=list(i_dir(X,legs(mask),2e-10))
        else:
          s_target=i,k,a
          bounds=group(inc,ms,ext)
          s_target=None
        ratio=max(Q(x)*(1<<60)/p for x,p in zip(bounds,prices))
        assert min(prices)>0 and 0<ratio<=1,("spin",index,ms,i,k,a,float(ratio),bounds,prices)
        seen_spin.add((index,i,k,a))
        j=int(inc is not None)
        s_max[j]=max(s_max[j],ratio)
  def eig(G):
    u=float(np.linalg.eigvalsh(G)[-1])+1e-12
    assert len(G)<=121 and norm(G)<64 and 0<u<64
    L=np.linalg.cholesky(u*np.eye(len(G))-G)
    assert norm(L)<16 and norm(u*np.eye(len(G))-G-L@L.T)<1e-11
    return u+1e-10
  def big(X):
    n=len(X)
    assert X.shape==(3811,3811)
    f=norm(X)**2
    assert f<.36
    for k in (8,24):
      U=np.random.default_rng(0).normal(size=(n,k))
      for _ in range(3):U=np.linalg.qr(X.T@(X@U))[0]
      assert norm(U)<5 and norm(U.T@U-np.eye(k))<1e-11
      A=X@U
      G=A.T@A
      bound=eig(G)*1.001
      tail=f-norm(A)**2+1e-8
      if bound-tail<=1e-4:continue
      J=X.T@A-U@G
      if norm(J)>=.01:continue
      if eig(G+J.T@J/(bound-tail))<bound-1e-8:
        return sqrt(bound)+1e-7
    raise ArithmeticError(("large residual",f,tail,bound))
  sign=(1,1,-1,-1)
  def large(seq,join=None,ext=None):
    a,b,c,d1=seq
    Y=np.empty((3811,3811))
    x=0
    for i in ar:
      j=-i*sign[a]*sign[b]
      y=0
      for k in ar:
        l=-k*sign[c]*sign[d1]
        z=[None]*4
        for h,u in zip(seq,(i,j,k,l)):z[h]=u
        X=block(tuple(z)).transpose(seq)
        if join is not None:
          g=seq.index(join)
          h=idx[z[join]]
          h2=idx[-z[join]*sign[join^2]*sign[ext]]
          gate=T[(1<<(join^2))|(1<<ext)]
          if join^2>ext:gate=gate.T
          gate=gate[np.ix_(h,h2)]
          X=np.moveaxis(np.moveaxis(X,g,-1)@gate,-1,g)
        A=X.reshape(len(idx[i])**2,-1)
        Y[x:x+len(A),y:y+A.shape[1]]=A
        y+=A.shape[1]
      x+=len(A)
      assert y==3811
    assert x==3811
    return big(Y)
  raw_large=large
  lcache={}
  def large(seq,join=None,ext=None):
    key=None if join is None else ((seq[1]==3)^(join%2),(ext-join)%4)
    if key not in lcache:lcache[key]=raw_large(seq,join,ext)
    return lcache[key]
  def move(X,leg):return np.moveaxis(X,leg,0).reshape(X.shape[leg],-1)
  def small(X):
    if X.shape[0]>X.shape[1]:X=X.T
    return sqrt(eig(X@X.T)+2e-10)+1e-9
  def direct(L,R):
    _,a,b=L.shape
    _,c,f=R.shape
    if a*c>b*f:return direct(L.transpose(0,2,1),R.transpose(0,2,1))
    if a>c:return direct(R,L)
    assert a==1
    A=L.reshape(121,-1)
    C=A@A.T
    if c==1:
      B=R.reshape(121,-1)
      return sqrt(abs(np.sum(C*(B@B.T)))+2e-9)
    if f==1:
      B=R.reshape(121,-1)
      w,U=np.linalg.eigh(C)
      S=U*np.sqrt(np.maximum(w,0))
      assert norm(S)<1 and norm(C-S@S.T)<1e-10
      return sqrt(eig(S.T@(B@B.T)@S)+2e-9)
    assert c==121
    X=(C@R.reshape(121,-1)).reshape(R.shape)
    return sqrt(eig(move(X,1)@move(R,1).T)+2e-9)
  mult=np.array([0,1,1,1,2,2,2,3,3,3,4])
  _,labels=np.unique(np.sort(np.array(list(product(mult,repeat=2))),axis=1),axis=0,return_inverse=True)
  labels=labels.ravel()
  G=defaultdict(lambda:np.zeros((15,43,43)))
  bends=defaultdict(lambda:np.zeros((43,43)))
  def add(mask,j,l,T,h):
    Z=np.moveaxis(T,(legs(mask).index(j),legs(mask).index(l)),(0,1)).reshape(len(h),43,-1)
    np.add.at(G[mask,j,l],labels[h],Z@Z.transpose(0,2,1))
  for mask,X in T.items():
    if len(legs(mask))!=3:continue
    for j,l in product(legs(mask),repeat=2):
      if (j+l)%2:add(mask,j,l,np.take(X,idx[0],axis=legs(mask).index(l)),np.arange(121))
  for z in product(ar,repeat=4):
    if 0 not in z or sum(a*b for a,b in zip(z,sign)):continue
    X=block(z)
    block.cache_clear()
    for l in d:
      if z[l]:continue
      for j in ((l-1)%4,(l+1)%4):
        h=idx[z[j]]
        add(15,j,l,X,h)
        ext=l^2
        gate=T[(1<<(j^2))|(1<<ext)]
        if j^2>ext:gate=gate.T
        Y=np.moveaxis(X,j,-1)@gate[np.ix_(h,idx[-z[j]*sign[j^2]*sign[ext]])]
        Y=move(Y,l-(l>j))
        bends[j,l]+=Y@Y.T
  del X,Y
  assert len(G)==24 and len(bends)==8
  assert all(np.trace(z.sum(axis=0))<.9 for z in G.values())
  def metric(A,B):
    def calc(h,Z):
      t,U=np.linalg.eigh((h@Z.reshape(15,-1)).reshape(43,43))
      u=U[:,-1]
      return t[-1],h*(Z.reshape(15,-1)@np.outer(u,u).ravel())/t[-1]
    h=np.ones(15)
    best=1e6
    for _ in range(50):
      a,x=calc(h,A)
      b,y=calc(1/h,B)
      if a*b<best:
        best=a*b
        g=h.copy()
      h=np.clip(h*((y+1e-12)/(x+1e-12))**.20,.018,55.)
    assert np.all((g>.01)&(g<100))
    return prod(sqrt(eig((t@Z.reshape(15,-1)).reshape(43,43))+2e-7) for t,Z in ((g,A),(np.nextafter(1/g,np.inf),B)))
  cap={}
  def okmask(x,i):return bool(x>>i&1)
  for orient in [(0,1,2,3),(0,3,2,1)]:
    interior=orient[:2]
    def filt(M):return [i for i in M if i in interior]+[i for i in M if i not in interior]
    def show(t,m,j=None):
      p=legs(m)
      order=filt([i for i in p if i!=j])
      n=sum(i in interior for i in order)
      return t.transpose([p.index(i) for i in ([j] if j!=None else [])+order]).reshape(*([121] if j!=None else []),121**n,-1)
    singles={m:small(show(t,m)) for m,t in T.items()}
    singles[15]=large(orient)
    for key,u in singles.items():cap.setdefault(key,[]).append(u)
    for ax in range(2):
      for i,j in product(good,repeat=2):
        if not (okmask(i,ax+2) and okmask(j,ax)):continue
        u=singles[i]*singles[j]*1.0000001
        if i==15 and len(legs(j))==2 or j==15 and len(legs(i))==2:
          a=ax+2 if i==15 else ax
          k,=set(legs(j if i==15 else i))-{a^2}
          if (a in interior)==(k in interior):v=large(orient,a,k)
          else:
            b,=set(orient[:2] if a in interior else orient[2:])-{a}
            v=sqrt(eig(bends[a,b])+2e-9)
        else:
          a=ax+2
          b=a^2
          get=lambda v:next(x for x in orient if x!=v and (x in interior)==(v in interior))
          l,r=get(a),get(b)
          if min(len(legs(i)),len(legs(j)))>=3 and okmask(i,l) and okmask(j,r):
            assert (i,a,l) in G and (j,b,r) in G
            v=metric(G[i,a,l],G[j,b,r])
          elif i==15 or j==15:v=u
          else:v=direct(show(T[i],i,a),show(T[j],j,b))
        cap.setdefault((ax,i,j),[]).append(min(u,v))
    block.cache_clear()
  assert len(cap)==109 and all(len(v)==2 for v in cap.values())
  costs={m:Q(site[m]*1000,scale*1007) for m in good}
  worst=Q(0)
  for key,vals in cap.items():
    if type(key)==int:target=costs[key]
    else:
      ax,i,j=key
      target=costs[i]*costs[j]*Q((H,V)[ax][i][j],scale)**max(len(legs(i)),len(legs(j)))
    ratio=prod(map(Q,vals))/target**2
    assert 0<ratio<=Cwide**(2 if type(key)==int else 4),("ordinary site or pair",key,float(ratio))
    worst=max(worst,ratio)
  print("checked 11 sites and 98 pairs in both sweeps, maximum squared ratio",float(worst))
  raw=norm(K@K.T)**2*alpha**2
  assert raw-(norm(openket(0))**4*alpha**2+sum(norm(t)**2 for t in T.values()))<.769**2
  @lru_cache(None)
  def factors(seq,m=m):
    u,v,w,y=[sign[k-1] for k in seq]
    def partition(a,b):
      z=np.add.outer(a*m,b*m).ravel()
      return {q:np.flatnonzero(z==q) for q in ar}
    I=partition(u,v)
    O=partition(-w,-y)
    F=K.reshape(16,11,11,11,11).transpose([0,*seq]).reshape(16,121,121)
    pol={}
    for g in ar:
      phys=[i for i in nt if 2-i.bit_count()==g]
      for q in ar:
        if q-g in O:pol[q,g]=F[np.ix_(phys,I[q],O[q-g])]
    return I,O,pol
  r_v=np.array(r_u,float)*2.**-272*np.outer(gauge,gauge).ravel()
  assert r_v.shape==(4,121) and norm(r_v)<1
  assert max(cap[15])<.261
  r_o={(m,):cap[m] for m in good}
  r_y={}
  def r_response(ms,i,j,k,X,err,dirs):
    v=r_v[k^2]
    if X is None:
      F=np.moveaxis(K.reshape(16,11,11,11,11),k+1,1).reshape(16,11,1331)
      Y=alpha*(F.reshape(-1,1331).T@(v.reshape(11,11)@F).reshape(-1,1331))
      Y=Y.reshape((11,)*6).transpose(0,3,1,4,2,5).reshape(121,121,121)
      for h in range(3):project(Y,e,h)
      a=3e-11*norm(v)+1e-12
    else:
      Y=np.einsum('...i,i->...',np.moveaxis(X,j,-1),v)
      a=1.00001*(err*(norm(v)+1e-14)+norm(X)*1e-13)
    f=norm(Y)
    assert 1e-17<f<1
    out=[]
    for orient in ((0,1),(0,3)):
      b=[h in orient for h in dirs]
      u=f
      if 0<sum(b)<len(b):u*=small(move(Y,b.index(sum(b)==1))/f)
      out.append(u*1.000001+a)
    r_y[ms,i,k]=out
  for r_m in good:
    for r_j,r_k in enumerate(legs(r_m)):
      r_response((r_m,),0,r_j,r_k,T.get(r_m),2e-11,legs(r_m^(1<<r_k)))
  @lru_cache(None)
  def r_closed(t,ms):
    assert t in (4,6,7)
    edges=[2,3,0,1] if t==4 else [i^(t==7) for i in (2,2,3,0,0,1)]
    def r_half(i):
      A=None
      for h in range(len(ms)//2):
        j=(i+h)%len(ms)
        L=legs(ms[j])
        a,b=edges[j-1]^2,edges[j]
        X=np.moveaxis(T[ms[j]],(L.index(a),L.index(b)),(-2,-1))
        if A is None:
          A=X
          r=2e-11
        else:
          assert X.ndim==2
          r=1.00001*(.71*r+norm(A)*2.1e-11)
          A=A@X
      return A,r
    A,a=r_half(1)
    B,b=r_half(1+len(ms)//2)
    assert A.shape==B.shape
    u=abs(float(np.sum(A*B.swapaxes(-1,-2))))
    return [u+1.00001*(a*norm(B)+b*norm(A)+a*b+1e-9*norm(A)*norm(B))]*2
  _,iZ,_,_,ih,ib,imsg=single()
  iD=np.sqrt(np.array(globals()['D'],float))
  iu=iD*np.array(globals()['u'],float)/float(globals()['S'])
  iz=iD*np.array(iZ,float)
  im=iD*np.array(imsg,float)
  isp=np.array([[spin(a,q)*.5 for q in nt] for a in d])
  iI=np.eye(16)
  iH=float(globals()['g'])*(sum(iI[[globals()['swap'](q,a,b) for q in nt]] for a,b in ((0,1),(2,3),(0,2),(1,3)))*.5-iI)-float(ih)*iI
  iops=[[iI,iH]+[np.diag(isp[a]) for a in sorted(set(a for a,b,c in contact(j)))] for j in d]
  assert norm(iu)<.5 and max(norm(x) for z in iz for x in z)<.35 and max(map(abs,ib))<.5
  assert norm(iH)<5.1 and max(abs(iH).sum(axis=1))<3
  def i_field(m,X):
    Y=(iH@X.reshape(16,-1)).reshape(X.shape)
    for f in legs(15^m):
      A=iu[f^2]+isp.T@im[f]
      A=A.reshape(16,11,11)/np.sqrt(np.outer(np.array(s,float),np.array(s,float)))
      L=np.moveaxis(X,1+f,1)
      np.moveaxis(Y,1+f,1)[:]+=(A@L.reshape(16,11,-1)).reshape(L.shape)-float(ib[f])*L
    return Y
  def i_raw(m,O=None):
    X=openket(m)
    Y=i_field(m,X) if O is None else (O@X.reshape(16,-1)).reshape(X.shape)
    k=m.bit_count()
    def mat(A):return np.moveaxis(A,[j+1 for j in legs(m)],range(5-k,5)).reshape(-1,11**k)
    Z=alpha*(mat(X).T@mat(Y))
    return Z.reshape((11,)*2*k).transpose([j+i for j in range(k) for i in (0,k)]).reshape((121,)*k)
  @lru_cache(None)
  def i_site(m):
    X=i_raw(m)
    for k in range(X.ndim):project(X,e,k)
    return X
  def i_dir(X,L,r=2e-9):
    U=record(split(X,[sign[k] for k in L]),r,L)
    assert 1.000001e-15<U[1]<4
    yield from block_caps(*U)
  def i_col(m,j):
    k=legs(m).index(j)
    def col(X):return move(X,k).T
    O=col(T[m])
    L=m^(1<<j)
    p=T[L].reshape(-1,1) if L in T else np.zeros((121,1))
    C={-1:O,-2:col(i_site(m)),-3:p,-4:O@iu[j^2,:,None]}
    for a in set(a for a,b,c in contact(j)):
      C[a]=col(s_local(m,j,a))
    assert max(map(norm,C.values()))<1.2
    return C
  @lru_cache(None)
  def i_gram(m,j):
    if m<15:
      C=i_col(m,j)
      A=np.hstack(list(C.values()))
      G=A.T@A
      keys=list(C)
    else:
      ops=iops[j]
      X=np.moveaxis(openket(15),1+j,0).reshape(176,-1)
      F=(X@X.T).reshape(11,16,11,16).transpose(0,2,1,3).reshape(121,256)
      def block(P,R):
        A=F@np.kron(P,R)@F.T
        return A.reshape(11,11,11,11).transpose(0,2,1,3).reshape(121,121)*alpha**2
      G=np.block([[block(P,R) for R in ops] for P in ops])
      for n in range(1,15):
        if n>>j&1:
          parts=[move(i_raw(n,P),legs(n).index(j)).T for P in ops]
          assert max(map(norm,parts))<3
          A=np.hstack(parts)
          G+=(-1)**n.bit_count()*(A.T@A)
      keys=[-1,-2]+sorted(set(a for a,b,c in contact(j)))+[-3,-4]
      R=np.eye(484,486)
      R[:121,:121]-=np.outer(e,e)
      R[121:242,121:242]-=np.outer(e,e)
      for t,a in enumerate(keys[2:4]):R[:121,242+t*121:363+t*121]-=np.outer(e,iz[j,a])
      R[:121,-2]=e
      R[:121,-1]=iu[j^2]
      G=R.T@G@R
    u=0
    I={}
    for a in keys:
      v=u+(1 if a in (-3,-4) else 121)
      I[a]=slice(u,v)
      u=v
    Z={(a,b):G[I[a],I[b]] for a in I for b in I}
    assert max(map(norm,Z.values()))<1.2
    return Z
  def i_pair(ax,m,n):
    j=2+ax
    L=[k for k in legs(m) if k!=j]+[k for k in legs(n) if k!=ax]
    terms=[(-1,-1,-ib[j]),(-4,-3,-1),(-3,-4,-1)]+contact(j)
    if len(L)<=3:A,B=i_col(m,j),i_col(n,ax)
    else:A,B=i_gram(m,j),i_gram(n,ax)
    for k in range(2):
      if len(L)<=3:
        X=sum(float(c)*(A[a]@B[b].T) for a,b,c in terms)
        yield from i_dir(X.reshape((121,)*len(L)),L,5e-8)
      else:
        t=sum(float(c*f)*np.sum(A[a,x]*B[b,y]) for a,b,c in terms for x,y,f in terms)
        yield from [sqrt(t+(4.7e-6 if 15 in (m,n) else 9e-7))]*2
      terms.extend([(-2,-1,1),(-1,-2,1)])
  @lru_cache(None)
  def ip(m,n):return tuple(i_pair(0,m,n))
  def iturn(a,m,n):
    rot=lambda m:m//8+2*m%16
    if a:m,n=rot(n),rot(m)
    m,n=min((m,n),(rot(rot(n)),rot(rot(m))))
    v=ip(m,n)
    return [v[j^a] for j in d]
  tested_marks=[]
  def i_verify(key,vals):
    if key==15:
      v=sqrt(np.trace(i_gram(15,0)[-2,-2])+4e-6)
      assert v<1.2
      out=[v,v]
    elif type(key)==int:out=list(i_dir(i_site(key),legs(key)))
    elif len(key)==3:out=iturn(*key)
    elif key[1] in jj:out=jj[key[1]]
    else:return
    tested_marks.extend(out)
    assert len(out)==len(vals)-2
    for h,z in enumerate(out):
      assert type(vals[h+2])==int and Q(z)*(1<<60)<=vals[h+2],("internal derivative",key,h,z,vals[h+2]*2.**-60)
  jj={}
  skipped={tuple(v[:-4]) for tag,i,t,*v in rows if tag=='GROUP' and i in omit and t>4}
  assert len(skipped)==len(omit)
  from collections import OrderedDict
  memo=OrderedDict()
  memo_size=0

  def record(X,r,L):return X,sqrt(sum(float(np.vdot(t,t)) for t in X.values()))*1.000001,r,L
  def split(A,sg):
    return {k:A[np.ix_(*(idx[a*b] if n>1 else [0] for a,b,n in zip(sg,k,A.shape)))]
      for k in product(*(ar if n>1 else [0] for n in A.shape)) if sum(k)==0}
  @lru_cache(None)
  def leaf(m,j,z):
    L=legs(m)
    if z is None:Y,r=T[m],2e-11
    elif z==-1:Y,r=i_site(m),2e-9
    elif z==-3:Y,r=np.expand_dims(T.get(m^(1<<L[j]),np.zeros(121)),j),2e-11
    elif z==-4:Y,r=np.expand_dims(np.einsum('i,i...->...',iu[L[j]^2],np.moveaxis(T[m],j,0)),j),3e-11
    else:Y,r=s_local(m,L[j],z),2e-10
    return record(split(Y,[sign[a] for a in L]),r,L)[:3]
  def rotate(X,L,M):
    if L==M:return X
    p=[L.index(t) for t in M]
    return {tuple(k[i] for i in p):A.transpose(p) for k,A in X.items()}
  def plus(X,Y,c=1):
    for k,v in Y.items():
      if k not in X:X[k]=v.copy() if c==1 else v*c
      elif c==1:X[k]+=v
      else:X[k]+=c*v
  def join(X,L,Y,M,mid):
    if not mid:return {p+q:np.multiply.outer(A,B) for p,A in X.items() for q,B in Y.items()},L+M
    a=[q for q in L if q not in mid]
    b=[q for q in M if q not in mid]
    V=defaultdict(list)
    h=len(mid)
    for k,t in rotate(Y,M,mid+b).items():
      V[tuple(-j for j in k[:h])].append((k[h:],t))
    Z={}
    for k,t in rotate(X,L,a+mid).items():
      for l,u in V[k[-h:]]:
        v=k[:-h]+l
        R=np.tensordot(t,u,h)
        if v in Z:Z[v]+=R
        else:Z[v]=R
    return Z,a+b
  def block_caps(X,f,r,D):
    assert 1e-17<f<4
    f/=1.000001
    vals={}
    for ori in ((0,1),(0,3)):
      a=[j in ori for j in D]
      j=a.index(sum(a)==1) if 0<sum(a)<len(a) else None
      if j not in vals:
        v=f
        if j is not None:
          G={}
          for k,Y in X.items():
            P=move(Y,j)
            U=P@P.T
            if k[j] in G:G[k[j]]+=U
            else:G[k[j]]=U
          v*=sqrt(max(eig(B/(f*f)) for B in G.values())+2e-10)+1e-9
        vals[j]=v*1.000001+r
      yield vals[j]
  def close(X,t,z):
    return {k[:t]+k[t+1:]:np.einsum('i,i...->...',z,np.moveaxis(F,t,0)) for k,F in X.items() if not k[t]}
  rev=np.arange(121).reshape(11,11).T.ravel()
  flip=np.array([0,3,2,1,6,5,4,9,8,7,10])
  dualflip=(flip[:,None]+11*flip).ravel()
  phase=np.where(flip==np.arange(11),-1,1)
  phase[[0,10]]=1
  for t in nt:
    assert np.array_equal(W[15-t][np.ix_(flip,flip,flip,flip)],W[t]*(-1)**t.bit_count()*phase[:,None,None,None]*phase[:,None,None]*phase[:,None]*phase)
  phase=np.outer(phase,phase).ravel()
  @lru_cache(None)
  def axes(c,n):
    if n==1:return np.array([0]),np.array([0]),np.ones(1),np.array([0])
    t=idx[c]
    q=np.searchsorted(t,dualflip[t])
    return q,np.searchsorted(t,rev[idx[-c]]),phase[t],np.flatnonzero(t<=dualflip[t])
  def expand(X,sg,odd):
    for k,M in list(X.items()):
      P,Q,R=[axes(a*b,n) for a,b,n in zip(k,sg,(1 if not sg[0] else len(idx[k[0]]),*M.shape[1:]))]
      p=P[3]
      F=np.empty((len(P[0]),*M.shape[1:]))
      F[p]=M
      G=M[:,Q[0]][:,:,R[0]]
      G*=P[2][p,None,None]*(1-2*odd)
      G*=Q[2][None,:,None]
      G*=R[2]
      F[P[0][p]]=G
      X[k]=F
      if k[0]:
        X[tuple(-v for v in k)]=F[P[1]][:,Q[1]][:,:,R[1]]
  def triangle(X,Y,Z,sg,odd):
    W={}
    for (i,b,p),A in X.items():
      if p<0:continue
      j=-b
      h=axes(p*sg[0],A.shape[2])[3]
      U=A.transpose(2,0,1)[h]
      l,m,n=U.shape
      for k in ar:
        q,r=k-j,i-k
        B=Y.get((j,-k,q))
        C=Z.get((k,-i,r))
        if B is None or C is None:continue
        t,u,v=B.shape[1],B.shape[2],C.shape[2]
        D=(U@B.reshape(n,-1)).reshape(l,m*t,u)
        F=D.transpose(0,2,1)@C.transpose(1,0,2).reshape(m*t,v)
        if (p,q,r) in W:W[p,q,r]+=F
        else:W[p,q,r]=F
    if X[0,0,0].shape[2]==1:sg=[0,*sg[1:]]
    expand(W,sg,odd)
    return W
  @lru_cache(None)
  def layout(a,b,p):
    def parts(t):
      x=np.add.outer(t[0]*mag,t[1]*mag).ravel()
      return {q:np.flatnonzero(x==q) for q in ar}
    I=parts((a,b))
    U={q:np.add.outer(I[q]//11*11,I[q-p]//11)*121+np.add.outer(I[q]%11*11,I[q-p]%11) for q in ar if q-p in I}
    V={q:np.add.outer(idx[-a*q]*121,idx[-b*(-p-q)]) for q in ar if -p-q in ar}
    def perm(D,E):
      t=np.full(121**2,-1,int)
      t[np.concatenate([v.ravel() for v in D.values()])]=np.arange(sum(v.size for v in D.values()))
      p=t[np.concatenate([v.ravel() for v in E.values()])]
      assert np.array_equal(np.sort(p),np.arange(len(p)))
      return p
    return U,V,perm(U,V),perm(V,U)
  mag=np.array([0,1,0,-1,1,0,-1,1,0,-1,0])
  def restring(X,seq,op,sp):
    I,O,pol=factors(tuple(seq))
    a,b,c,d0=[sign[k-1] for k in seq]
    R={}
    for (q,g),Z in pol.items():
      phys=[j for j in nt if 2-j.bit_count()==g]
      R[q,g]=Z if op is iI else (op[np.ix_(phys,phys)]@Z.reshape(len(phys),-1)).reshape(Z.shape)
    W={}
    for p in range(3 if sp else 1):
      U,V,_,h=layout(a,b,p)
      D,E,t,_=layout(-c,-d0,p)
      j=axes(p*sp,len(idx[p]))[3] if sp else [0]
      P=np.concatenate([X[p,x,-p-x][j].reshape(len(j),-1) if (p,x,-p-x) in X else np.zeros((len(j),B.size)) for x,B in V.items()],axis=1)[:,h].copy()
      out={x:np.zeros((len(j),*Z.shape)) for x,Z in D.items()}
      start=0
      for q,F in U.items():
        H=P[:,start:start+F.size].reshape(len(j),*F.shape)
        start+=F.size
        for g in ar:
          if (q,g) in pol and (q-p,g) in R:
            out[q-g]+=sum(l.T@H@r for l,r in zip(pol[q,g],R[q-p,g]))
      P=np.concatenate([z.reshape(len(j),-1) for z in out.values()],axis=1)[:,t]*alpha
      start=0
      for q,F in E.items():
        W[p,q,-p-q]=P[:,start:start+F.size].reshape(len(j),*F.shape)
        start+=F.size
    return W

  def attach(X,L,M,mid,w,oldsg,odd):
    old=[u for u in L if u not in mid]
    new=[u for u in M if u not in mid]
    order=old+new
    q,z=w if isinstance(w,tuple) else (None,None)
    k=M.index(q) if q is not None else None
    X=rotate(X,L,old+mid)
    H={}
    for l,F in X.items():
      G=F.copy()
      for j,u in enumerate(mid,len(old)):
        if not l[j] and (u!=q or z==-4):
          if u==q:
            v=[1]*G.ndim
            v[j]=-1
            G=G*iu[k^2,idx[0]].reshape(v)
          project(G,e[idx[0]],j)
      H[l]=G
    def rem():
      U=H
      m=[j for j in mid if j!=q]
      if q in mid:U=close(U,(old+mid).index(q),np.ones(1) if z==-3 else iz[k,z,idx[0]])
      B=leaf(15^(1<<k),0,None)[0]
      Y,R=join(U,old+m,B,[u for u in M if u!=q],m)
      if q in new:
        t=order.index(q)
        v=[1]*len(order)
        v[t]=-1
        y=1 if z==-3 else iz[k,z,idx[0]].reshape(v)
        return {a[:t]+(0,)+a[t:]:np.expand_dims(X,t)*y for a,X in Y.items()}
      return Y
    if z==-3:return rem(),order
    isspin=z is not None and z>=0
    if isspin:assert s_full(k,z)<.75
    op=iH if w==-1 else np.diag(isp[z]) if isspin else iI
    seq=[M.index(t)+1 for t in mid+new]
    sp=0
    if len(mid)==1:
      assert not old
      F=K.reshape(16,11,11,11,11).transpose([0]+seq).reshape(16,11,1331)
      J=(op@F.reshape(16,-1)).reshape(F.shape)
      P=np.zeros(121)
      P[idx[0]]=H[0,]
      A=alpha*(F.reshape(176,-1).T@(P.reshape(11,11)@J).reshape(176,-1))
      Y=split(A.reshape((11,)*6).transpose(0,3,1,4,2,5).reshape(121,121,121),[sign[t-1] for t in seq[1:]])
    else:
      if old and H[0,0,0].shape[0]>1:sp=oldsg
      Y=restring(H if old else {(0,)+a:F[None] for a,F in H.items()},seq,op,sp)
      if not old:Y={a[1:]:F[0] for a,F in Y.items()}
    for a,F in Y.items():
      for j,u in enumerate(new,len(old)):
        if not a[j] and (u!=q or z==-4):project(F,e[idx[0]],j)
    if z==-4 and q in new:
      t=order.index(q)
      Y={a[:t]+(0,)+a[t:]:np.expand_dims(F,t) for a,F in close(Y,t,iu[k^2,idx[0]]).items()}
    if isspin:
      for a,F in rem().items():
        if not sp or a[0]>=0:Y[a]-=F[axes(a[0]*sp,len(F))[3]] if sp else F
    if sp:expand(Y,[sp]+[sign[M.index(u)] for u in new],odd)
    return Y,order
  def group(inc,ms,ext):
    n=len(ms)
    full=(1<<n)-1
    def parts(S):
      A=(S-1)&S
      while A:
        yield A,S^A
        A=(A-1)&S
    cuts={0:set()}
    plans={}
    for S in range(1,full+1):
      i=(S&-S).bit_length()-1
      Z=cuts[S]=cuts[S^(1<<i)].symmetric_difference(inc[i])
      if len(Z)>3:continue
      choices=[]
      if S==1<<i:choices.append((0,()))
      for A,B in parts(S):
        if A not in plans:continue
        a,b=cuts[A],cuts[B]
        overlap=len(a&b)
        if overlap:
          if len(b)==4 and B.bit_count()==1 and (overlap==2 or len(a)==1):
            choices.append((plans[A][0]+(200 if len(a)==3 else 8),(A,)))
          if B in plans:
            choices.append((plans[A][0]+plans[B][0]+121**max(0,len(Z)+overlap-3),(A,B)))
        if ext and len(a)==3 and len(Z)==3:
          for C,D in parts(B):
            if C not in plans or D not in plans:continue
            c,dd=cuts[C],cuts[D]
            if len(c)==len(dd)==3 and len(a&c)==len(a&dd)==len(c&dd)==1:
              choices.append((sum(plans[t][0] for t in (A,C,D))+1000,(A,C,D)))
      if choices:plans[S]=min(choices)
    def direction(S,wire):
      return next(legs(ms[j])[L.index(wire)] for j,L in enumerate(inc) if S>>j&1 and wire in L)

    @lru_cache(None)
    def dual(S,h=None):
      nonlocal memo_size
      if not plans[S][1]:
        i=S.bit_length()-1
        L=inc[i]
        j,z=(L.index(h[0]),h[1]) if type(h)==tuple else (0,h)
        return *leaf(ms[i],j,z),L
      if S==full:return calc(S,h)
      if ext:
        key=h,tuple((j,ms[j],tuple(inc[j])) for j in range(n) if S>>j&1)
        if key in memo:
          memo.move_to_end(key)
          return memo[key]
        item=calc(S,h)
        memo[key]=item
        memo_size+=sum(t.nbytes for t in item[0].values())
        while memo_size>320*2**20:memo_size-=sum(t.nbytes for t in memo.popitem(False)[1][0].values())
        return item
      U=[j for j in range(n) if S>>j&1]
      x,y,k=inc[U[0]][0]
      def shift(q):return q[0]-x,q[1]-y,q[2]
      key=(h if type(h)!=tuple else (shift(h[0]),h[1])),tuple((ms[j],tuple(map(shift,inc[j]))) for j in U)
      if key in memo:
        memo.move_to_end(key)
        P,f,r,L=memo[key]
        return P,f,r,[(u+x,v+y,a) for u,v,a in L]
      item=calc(S,h)
      P,f,r,L=item
      memo[key]=P,f,r,list(map(shift,L))
      memo_size+=sum(t.nbytes for t in item[0].values())+256
      while memo_size>384*2**20:memo_size-=sum(t.nbytes for t in memo.popitem(False)[1][0].values())+256
      return item
    def calc(S,h):
      branches=plans[S][1]
      if len(branches)==3:
        C=branches
        edges=[next(iter(cuts[C[i]]&cuts[C[(i+1)%3]])) for i in range(3)]
        ext0=[next(iter(cuts[z]-set(edges))) for z in C]
        tags=[[edges[i-1],edges[i],ext0[i]] for i in range(3)]
        sg=[sign[direction(z,t)] for z,t in zip(C,ext0)]
        def triple(H):
          X=[];N=[];R=[]
          for i,z in enumerate(C):
            Y,y,r,L=dual(z,H[i])
            X.append(rotate(Y,L,tags[i]))
            N.append(y)
            R.append(r)
          a,b,c=N
          x,y,z=R
          err=2.00001*(x*(b+y)*(c+z)+a*y*(c+z)+a*b*z+a*b*c*2e-11)
          if min(N)==0:return {},err
          odd=type(h)==tuple and h[1]>=0
          return triangle(*X,sg,odd),err
        Z=[None]*3
        if h!=-1:
          if h is not None:Z[ext0.index(h[0])]=h
          return record(*triple(Z),ext0)
        X,r=triple(Z)
        g=-sum(float(ib[direction(C[j],t)]) for j,t in enumerate(edges))
        for F in X.values():F*=g
        r*=abs(g)
        for j,t in enumerate(edges):
          H=Z.copy()
          H[j]=-1
          Y,y=triple(H)
          plus(X,Y)
          r+=y
          for v,w,c in [(-3,-4,-1),(-4,-3,-1)]+contact(direction(C[j],t)):
            H[j],H[(j+1)%3]=(t,v),(t,w)
            Y,y=triple(H)
            plus(X,Y,float(c))
            r+=abs(float(c))*y
        return record(X,r*1.00001+1e-16,ext0)
      A=branches[0]
      B=S^A
      mid=list(cuts[A]&cuts[B])
      def pair(v,w):
        X,x,a,L=dual(A,v)
        if len(branches)==1:
          i=B.bit_length()-1
          old=[u for u in L if u not in mid]
          assert ms[i]==15 and len(mid) in (1,2)
          sg=sign[direction(A,old[0])] if old else 0
          Y,T=attach(X,L,inc[i],mid,w,sg,type(h)==tuple and h[1]>=0)
          e,f=(3e-11,.77) if w is None else (2e-10,.77) if type(w)==tuple and w[1]>=0 else (1e-9,1.2)
          return Y,2.00001*(a*f+e*x),T
        Y,y,b,M=dual(B,w)
        Z,T=join(X,L,Y,M,mid)
        return Z,1.00001*(x*b+y*a+a*b+x*y*(1e-9 if len(mid)==3 else 2e-11)),T
      if h!=-1:
        if h is None or h[0] in cuts[A]:return record(*pair(h,None))
        return record(*pair(None,h))
      X,r,L=pair(-1,None)
      def add(v,w,c=1):
        nonlocal r
        Y,e,M=pair(v,w)
        assert M==L
        plus(X,Y,float(c))
        r+=abs(float(c))*e
      add(None,-1)
      add(None,None,-sum(ib[direction(A,q)] for q in mid))
      for q in mid:
        for a,b,c in [(-3,-4,-1),(-4,-3,-1)]+contact(direction(A,q)):
          add((q,a),(q,b),c)
      return record(X,1.00001*r+1e-16,L)
    def grid():
      def pick():
        if n==9:
          assert ms==[12,13,9,14,15,11,6,7,3]
          H=[3,36,384,72]
          return 4,H,[next(iter(cuts[z]&cuts[16])) for z in H]
        for c,m in enumerate(ms):
          if m!=15:continue
          C=1<<c
          for i,a in enumerate(ms):
            A=1<<i
            if a.bit_count()!=3 or not cuts[A]&cuts[C]:continue
            for j,b in enumerate(ms[:i]):
              B=1<<j
              if b.bit_count()!=3 or not cuts[B]&cuts[C]:continue
              for X,Y in parts(full^C^A^B):
                H=[X,A,Y,B]
                if any(u not in plans or len(cuts[u])!=3 for u in H):continue
                if all(len(cuts[u]&cuts[C])==len(cuts[u]&cuts[H[k-1]])==1 for k,u in enumerate(H)):
                  Z=[next(iter(cuts[u]&cuts[C])) for u in H]
                  if (inc[c].index(Z[0])^inc[c].index(Z[1]))!=2 and (inc[c].index(Z[0])^inc[c].index(Z[3]))!=2:return c,H,Z
        raise ArithmeticError(('geometry',ms))
      c,H,Z=pick()
      E=[next(iter(cuts[u]&cuts[H[k-1]])) for k,u in enumerate(H)]
      assert len(set(E+Z))==8
      seq=[1+inc[c].index(Z[j]) for j in (0,3,1,2)]
      a,b,c1,d1=[sign[j-1] for j in seq]
      I,O,pol=factors(tuple(seq))
      @lru_cache(None)
      def side(j,t):
        X,x,r,L=dual(H[j],t)
        i=j%2
        X=rotate(X,L,[E[(j+i)%4],Z[j],E[(j+1-i)%4]])
        return X,x,r
      @lru_cache(None)
      def half0(j,t,u):
        X,x,r=side(j,t)
        Y,y,h=side(j+1,u)
        assert x+y+r+h<100
        A,B={},{}
        def mirror(C,i):
          u=sign[direction(H[i],E[(i+i%2)%4])]
          v=sign[direction(H[i],Z[i])]
          return {(-a,-b):X[axes(a*u,len(X))[1]][:,axes(b*v,X.shape[1])[1]] for (a,b),X in C.items()}
        w0=w1=w2=rt=mass=extra=0
        for q in range(3):
          mu=1+int(bool(q))
          L={k:v for k,v in X.items() if k[-1]==q}
          M={k:v for k,v in Y.items() if k[-1]==-q}
          if not L or not M:continue
          def mat0(V):return np.concatenate([v.reshape(-1,v.shape[2]) for v in V.values()])
          P,R=mat0(L),mat0(M)
          G=P.T@P
          D=R.T@R
          def n2(G,D):
            return max(0,float(np.sum(G*D)))+1e-10*np.trace(G)*np.trace(D)+1e-180
          w0+=mu*n2(G,D)
          if not ranks[q]:
            w1+=mu*n2(G,D)
            continue
          g,V=np.linalg.eigh(G)
          f=np.sqrt(np.maximum(g,1e-40))
          Z0=V*f
          h1,V1=np.linalg.eigh(Z0.T@D@Z0)
          rank=min(len(g),ranks[abs(q)])
          assert rank>=1
          V1=V1[:,-rank:]
          J=g>1e-16*g[-1]
          W=(V[:,J]/f[J])@V1[J]
          T=Z0@V1
          bal=np.sqrt(np.maximum(np.linalg.norm(T,axis=0),1e-24)/np.maximum(np.linalg.norm(W,axis=0),1e-24))
          W*=bal
          T/=bal
          assert norm(T)+norm(W)<1e6
          U=P@W
          V=R@T
          assert all(norm(t0)<2**30 for t0 in (P,R,U,V,W,T))
          def save(P,L):
            out={}
            p=0
            for (a,b,r),v in L.items():
              m,n,h=v.shape
              out[a,b]=P[p:p+m*n].reshape(m,n,rank)
              p+=m*n
            return out
          A[q]=save(U,L)
          B[q]=save(V,M)
          if q:
            B[-q]=mirror(B[q],j+1)
            if j:A[-q]=mirror(A[q],j)
          else:
            phase=np.where(np.sum(W*W[axes(0,len(W))[1]],axis=0)<0,-1.,1.)
            for C,i in ((A[0],j),(B[0],j+1)):
              W0=mirror(C,i)
              for k in C:C[k]=.5*(C[k]+W0[k]*phase)
              assert all(np.array_equal(C[k],X*phase) for k,X in mirror(C,i).items())
            U=mat0(A[0])
            V0=mat0(B[0])
            extra=norm(U)*norm(V-V0)
            V=V0
          dif=P-U@T.T
          rt+=mu*norm(U)*norm(T)*norm(R)
          mass+=mu*norm(U)*norm(V)
          w1+=mu*n2(dif.T@dif,D)
          w2+=mu*n2(U.T@U,V.T@V)
        e0=2*(x*h+r*y+r*h)+1e-100
        return A,B,1.00001*(sqrt(w0)+e0),1.00001*(sqrt(w1)+e0+extra+2e-11*(rt+x*y)),1.00001*sqrt(w2),mass
      def spokes(A,B,Q,legs0):
        out={}
        for (x,y),U in A.items():
          for (w,z),V in B.items():
            if x+w:continue
            X=U.reshape(len(U),-1).T@V.reshape(len(V),-1)
            F=X.reshape(*U.shape[1:],*V.shape[1:]).transpose(1,3,0,2).reshape(-1,U.shape[1],V.shape[1])
            if (y,z) not in out:out[y,z]=F
            else:out[y,z]+=F
        for (y,z),F in out.items():
          for t,r in enumerate((y,z)):
            if r:continue
            ax=legs0[t]
            if Q is None or Q[0]!=ax:
              project(F,e[idx[0]],t+1)
            else:
              k=inc[c].index(Z[ax])
              j=Q[1]
              if j<0:
                coef=(e if j==-3 else iu[k^2])[idx[0]]
                F=F*coef.reshape((1,-1,1) if t==0 else (1,1,-1))
                if j==-4:project(F,e[idx[0]],t+1)
            out[y,z]=F
        return out
      @lru_cache(None)
      def opr(q,g,op):
        t=pol[q,g]
        a=[j for j in nt if 2-j.bit_count()==g]
        h=np.frombuffer(op).reshape(16,16)[np.ix_(a,a)]
        return (h@t.reshape(len(t),-1)).reshape(t.shape)
      def apply0(F,G,p,op):
        U,V,_,h=layout(a,b,p)
        D,T0,_,l=layout(-c1,-d1,p)
        def join0(F0,V,h,p,sg):
          cnt=len(next(iter(F0.values())))
          X=np.concatenate([F0[q*sg,(-p-q)*sg].reshape(cnt,-1) if (q*sg,(-p-q)*sg) in F0 else np.zeros((cnt,w.size)) for q,w in V.items()],axis=1)[:,h]
          y={}
          p=0
          for q,w in (U if sg==1 else D).items():
            y[q]=X[:,p:p+w.size].reshape(cnt,*w.shape)
            p+=w.size
          return y
        P=join0(F,V,h,p,1)
        R=join0(G,T0,l,p,-1)
        val=0.
        for q,X in P.items():
          for g in ar:
            if (q,g) not in pol or (q-p,g) not in pol:continue
            f=pol[q,g]
            t=pol[q-p,g] if op is iI else opr(q-p,g,op.tobytes())
            y=sum(u.T@X@v for u,v in zip(f,t))
            val+=float(np.vdot(y,R[q-g]))
        return alpha*val
      def calc0(h):
        L,R,x,u,h0,m0=half0(0,h[0],h[1])
        N,M,y,v,h1,m1=half0(2,h[2],h[3])
        e0=h[4]
        J=e0 if type(e0)==tuple else None
        spin1=bool(J and J[1]>=0)
        op=iH if e0==-1 else np.diag(isp[J[1]]) if spin1 else iI
        val=0.
        for q in L:
          for r in M:
            if not q and r<0:continue
            mul=1+int(bool(q or r))
            F=spokes(L[q],M[r],J,(0,3))
            G=spokes(R[q],N[r],J,(1,2))
            if not F or not G:continue
            val+=mul*apply0(F,G,q-r,op)
            if spin1:
              ax,z=J
              k=inc[c].index(Z[ax])
              U=F if ax in (0,3) else G
              j=0 if ax in (0,1) else 1
              for l,X in U.items():
                if l[j]:X.fill(0)
                else:
                  B=np.moveaxis(X,1+j,-1)
                  B[...] = (B@iz[k,z,idx[0]])[...,None]*e[idx[0]]
              val-=mul*apply0(F,G,q-r,iI)
        f=1.2 if e0 is not None else .261
        err=1.00001*f*min(u*y+h0*v,v*x+h1*u)+2e-8*m0*m1+1e-17
        return val,err
      s0=[None]*5
      w,u=calc0(s0)
      d0=r0=0.
      for j in range(1 if n==9 else 4):
        h=s0.copy()
        h[j]=-1
        y,r=calc0(h)
        d0+=y
        r0+=r
        for l,q in [((j-1)%4,E[j]),(4,Z[j])]:
          k=direction(H[j],q)
          d0-=float(ib[k])*w
          r0+=abs(float(ib[k]))*u
          for x,y,t in [(-3,-4,-1),(-4,-3,-1)]+contact(k):
            h=s0.copy()
            h[j]=(q,x)
            h[l]=(j if l==4 else q,y)
            z,r=calc0(h)
            d0+=float(t)*z
            r0+=abs(float(t))*r
      h=s0.copy()
      h[4]=-1
      y,r=calc0(h)
      a=4 if n==9 else 1
      d0=a*d0+y
      r0=a*r0+r
      half0.cache_clear()
      side.cache_clear()
      dual.cache_clear()
      return w,u,d0,1.00001*r0+1e-16
    if type(ext)==tuple:
      ps=ext[1]
      assert set(ps)==cuts[full] and len(ps)==2
      def get(h):
        A,f,r,L=dual(full,h)
        return rotate(A,L,ps),f,r
      U,f,r=get(None)
      G,g,h=get(-1)
      G={k:X.copy() for k,X in G.items()}
      ss=[]
      for t,q in enumerate(ps):
        k=direction(full,q)
        P,p,e0=get((q,-3))
        if (0,0) in P:
          G[0,0]-=P[0,0]*iu[k,idx[0]].reshape((-1,1) if t==0 else (1,-1))
          h+=e0*.5+1e-12*p
        ss.append({v:get((q,v)) for v,b,c in contact(k)})
      dual.cache_clear()
      return U,f,r,G,sqrt(sum(norm(t)**2 for t in G.values()))*1.0001,h*1.0001+1e-16,ss
    if ext==-1:
      q,=cuts[full]
      j=direction(full,q)
      def val(h):
        A,f,r,L=dual(full,h)
        X=A[0,]
        return X,f,r
      U,D=[val(k) for k in [None,-1]]
      P,p,r=val((q,-3))
      S={a:val((q,a)) for a,b,c in contact(j)}
      H=combine([(D,rec1(1),1),(rec1(iu[j,idx[0]],1e-13),rec1(float(P.item()),r),-1)])
      dual.cache_clear()
      return U,H,S
    if not ext:
      if full not in plans:return grid()
      X,f,r,L=dual(full)
      Y,g,w,M=dual(full,-1)
      assert not L and not M and X.keys()==Y.keys()=={()}
      dual.cache_clear()
      return float(X[()]),r,float(Y[()]),w
    def result(h):
      X,f,r,L=dual(full,h)
      assert set(L)==cuts[full] and len(L)==len(ext)
      D=[direction(full,q) for q in L]
      ans=list(block_caps(X,f,r,D))
      if h is None:
        m=tuple(ms)
        assert m not in r_o
        r_o[m]=ans
        for j,(q,k) in enumerate(zip(L,D)):
          i=next(i for i,U in enumerate(inc) if q in U)
          v=r_v[k^2]
          Y=close(X,j,v[idx[0]])
          a=1.00001*(r*(norm(v)+1e-14)+f*1e-13)
          r_y[m,i,k]=list(block_caps(*record(Y,a,D[:j]+D[j+1:])))
      dual.cache_clear()
      return ans
    if s_target is not None:
      i,k,a=s_target
      return result((inc[i][legs(ms[i]).index(k)],a))
    if tuple(ms) not in skipped:jj[tuple(ms)]=result(-1)
    return result(None)
  assert np.array_equal(globals()["rotate"](W),W)
  raw_group=group
  c4shape={}
  spins={}
  T4=(1,3,0,2)
  for k in d:assert sorted((T4[a],T4[b],z) for a,b,z in contact(k))==sorted(contact((k+1)%4))
  assert not skipped
  def orient4(v,r):return v[::-1] if r%2 else v
  def group(inc,ms,ext):
    if not ext or ext==-1 or type(ext)==tuple:return raw_group(inc,ms,ext)
    m=tuple(ms)
    pts=[]
    for L,h in zip(inc,m):
      p,k=L[0]
      if legs(h)[0]<2:p=neighbor(p,k)
      assert L==[(p,k) if k>=2 else (neighbor(p,k),k^2) for k in legs(h)]
      pts.append((*p,h))
    assert len(set(z[:2] for z in pts))==len(m)==len(inc)
    if s_target is not None:i,k,a=s_target
    ways=[]
    for r in d:
      x=min(u for u,v,h in pts)
      y=min(v for u,v,h in pts)
      t=[(u-x,v-y,h) for u,v,h in pts]
      key=tuple(sorted(t))
      if s_target is not None:
        key=(key,t[i],k,a)
        k,a=(k+1)%4,T4[a]
      ways.append((key,r,t))
      pts=[(-v,u,h*2%16+h//8) for u,v,h in pts]
    key,r,t=min(ways)
    if s_target is not None:
      if key not in spins:spins[key]=orient4(raw_group(inc,ms,ext),r)
      return orient4(spins[key],r)
    if key not in c4shape:
      raw_group(inc,ms,ext)
      Y={(t[i],(k+r)%4):orient4(r_y[m,i,k],r) for i,h in enumerate(m) for k in legs(h) if (m,i,k) in r_y}
      assert len(Y)==len(ext)
      c4shape[key]=orient4(r_o[m],r),orient4(jj[m],r),Y
    else:
      assert m not in r_o
      O,J,Y=c4shape[key]
      r_o[m]=orient4(O,r)
      jj[m]=orient4(J,r)
      for (p,k),v in Y.items():r_y[m,t.index(p),(k-r)%4]=orient4(v,r)
    return r_o[m]
  def bond(m,n,k):
    return Q((H,V)[k%2][m][n],scale)
  def neighbor(v,k):
    return v[0]+(-1,0,1,0)[k],v[1]+(0,-1,0,1)[k]
  def high():
    for w in range(2,5):
      for n,M in fin_graphs(w,11):
        for tr in range(1+(w!=M.shape[1])):
          for A in M:
            if tr:A=((A.T&5)<<1)|((A.T&10)>>1)
            ms=list(map(int,A[A!=0]))
            inc=[[(x,y,k) if k>1 else (*neighbor((x,y),k),k^2) for k in legs(m)] for (y,x),m in zip(zip(*map(lambda r:map(int,r),np.nonzero(A))),ms)]
            yield n,sum(map(int.bit_count,ms))//2-n+1,sorted({z for L in inc for z in L}),ms,inc
  # Rank-two graph classification by maximal paths. Every input is a grid drawing.
  def forms(A):
    F=A.ravel()
    h,w=A.shape
    jumps=(-1,-w,1,w)
    special=list(map(int,np.flatnonzero((F==15)|(F==7)|(F==11)|(F==13)|(F==14))))
    z=special[0]
    def arms(x):
      for j in legs(int(F[x])):
        W=[]
        y=x
        while True:
          y+=jumps[j]
          W.append(j)
          if y in special:break
          j=(int(F[y])^(1<<(j^2))).bit_length()-1
        yield y,tuple(W)
    arms0=list(arms(z))
    if len(special)==1:
      (a,b)=sorted((p for y,p in arms0 if p[0]<(p[-1]^2)),key=lambda k:(len(k),k))
      return (1,a,(),b[0],b[-1]^2),b
    assert len(special)==2
    if all(y!=z for y,p in arms0):
      a,b,c=sorted((p for y,p in arms0),key=lambda k:(len(k),k))
      return (0,a,b,c[0],c[-1]^2),c
    a,=[p for y,p in arms0 if y==z and p[0]<(p[-1]^2)]
    (r,b),=[(y,p) for y,p in arms0 if y!=z]
    c,=[p for y,p in arms(r) if y==r and p[0]<(p[-1]^2)]
    if len(a)>len(c):a,b,c=c,tuple(i^2 for i in b[::-1]),a
    return (2,a,b,c[0],c[-1]^2),c
  def getcore(key):
    t,a,b,j,k=key
    z=(0,0)
    X=defaultdict(int)
    for W in [a,b]:
      h=z
      for i in W:
        X[h]|=1<<i
        h=neighbor(h,i)
        X[h]|=1<<(i^2)
    if t==2:z=h
    ports=[]
    for v,u in [(z,j),(h,k)]:
      assert not X[v]>>u&1
      X[v]|=1<<u
      ports.append((v,u) if u>1 else (neighbor(v,u),u^2))
    Z=sorted(X)
    inc=[[(v,u) if u>1 else (neighbor(v,u),u^2) for u in legs(X[v])] for v in Z]
    return group(inc,[X[v] for v in Z],(None,ports))
  def family(key):
    t,a,b,j,k=key
    return (t,len(a)+len(b) if t==0 else len(a),len(b) if t==2 else 0)
  @lru_cache(None)
  def transfers(q):
    m0=len(idx[q])
    X,J=np.zeros((2,4,4,m0,m0))
    L,R=np.zeros((2,4,4,4,m0,m0))
    for a,j in product(d,repeat=2):
      i=a^2
      if i==j:continue
      m=(1<<i)+(1<<j)
      def read(v,w):
        return rotate(leaf(m,legs(m).index(v),w)[0],list(legs(m)),[i,j])[-q,q]
      X[a,j]=read(i,None)
      J[a,j]=read(i,-1)-float(ib[a])*X[a,j]
      for z,_,_ in contact(i):L[a,j,z]=read(i,z)
      for z,_,_ in contact(j):R[a,j,z]=read(j,z)
    Z=np.zeros((4,4,4,m0,m0))
    for a,j,k in product(d,repeat=3):
      Z[a,j,k]=sum(float(v)*(R[a,j,r]@L[j,k,l]) for r,l,v in contact(j))
    f=lambda A:float(np.linalg.norm(A,axis=(-2,-1)).max())
    assert f(Z)<.15
    assert f(X)<.35 and f(J)<1 and max(f(L),f(R))<.31
    return X,J,L,R,Z
  def getprices(core,paths,n,weights):
    U,f,r,G,g,h,SS=core
    j,k=paths[0][0],paths[0][-1]^2
    v=len(paths[0])-1
    assert v>=1 and all(len(a)==v+1 and a[0]==j and a[-1]==k^2 for a in paths)
    W,D=np.zeros((2,len(paths)))
    for q,mul in enumerate((1,2,2)):
      X,J,L,R,Z=transfers(q)
      u,g0=U[q,-q],G[q,-q]
      left,right=[{t:spec[0][q,-q] for t,spec in s0.items()} for s0 in SS]
      def dot0(A,B):return np.einsum('...ij,...ij->...',A,B)
      for i in range(0,len(paths),200):
        sl=slice(i,i+200)
        a=np.array(paths[sl]).T
        x=X[j,a[1]]
        y=J[j,a[1]]
        l=r0=None
        for t in range(1,v):
          T0=X[a[t],a[t+1]]
          H=Z[a[t-1],a[t],a[t+1]]
          y=y@T0+x@J[a[t],a[t+1]]+(H if t==1 else r0@H)
          r0,x=x,x@T0
          l=T0 if t==1 else l@T0
        w=dot0(x,u)
        z=dot0(x,g0)+dot0(y,u)-float(ib[k])*w
        for b,c,o in contact(j):
          A=L[j,a[1],c]
          z+=float(o)*dot0(A if v==1 else A@l,left[b])
        for b,c,o in contact(k):
          A=R[a[-2],k^2,c]
          z+=float(o)*dot0(A if v==1 else r0@A,right[b])
        W[sl]+=mul*w
        D[sl]+=mul*z
    t=.35
    ef=v*3e-11*t**(v-1)
    eg=v*4e-9*t**(v-1)+(v-1)*(v*3e-11+5e-9)*t**(v-2)+(v-1)*max(0,v-2)*3e-11*8*t**(v-3)
    es=3e-10*t**(v-1)+(v-1)*3e-11*t**(v-2)
    a=(r+2e-11*f)*t**v+ef*f
    b=(h+2e-11*g)*t**v+g*ef+(r+2e-11*f)*(v*t**(v-1)+(v-1)*8*t**(v-2))+eg*f+.5*a
    for S0 in SS:
      b+=8*max((err+2e-11*u0)*t**(v-1)+u0*es for _,u0,err in S0.values())
    a,b=[z*5.3+1e-20 for z in (a,b)]


    # Sum nonnegative enclosures. Round out before applying signed weights.
    def amt(x):return Q(float(np.maximum(0,x)@weights))
    p=Q('1.0000001')
    return [amt(W+a)*p,amt(-W+a)*p,amt(D+b)*p,amt(-D-b)/p,amt(np.abs(D)+b)*p]
  def canonical(A):
    (t,a,b,j,k),c=forms(A)
    def flip(r):return tuple(i^2 for i in r[::-1])
    def rot(r,w):return tuple((i-w)%4 for i in r)
    if t:
      if len(a)>len(c):a,b,c=c,flip(b),a
      h=flip(a)
      if rot(h,h[0])<rot(a,a[0]):a=h
    x,y,z=[rot(r,a[0]) for r in (a,b,c)]
    if t:z=min(z,flip(z))
    return (t,x,y,z[0],z[-1]^2),z
  def price_two():
    B=defaultdict(list)
    fee=defaultdict(int)
    owed=defaultdict(int)
    tab=fin_prepare(fin_data())
    u=Q(1000,999)
    r=Q(10000,10021)
    for lim in (11,17):
      for w in range(2,(lim-2)//2+1):
        for n,M in fin_graphs(w,lim,True):
          if n<max(9,sum(M.shape[1:])+2):continue
          R,rw=orbits(M)
          f=((R[:,:-1,:-1]&12)==12)&((R[:,:-1,1:]&9)==9)&((R[:,1:,:-1]&6)==6)&((R[:,1:,1:]&3)==3)
          keep=f.sum((1,2))<2
          R,rw=R[keep],rw[keep]
          if not len(R):continue
          x,y=fin_price(R,0,tab)
          assert min(x.min(),y.min())>0 and len(x)==len(y)==len(R)
          for V0,g0,h0,t0 in zip(R,x,y,rw):
            key,arm=canonical(V0)
            if key[0]==2 and len(arm)==len(key[1])==4:continue
            m0=int(t0)
            B[key].append((arm,m0))
            fee[key]+=m0*int(h0)*1000**n*999**(17-n)
            owed[key]+=m0*int(g0)*n*1000**(n-1)*999**(18-n)
    assert sum(x for row in B.values() for _,x in row)==207350
    note('rotation keys',len(B),sum(map(len,B.values())))
    P=N=H=E=cnt=0
    for key in sorted(B,key=lambda key:-fee[key])[:1100]:
      tag,l,k=family(key)
      if l+k>9 or k>4:continue
      A=getcore(key)
      paths=defaultdict(list)
      for arm,m0 in B[key]:paths[len(arm)].append((arm,m0))
      for m0,arms in paths.items():
        n=l+m0-1+k
        assert 9<=n<=17
        arms,weights=zip(*arms)
        a,b,c,e,z=getprices(A,arms,n,weights)
        P+=a*n*u**(n-1)
        N+=b*n*u**(n-1)
        H+=c-e*r**n
        E+=z*u**n
        cnt+=sum(weights)
      del fee[key],owed[key]
    x,y=[Q(sum(t.values()),2**66*999**17) for t in (owed,fee)]
    v=[P+x,N+x,H+y,E+y]
    note('finite rank two',cnt,*[float(z*10**6) for z in v])
    assert all(z*10**6<=Q(k) for z,k in zip(v,('4.71','10.16','2.87','4.82')))
  price_two()
  def cases():
    for w in range(2,4):
      for n,M in fin_graphs(w,8):
        for tr in range(1+(w!=M.shape[1])):
          for A in M:
            if tr:A=((A.T&5)<<1)|((A.T&10)>>1)
            ms=list(map(int,A[A!=0]))
            inc=[[(x,y,k) if k>1 else (*neighbor((x,y),k),k^2) for k in legs(m)] for (y,x),m in zip(zip(*map(lambda r:map(int,r),np.nonzero(A))),ms)]
            yield n,ms,inc
  pos=neg=der=ab=cnt=0
  b=Q(1000,999)
  c=Q(10000,10021)
  for n,ms,inc in cases():
    x,r,t,h=map(Q,group(inc,ms,[]))
    cnt+=1
    pos+=max(x+r,0)*n*b**(n-1)
    neg+=max(-x+r,0)*n*b**(n-1)
    der+=max(t+h,(t+h)*c**n)
    ab+=(abs(t)+h)*b**n
  assert cnt==24 and ab<Q('.00008')
  def rec1(X,r=0):return np.asarray(X),norm(X)*1.000001,r
  def combine(rows):
    Z=r0=0
    for (X,x,a),(Y,y,b),v in rows:
      Z+=float(v)*np.dot(X,Y)
      r0+=abs(float(v))*(x*b+y*a+a*b+x*y*2e-12)
    return rec1(Z,1.00001*r0+1e-19)
  C=np.eye(121)[idx[0]]
  spin0=np.array([C[:,11*a+b] for a,b in product((0,10),repeat=2)]+[sum(C[:,11*(a+i)+b+i] for i in range(3))/sqrt(3) for a,b in product((1,4,7),repeat=2)])
  def cap1(P):
    X,x,r=P
    return Q(1.00001*norm(spin0@X)+x*1e-11)+Q(r)+Q(1,10**18)
  @lru_cache(None)
  def direction2(j,k):
    m=(1<<j)+(1<<k)
    def orient(X,y):
      Y=X if j<k else X.T
      return rec1(Y[np.ix_(idx[0],idx[0])],y)
    def S(t):return {a:orient(s_local(m,t,a),2e-10) for a,b,c in contact(t)}
    return orient(T[m],2e-11),orient(i_site(m),2e-9),S(j),S(k)
  def new(J):
    return J
  ends=defaultdict(list)
  for j in d:
    for a in ((j+1)%4,(j-1)%4):
      p0=(0,0)
      p1=neighbor(p0,a)
      p2=neighbor(p1,j^2)
      p3=neighbor(p0,j^2)
      box=[p0,p1,p2,p3]
      ms=[sum(1<<k for k in d if neighbor(p,k) in box or (not i and k==j)) for i,p in enumerate(box)]
      inc=[[(p,k) if k>=2 else (neighbor(p,k),k^2) for k in legs(m)] for p,m in zip(box,ms)]
      U,H0,S0=group(inc,ms,-1)
      ends[j].append((set(box),new(U),new(H0),{a:new(v) for a,v in S0.items()}))
  vals=[[0]*5 for _ in range(7)]
  us,vs,fs=0,0,0
  def grow(k,j,pos,seen,U,H0,S0):
    nonlocal fs
    if pos in seen:return
    for V0,X,G,L0 in ends[j^2]:
      if any((pos[0]+x,pos[1]+y) in seen for x,y in V0):continue
      w,_,r=combine([(U,X,1)])
      t,_,z=combine([(U,G,1),(H0,X,1),(U,X,-ib[j])]+[(S0[a],L0[b],c) for a,b,c in contact(j)])
      x=vals[k]
      x[0]+=1
      w,t,r,z=map(Q,(float(w),float(t),r,z))
      x[1]+=abs(w)+r
      x[2]+=abs(t)+z
      x[3]+=max(t+z,0)
      x[4]+=min(t+z,0)

    if k==6:return
    for l in d:
      if l==j^2:continue
      X,G,L0,R0=direction2(j^2,l)
      F=combine([(U,X,-ib[j])]+[(S0[a],L0[b],c) for a,b,c in contact(j)])
      if k==1:fs=max(fs,cap1(F))
      A=combine([(U,X,1)])
      H1=combine([(H0,X,1),(U,G,1),(F,rec1(1),1)])
      S1={a:combine([(U,R0[a],1)]) for a in R0}
      grow(k+1,l,neighbor(pos,l),seen|{pos},A,H1,S1)
  for j in d:
    for V0,U,H0,S0 in ends[j]:
      us=max(us,cap1(U))
      vs=max(vs,cap1(H0))
      grow(1,j,neighbor((0,0),j),V0,U,H0,S0)

  assert [x[0]//2 for x in vals[1:6]]==[8,20,60,156,440]
  assert us<Q('.000662') and vs<Q('.000403') and fs<Q('.000078')
  for k in [6]:
    m=Q('.1')
    z=3*b*m
    r=z**k/(1-z)
    h=r*(k+z/(1-z))
    o=8*b**7*us**2*(8*r+h)
    a=8*b**8*(2*us*vs*r+(2*us*fs*r+us**2*Q('.114')*h)/m+us**2*Q('.013')*(h-r)/m**2)
    y=o+sum((j+7)*b**(j+6)*vals[j][1]/2 for j in range(2,k+1))
    assert a+sum(b**(j+7)*vals[j][2]/2 for j in range(2,k+1))<Q(".000002")
    u1=a+sum((vals[j][3]+c**(j+7)*vals[j][4])/2 for j in range(2,k+1))

  note("short and bridges",*[float(x*10**6) for x in [pos,neg,der,y,u1]])
  assert all(x*10**6<=Q(v0) for x,v0 in zip((pos+y,neg+y,der+u1),LOW[0]))
  memo.clear()
  memo_size=0
  pos=neg=der=ab=cnt=0
  cand=sorted(high(),key=lambda z:z[2])
  assert len(cand)==513
  folded={}
  for t0,(n,k,key,ms,inc) in sorted(enumerate(cand),key=lambda z:-(0x57044151a9a2002c000409004c8c800fdd0c900401b18440455000115b9a422202000110100080804a00b0000008080001a00000800410000000440018401c00>>z[0]&1)):
    if SELECTION[104]>>t0&1:continue
    orbit=[]
    for _ in d:
      orbit.append(tuple(key))
      R=[(-y-(j==3),x,5-j) for x,y,j in key]
      a0=min(x for x,y,j in R)
      a1=min(y for x,y,j in R)
      key=sorted((x-a0,y-a1,j) for x,y,j in R)
    z0=min(orbit)
    if z0 not in folded:
      ranks=(10, 6, 2) if n==9 and k==4 else (7, 4, 0)
      folded[z0]=tuple(map(Q,group(inc,ms,[])))
    x,r,t,h=folded[z0]
    cnt+=1
    pos+=max(x+r,0)*n*b**(n-1)
    neg+=max(-x+r,0)*n*b**(n-1)
    der+=max(t+h,(t+h)*c**n)
    ab+=(abs(t)+h)*b**n
  assert cnt==409 and len(folded)==107 and ab<Q('.00008')
  note("direct",*[float(x*10**6) for x in [pos,neg,der,ab]])
  assert all(x*10**6<=Q(v0) for x,v0 in zip((pos,neg,der),CONFIG[104]))
  memo.clear()
  memo_size=0
  note("pairs")
  patterns={}
  worst=Q(0)
  for key,discount in rates.items():
    length=len(key)
    hidden=[j for j,k in enumerate(key) if k<16]
    assert not hidden or length==3 and hidden==[1]
    for extra in ((5,7) if hidden else (0,)):
      ms=[j//16 or extra for j in key]+[j%16 for j in key[::-1]]
      assert all(m in costs for m in ms)
      coords=[(j,0) for j in range(length)]+[(j,1) for j in reversed(range(length))]
      price=prod(costs[m] for m in ms)*Q(discount,scale)
      if length==3:price*=prod(Q(rates.get(sub,scale),scale) for sub in (key[:2],key[1:]))
      inc=[]
      ext=[]
      for i,(v,m) in enumerate(zip(coords,ms)):
        I=[]
        for k in d:
          other=neighbor(v,k)
          if other in coords:
            j=coords.index(other)
            assert okmask(m,k)==okmask(ms[j],k^2)
            if (i-j)%len(ms) in (1,len(ms)-1):assert okmask(m,k)
          if okmask(m,k):
            I.append((v,k) if k>=2 else (other,k^2))
            if other in coords:
              if k>=2:price*=bond(m,ms[j],k)
            else:
              ext.append(k)
              price*=min(bond(m,q,k) if k>=2 else bond(q,m,k) for q in good if okmask(q,k^2))
        inc.append(I)
      assert 1<=len(ext)<=2
      vals=group(inc,ms,ext)
      ratio=prod(map(Q,vals))/price**2
      assert 0<ratio<=Cwide**(2*len(ms)),("ordinary pattern",key,ms,float(ratio))
      worst=max(worst,ratio)
      patterns[tuple(ms)]=vals
  note("patterns")
  assert len(patterns)==92 and set(patterns)<=set(jj)
  print("checked 36 faces and 56 horizontal rectangles, maximum squared ratio",float(worst))
  seen=set()
  ports=set()
  declared=set()
  worst=Q(0)
  n=0
  for tag,*row in rows:
    if tag=="PORT":
      p=tuple(row[:3])
      assert len(row)==15 and p not in declared
      declared.add(p)
      continue
    if tag=="PAIR":
      assert len(row)==9
      i,j,ax,*vals=row
      key=ax,i,j
      bounds=cap[key]
    elif tag=="GROUP":
      index,kind,*v=row
      if index%20==0:note("index",index)
      assert index==n
      n+=1
      vals=v[-4:]
      ms=v[:-4]
      if kind==1:
        key,=ms
        bounds=cap[key]
        ports.update((index,0,k) for k in legs(key))
        s_check(index,ms)
      else:
        assert kind in (4,5,6,7) and len(ms)==min(kind,6)
        length=2 if kind<6 else 3
        coords=[(j,0) for j in range(length)]+[(j,1) for j in reversed(range(length))]
        if kind==7:coords=[(y,x) for x,y in coords]
        if kind==5:
          extra,=[neighbor(p,k) for p,m in zip(coords,ms) for k in legs(m) if neighbor(p,k) not in coords]
          coords.append(extra)
        inc=[]
        ext=[]
        for i,(p,m) in enumerate(zip(coords,ms)):
          assert m in costs
          L=[]
          for k in d:
            q=neighbor(p,k)
            if q in coords:
              j=coords.index(q)
              assert okmask(m,k)==okmask(ms[j],k^2)
              if i<2*length and j<2*length and (i-j)%(2*length) in (1,2*length-1):assert okmask(m,k)
            elif okmask(m,k):
              assert kind!=5 or i==4
              ext.append(k)
              ports.add((index,i,k))
            if okmask(m,k):L.append((p,k) if k>=2 else (q,k^2))
          inc.append(L)
        assert 1<=len(ext)<=3
        key=kind,tuple(ms)
        bounds=patterns.get(tuple(ms)) if kind in (4,6) else None
        if bounds is None:bounds=group(inc,ms,ext)
        s_check(index,ms,inc,ext)
    else:
      assert tag in ("CENTER","J")
      continue
    i_verify(key,vals)
    assert key not in seen
    seen.add(key)
    assert len(bounds)==2 and min(vals[:2])>0
    ratio=max(Q(u)*(1<<60)/vals[i] for i,u in enumerate(bounds))
    assert 0<ratio<=1,("ordinary directed cap",key,float(ratio))
    worst=max(worst,ratio)
  assert len(seen)==587 and set(cap)<=seen and n==489
  assert ports==declared and len(ports)==1088
  note("quarter turns",len(c4shape),len(spins),len(lcache))
  assert len(seen_spin)==2176
  print("checked 4352 active directed spin caps",*map(float,s_max))
  r_names={j:(t,tuple(v[:-4])) for tag,j,t,*v in rows if tag=="GROUP"}
  r_types={ms:t for t,ms in r_names.values()}
  assert len(r_types)==len(r_o)==489 and set(r_o)==set(r_types) and len(r_y)==1088
  r_peak=[Q(0)]*2
  for tag,j,i,*row in rows:
    if tag!="PORT":continue
    t,ms=r_names[j]
    k,*z=row
    l=list(ms)
    l[i]^=1<<k
    l=tuple(l)
    if len(legs(l[i]))==1:r_p=[0,0]
    elif l in r_o:
      assert r_types[l]==t
      r_p=r_o[l]
    else:
      assert sum(j==h for h,_,_ in ports)==1
      r_p=r_closed(t,l)
    for h,v in enumerate(r_p+r_y[ms,i,k]):
      assert type(z[h])==int and z[h]>=0,("variation format",j,i,k,h)
      r_ratio=Q(v)*(1<<60)/max(1,z[h])
      assert Q(v)*(1<<60)<=z[h],("variation",j,i,k,h,float(r_ratio))
      r_peak[h//2]=max(r_peak[h//2],r_ratio)
  print("checked 2176 vacuum and 2176 response caps, maximum ratios",*map(float,r_peak))
  assert len(jj)+len(skipped)==478 and set(jj).isdisjoint(skipped)
  assert len(tested_marks)+2*len(skipped)==1370 and ip.cache_info().currsize==28
  component["directed_variations"]=list(map(str,[2176,2176,2*len(seen_spin),len(tested_marks)]))
  print("checked 1174 directed ordinary caps and 1088 port locations, maximum ratio",float(worst))
def cycle_blocks(tables,u):
  corners.extend([(0,2),(1,3)])
  data=tables+[corner(4,u)]
  data.append(turnkey(5,data[-1]))
  del corners[4:]
  scale=np.sqrt(np.array(D,float))
  e=scale*np.array(E,float)
  blocks=[]
  for charge in range(3):
    I=[np.flatnonzero([legin[i]*(m[a//11]-m[a%11])==-charge for a in r]) for i in d]
    h=len(I[0])
    proj=np.eye(h)-np.outer(e[I[0]],e[I[0]])
    M=np.zeros((4,4,6,h,h))
    for (i,j),(tab,_) in zip(corners+[(0,2),(1,3)],data):
      raw=np.array(tab,float)/float(S)*scale[:,None]/scale[None,:]
      for a,z in ((i,j),(j,i)):
        R=raw if a==i else raw.transpose(0,2,1)
        M[a,z^2]=R[:,I[a]][:,:,I[z^2]]
    norm=lambda x:np.linalg.norm(x,axis=(-2,-1)).max()
    assert h<=43 and (min(D)>=1 and max(D)<2**16)
    print('charge',charge,'raw norms',*[norm(M[:,:,k]) for k in range(6)],flush=True)
    assert norm(M[:,:,0])<2 and norm(M[:,:,1])<4 and norm(M[:,:,2:])<1
    T=proj@M[:,:,0]@proj
    J=proj@M[:,:,1]@proj
    Y=np.zeros((4,4,4,h,h))
    for i,j,k in product(d,repeat=3):
      Z=sum(float(v)*(M[i,j,a+2]@M[j,k,b+2]) for a,b,v in contact(j^2))
      Y[i,j,k]=(J[i,j]-float(single()[5][j^2])*T[i,j])@T[j,k]+proj@Z@proj
    print('projected norms',norm(T),norm(Y),flush=True)
    assert norm(T)<.349 and norm(Y)<.099
    if charge==0:
      C=np.eye(121)[I[0]]
      V0=np.array([C[:,11*a+b] for a,b in product((0,10),repeat=2)]+[sum(C[:,11*(a+i)+b+i] for i in range(3))/np.sqrt(3) for a,b in product((1,4,7),repeat=2)])
      for X,c0 in ((T,.1),(J,.114),(Y-J[:,:,None]@T[None],.013)):
        G=V0@X@V0.T
        Z=(c0*c0-1e-8)*np.eye(13)-G@G.swapaxes(-1,-2)
        L=np.linalg.cholesky(Z)
        assert norm(L)<1 and norm(Z-L@L.swapaxes(-1,-2))<1e-11
      note('scalar bridges')
    blocks.append((T,Y))
  return blocks
def cycles_walk(n):
  xy=((-1,0),(0,-1),(1,0),(0,1))
  V={(0,0),(1,0)}
  def rec(x,y,z):
    if len(z)==n:
      if (x,y)==(0,1):yield z,sorted(V)
      return
    for a,(i,j) in enumerate(xy):
      u,v=x+i,y+j
      if (v,u)<(0,0) or (u,v) in V or abs(u)+abs(v-1)>n-len(z)-1:continue
      V.add((u,v))
      yield from rec(u,v,z+[a^2])
      V.remove((u,v))
  yield from rec(1,0,[3,0])
def signed_cycles(blocks,cut=16):
  def eval_batch(labels):
    q,n=labels.shape
    w=np.zeros(q)
    v=np.zeros(q)
    for (T,Y),mult in zip(blocks,(1,2,2)):
      l=[T[labels[:,i],labels[:,(i+1)%n]] for i in range(n)]
      prefix=[np.eye(T.shape[-1])]
      for x in l:prefix.append(prefix[-1]@x)
      w+=mult*np.trace(prefix[-1],axis1=1,axis2=2)
      tail=prefix[0]
      for i in range(n-2,-1,-1):
        x=Y[labels[:,i],labels[:,i+1],labels[:,(i+2)%n]]
        a=prefix[i]@x
        v+=mult*(a*tail.swapaxes(-1,-2)).sum(axis=(-2,-1))
        tail=l[i+1]@tail
      x=Y[labels[:,-1],labels[:,0],labels[:,1]]
      a=l[1]
      for t in l[2:-1]:a=a@t
      v+=mult*(x*a.swapaxes(-1,-2)).sum(axis=(-2,-1))
    return w,v
  b,p,m=Q(1000,999),Q(3305,10**6),Q(630,10**6)
  w0=Q('0.0007490182487')
  L=[1-m+k*w0/(1+p)**3 for k in range(5)]
  H=[1+p-(4-k)*w0*b**3 for k in range(5)]
  totals=[Q(0)]*4
  assert cut in (14,16,18)
  for n,count in zip(range(4,cut+1,2),(1,2,7,28,124,588,2938,15268)):
    z=list(cycles_walk(n))
    assert len(z)==count
    rw=Q(5*n,10**11)*Q(7,20)**(n-1)
    rd=Q(5*n,10**11)*Q(7,20)**(n-3)*(10+2*n)
    groups=defaultdict(int)
    pos=neg=ab=0
    def turns(t):
      u=bytes((v-t[i-1])%4 for i,v in enumerate(t))
      return min(u[i:]+u[:i] for i in range(n))
    def values():
      if n<=6:return eval_batch(np.array([t for t,V in z]))
      ids={}
      sel=[ids.setdefault(turns(t),i) for i,(t,V) in enumerate(z)]
      keys=list(ids.values())
      a=np.array([z[i][0] for i in keys])
      x=np.concatenate([np.array(eval_batch(a[i:i+128])) for i in range(0,len(a),128)],axis=1)
      return x[:,np.searchsorted(keys,sel)]
    ww,vv=values()
    for (_,V),w,v in zip(z,ww,vv):
      if n==4:
        print('square check',w,v)
        assert abs(w-.0007490182490285108)<1e-14 and abs(v+.0017721071644666694)<1e-14
        continue
      seen=set()
      bins=[0]*5
      for x,y in V:
        F={(x-i,y-j) for i,j in product(range(2),repeat=2)}
        bins[len(F-seen)]+=1
        seen|=F
      assert not bins[0]
      a,c=float(w).as_integer_ratio()
      f,t=float(v).as_integer_ratio()
      pos+=max(0,-(-a*2**72//c))
      neg+=max(0,-(a*2**72//c))
      ab+=-(-abs(f)*2**72//t)
      y=-(-f*2**72//t)
      groups[tuple(bins),y>=0]+=y
    if n==6:
      assert len(ww)==2 and all(Q(float(x)) < -rw for x in ww)
      six=-sum(Q(float(x)) for x in ww)
      assert Q('0.000071')<six-2*rw<=six+2*rw<Q('0.000072')
    if n==4:continue
    energy=rd*count*b**n
    for (bins,positive),y in groups.items():
      energy+=Q(y,2**72)/prod(v**i for v,i in zip(L if positive else H,bins))
    line=[n*b**(n-1)*(Q(x,2**72)+count*rw) for x in (pos,neg)]
    line.extend((energy,(n+4)*b**n*(Q(ab,2**72)+count*rd)))
    print('signed',n,count,*[float(v*10**6) for v in line],flush=True)
    totals=[a+c for a,c in zip(totals,line)]
  return totals
def cycle_returns(limit):
  step=((-1,0),(0,-1),(1,0),(0,1))
  counts=defaultdict(int)
  for c in (0,1,3):
    paths={(1+step[c^2][0],step[c^2][1],c):1}
    for n in range(3,limit+1):
      nextp=defaultdict(int)
      for (x,y,i),v in paths.items():
        for a,(u,w) in enumerate(step):
          if a==i:continue
          X,Y=x+u,y+w
          if abs(X)+abs(Y)>limit-n:continue
          if X or Y:nextp[X,Y,a^2]+=v
          elif a!=0:
            for t in d:counts[n,((a^2)+t)%4,t,(c+t)%4]+=v
      paths=nextp
  return counts
def cycle_tail(blocks,start=18,limit=38,R=4):
  assert start in (16,18,20) and start<=limit<=50 and not limit%2 and 0<R<=8
  counts=cycle_returns(limit)
  out=np.zeros(2)
  step=((-1,0),(0,-1),(1,0),(0,1))
  triples=[(i,j,k) for i,j,k in product(d,repeat=3) if i!=j^2 and j!=k^2]
  for (T,Y),mult in zip(blocks,(1,2,2)):
    h=T.shape[-1]
    if h==9:limit=min(limit,24)
    Z=np.array([[T[i,j]@T[j,k],Y[i,j,k]] for i,j,k in triples])
    Znorm=np.linalg.norm(Z,axis=(-2,-1))+1e-8
    B=(T@T.swapaxes(-1,-2)).sum(axis=1)
    vals,V=np.linalg.eigh(B)
    assert np.abs(vals).max()<1.01 and np.linalg.norm(V,axis=(-2,-1)).max()<7
    N=lambda a:np.linalg.norm(a,axis=(-2,-1)).max()
    assert N(V@V.swapaxes(-1,-2)-np.eye(h))<1e-9
    assert N(B-(V*vals[:,None,:])@V.swapaxes(-1,-2))<1e-9
    rho=round(float(vals.max())+0.00002,5)
    print("map",h,rho,flush=True)
    assert 0<rho<.30
    C=np.zeros((4,4,R,R,h,h))
    for i in d:C[i,i,0,0]=np.eye(h)
    e=0.
    def magnitude(X):return np.abs(X).max()*h
    prev=magnitude(C)
    for n in range(3,limit+1):
      new=np.zeros_like(C)
      for i,j in product(d,repeat=2):
        if i!=j^2:
          new[i]+=np.roll(T[i,j]@C[j]@T[i,j].T,step[j^2],axis=(1,2))
      C=new
      e=(rho*e+prev*1e-10)*1.0000001+1e-230
      prev=magnitude(C)
      if n<start or n%2:continue
      Np=np.array([counts[n,i,j,k] for i,j,k in triples],float)
      end=np.stack([C[k,i,(step[j][0]+step[k][0])%R,(step[j][1]+step[k][1])%R] for i,j,k in triples])
      raw=(Z@end[:,None])@Z.swapaxes(-1,-2)
      vals,V=np.linalg.eigh(raw)
      assert N(V)<7
      assert N(V@V.swapaxes(-1,-2)-np.eye(h))<1e-9
      scale=np.maximum(1e-230,np.abs(raw).max(axis=(-2,-1))*h)
      assert (np.abs(vals).max(axis=-1)<=scale*1.01).all()
      assert scale.min()>1e-120
      residual=raw-(V*vals[...,None,:])@V.swapaxes(-1,-2)
      assert (np.linalg.norm(residual,axis=(-2,-1))<=scale*1e-9).all()
      err=Znorm**2*e*1.000001+1e-9*prev+scale*1e-8
      val=(np.sqrt(np.maximum(0.,vals+err[...,None])*Np[:,None,None])).sum(axis=(0,2))
      b=1000/999
      out+=mult*.5*val*b**n
      if n<=22:print('tail',h,'rho',rho,'n',n,'increment',mult*.5*val*b**n*1e6,'error',e,'magnitude',prev,flush=True)
    q=3*rho*b*b
    F=36*mult*.5*b**limit*q/(1-q)*np.sqrt(3**(limit-2)*h*float(R**2)*(prev+e))
    out+=F*np.array([.123,.1])
    print('far',h,F*1e6,flush=True)
  assert np.isfinite(out).all()
  return tuple(Q(int(x*1.00001*10**18)+1,10**18) for x in out)
"""Use the checked projection for widths from 26."""
from fractions import Fraction as Q
Cwide=Q("0.9964")
SHIFT=Q("1")
def unrestricted(fields, openings, terminals, mark_cap, first=26, stop=499):
  D,T=1<<58,1<<160
  assert __debug__ and 2<=first<=stop-6
  assert openings and terminals and len(fields)==7
  assert all(type(x)==int and 0<=x<=D for x in fields)
  entry,f,g,j,k,l,r=fields
  assert max(f+g+j,k+l+r)<D
  q=max(Q(g+j,D-f),Q(l+r,D-k))
  up=lambda a,b:-(-a//b)
  h={}
  for n,(a,c) in terminals.items():
    assert 1<=n<=7 and type(a)==type(c)==int and 0<=a<=c<=D
    h[n]=a*(T//D),c*(T//D)
    while n+7<stop:
      a,c=h[n]
      u,v=g*a+j*c,l*a+r*c
      z=max(up(u,D-f),up(v,D-k))
      n+=7
      h[n]=up(u+f*z,D),up(v+k*z,D)
      assert max(h[n])<=z<=T
  for p,(a,c) in openings.items():
    assert p>=1 and type(a)==type(c)==int and min(a,c)>=0
  total=0
  for w in range(first,stop+1):
    z=[(a*x+c*y,(a+c)*max(x,y)) for p,(a,c) in openings.items()
      if w-p in h for x,y in [h[w-p]]]
    assert z
    total+=min(x for x,y in z)
    if w>stop-7:
      total+=min(y for x,y in z)*q/(1-q)
  b,t=Q(1000,999),Q(1007,1000)*SHIFT/Cwide
  n=1+b//(t-b)
  assert n>1 and (n-1)*t<=n*b and (n+1)*b<=n*t
  charge=Q(total,D*T)*n*(b/t)**n*10**6
  ceiling=lambda x:Q(-((-x*10**9)//1),10**9)
  return ceiling(charge/b),ceiling(charge*mark_cap/Cwide**12)
LOW=[('137.521','84.844','-15.126'),('4.71','10.16','2.87')]
CONFIG={104:('3.72','1.13','0.56',3278,621,'.998881')}
def account(fields,A,H,k,rows,square,incident,scenario,alternative):
  from fractions import Fraction as Q
  from math import prod
  M=10**6
  b=Q(1000,999)
  a0,b0,c0,p0,m0,l=CONFIG[scenario]
  p,m=Q(p0,M),Q(m0,M)
  assert p<=Q(3305,M) and m<=Q(630,M)
  deb,dm=(Q(v,M) for v in alternative)
  lam,eta,phi=Q(l),Q('.999261'),Q('.99993')
  w,W=(Q(int(v),10**25) for v in square['ordinary'])
  d,y=(Q(int(v),10**25) for v in square['derivative'])
  assert 0<w<=W and d<=y<0
  pos,neg,mark=[sum(map(Q,x)) for x in zip(*LOW)]
  pos+=Q(a0)+deb
  neg+=Q(b0)+deb
  mark+=Q(c0)+dm
  positive=M*p-pos-Q('30.34')-M*4*W*b**3
  negative=M*m-neg-Q('435.05')
  h=[1-m+i*w/(1+p)**3 for i in range(5)]
  assert 1/h[0]<b and 1/h[1]<=b*lam and max(h[i-1]/h[i] for i in range(2,5))<=eta
  wt=Q(71,M)
  c=Q('1.01')
  assert h[4]+6*Q(72,M)<c and (1-wt/(2*c))**2<=phi
  den=1+p-7*w*b**3/4-3*wt/(1+p)**5
  assert den>0 and 6*(-d)*b**4<Q('.011')
  squareprice=M*y/den**4
  gain=M*y/prod(1+Q(9,2500)-(4-i)*w*b**3 for i in (4,2,2,1))-squareprice
  room=-Q('1453.339715951')-mark-Q('79.40')-squareprice
  norm=fee=gross=0
  def add(x,y,f):
    nonlocal norm,fee,gross
    assert x>0 and y>0 and 0<f<=1
    norm+=x
    fee+=y*f
    gross+=y
  for n,(count,x,y) in enumerate(rows,12):
    assert count>0
    add(M*n*b**(n-1)*x/2**66,M*b**n*y/2**66,lam**n*eta**8*phi**(3*(n-1)))
  oldfee=fee
  fee=0
  for i,v in enumerate(incident):
    assert sum(x for k,x in v)==rows[i][2] and min(k for k,x in v)>=8
    fee+=sum(M*Q(x,2**66)*(b*lam)**(12+i)*eta**k*phi**(3*(11+i)) for k,x in v)
  assert oldfee>=fee
  small=(norm,gross,fee)
  for n,x,y,q0 in ADD:
    add(x,y,lam**n*eta**q0*phi**(3*(n-1)))
  mid=(norm-small[0],gross-small[1],fee-small[2])
  billed=unrestricted(fields,A,H,k,stop=160)
  assert billed==unrestricted(fields,A,H,k,stop=499)
  def peak(a,t=Q(1007,1000)*SHIFT/Cwide):
    r=a/Q(t)
    j=1+r//(1-r)
    return j*r**j
  assert scenario==104
  x=Q(67,1000)*peak(b,'1.02')
  add(x/b,x*Q('19.5'),eta**33*peak(b*lam*phi**3,'1.02')/(peak(b,'1.02')*phi**3))
  extra=43
  add(*billed,eta**extra*peak(b*lam*phi**3)/(peak(b)*phi**3))
  L=10**10
  assert 10*(-d)*b**4<Q('.02')
  edge=(Q('34.229302')+Q('.02'))*M/L+4*gross/L+Q(10000,L)
  slack=(positive-norm,negative-norm,250-gross,room-fee-edge)
  note('residuals per cell in millionths',*[float(v) for v in slack])
  assert all(type(v) is Q for v in slack) and min(slack)>0
  return [int(v*10**12//1) for v in (*small,*mid,*billed,gain,*slack)]
note('begin local operators')
assert single()[4]+sum(single()[5][2:])+Q(3,2)<=Q('0.001453339715951')
blocks=cycle_blocks(tables,u)
o,neg,d1,edge=signed_cycles(blocks,18)
w1,d2=cycle_tail(blocks,20,38,4)
assert Q(int(component['local_grid_1e-25']['ordinary'][0]),10**25)>=Q('.0007490182487')
assert o+w1<=Q('30.34')/10**6 and neg+w1<=Q('435.05')/10**6
assert d1+d2<=Q('79.40')/10**6 and edge<Q('.001')
note('cycles',*[float(x)*1e6 for x in [o+w1,neg+w1,d1+d2]])
r_u=u
check_prices(W,s,*residual_input,*price_input,fin_data())
note('directed ordinary and variations')
Kwide=mixed_bound(fin_data(),*price_input)
note('marked inequality',Kwide)
import gc
gc.collect()
boxrows,incident=fin_total()
note('finite',boxrows)
def longer():
  cache={}
  B,C=[narrow(fin_data(),2,w,12,18,bank=cache) for w in (6,5)]
  saved=cache[11][1],cache[11][2][:,0].copy()
  cache.clear()
  for (h,x,y),(j,u,v) in zip(B,C,strict=True):
    assert h==j==18+len(ADD)
    ADD.append((h,x+u,y+v,8))
  assert len(ADD)==8
  note('widths to six',float(sum(z[1] for z in ADD)),float(sum(z[2] for z in ADD)))
  def cap(t):return Q(int(1.00001*float(t)*100000)+1,100000)
  def portion(w,k,a,stop=0):
    c,f=narrow(fin_data(),2,w,k,18,callback=a,bank=cache)
    z=gap(w,k,a,c,f,200 if w==15 else 0,stop)
    if stop:z=z.sum(0)
    x,y=map(cap,z)
    assert x>0 and y>0
    ADD.append((max(18,2*k,2*a+1),x,y,2*a+1))
  portion(15,8,13)
  cache.clear()
  portion(12,9,11)
  portion(10,9,10)
  for w in [9,8,7]:portion(w,9,w,22)
  cache.clear()
  cache[-11]=saved
  for w in [9,8,7]:portion(w,11,w)
  note('middle',[(j,float(x),float(y),p) for j,x,y,p in ADD])
ADD=[]
gc.collect()
longer()
gc.collect()
check_contacts(fin_data(),single()[5])
assert bands(fin_data())==67
note('horizontal 16 through 25')
alt=small_cases(SELECTION[104],104)
summary=account(fields,openings,terminals,Kwide,boxrows,component['local_grid_1e-25'],incident,104,alt)
note('final accounts',summary)
assert min(summary[-4:])>0
spin_bound=-Q(3,8)-Q(summary[-1],4*10**18)
assert spin_bound < -Q(3,8)
note('upper energy per spin',str(spin_bound))
def triangle():
  P=np.eye(8,dtype=np.int64)
  J=sum(P[[swap(q,a,b) for q in range(8)]] for a,b in [(1,2),(2,3),(3,1)])
  assert np.array_equal(J,J.T) and np.array_equal(J@J,3*J)
triangle()
note('PASS complete comparison')
assert Q(1357,2000)==g
print(json.dumps({"interval":["1/2","1357/2000"]}))
