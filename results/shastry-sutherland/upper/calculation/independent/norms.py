"""Rebuild both weighted G20 transfer inputs with rational numbers.
Run in the frozen push directory using the system interpreter.
"""
from collections import defaultdict,Counter
from fractions import Fraction as Q
from math import isqrt,ceil,factorial,prod
from itertools import product
from pathlib import Path
from ast import literal_eval
from base64 import b85decode
from lzma import decompress
import json,hashlib
S=2**60
U=S*S
D=2**28
def read(f):return json.loads(Path(f).read_bytes())
def sha(x):return hashlib.sha256(x).hexdigest()
def up(x,k=U):return Q(ceil(x*k),k)
def rt(x,k,r=2,down=False):
    assert x>=0
    num=x.numerator*k**r
    den=x.denominator
    lo=num//den
    for i in range(r.bit_length()-1):
        lo=isqrt(lo)
    assert lo**r*den<=num<(lo+1)**r*den
    return Q(lo+(not down and lo**r*den!=num),k)
def keys():
    source=Path('../sprint6785-20261229/candidate/run.py').read_bytes()
    assert sha(source)=='8bc7f1c80bfcecf55df01d912b3cf7b36926af406b7e67de7a11ea925d8dcfd8'
    code=literal_eval(source.decode().split('bits=decompress(b85decode(',1)[1].split(')).decode()',1)[0])
    bits=iter(list(map(int,decompress(b85decode(code)).split()))[560:])
    for n,z in ((2,36),(3,47)):
        assert next(bits)==z
        for _ in range(z):
            yield tuple(next(bits) for _ in range(n))
            next(bits)
    assert list(bits)==[]
def pop(x):return bin(x).count('1')
def mult(t,a,b,d):
    for m,side in ((a,d+2),(b,d)):
        if pop(m)==3:
            opp=[v for v in range(4) if m>>v&1 and (v in (0,1+2*t))==(side in (0,1+2*t))]
            if len(opp)<2:return 0
    return 1 if 15 in [a,b] else 2
def arrays(table):
    G={};P=defaultdict(list);pair={};center={};J=defaultdict(list);idx={}
    for tag,i,*row in table:
        if tag=='GROUP':
            n=row[0]; masks=tuple(row[1:-4])
            G[i]=(n,masks,row[-4:-2],row[-2:]);idx[n,masks]=i
        elif tag=='PAIR':pair[i,row[0],row[1]]=row[2:]
        elif tag=='PORT':P[i].append((row[0],row[1],list(zip(row[2::2],row[3::2]))))
        elif tag=='CENTER':center[i]=Q(row[0],S)
        else:
            assert tag=='J'
            J[i].append((row[0],row[1],Q(row[2],S)))
    assert len(G)==len(idx)==489 and len(pair)==98 and sum(map(len,P.values()))==1088
    assert set(G)==set(P) and len(table)==1683
    return G,P,pair,center,J,idx
table=read('methods/highrank/d20/runs/d20/g20/patched/minimum-fit.json')
G,P,pair,center,J,idx=arrays(table)
single={ms[0]:i for i,(n,ms,_,_) in G.items() if n==1}
a0,d0,c0,l0=map(Q,read('g20/row1.json')['special'])
assert [a0,d0,c0,l0]==[Q(str(t))*Q(100001,100000)+Q(1,10**12) for t in read('methods/highrank/d20/runs/d20/g20/patched/minimum-meta.json')['special']]
perim=defaultdict(list)
for key in keys():
    low,hi=zip(*(divmod(m,16) for m in key))
    for bottom in ([low] if 0 not in low else [(low[0],u,low[2]) for u in (5,7)]):
        ident=idx[2*len(key),bottom+hi[::-1]]
        assert len(P[ident]) in (1,2)
        perim[key].append(ident)
forced={v for choices in perim.values() for v in choices}
assert len(forced)==92 and len(perim)==83
assert Q(368,1000)*sum(Q(1,factorial(i)) for i in range(8))>1
def price(mode):
    band=mode==2
    K=1100 if band else 1800
    def mean(vals,k=U,den=S,down=False):
        if not band:return Q(vals[mode],den)
        return rt(Q(prod(vals),den**2),k,down=down)
    blocks={}; ports=defaultdict(list); link={}
    for i,(n,ms,A,B) in G.items():
        if n!=1 and not (band and n==4 or not band and i in forced):continue
        blocks[i]=(ms,mean(A,S),mean(A,down=True),mean(B))
        for j,d,parts in P[i]:
            ports[i].append((ms[j],d,[mean(x) for x in parts],int(n==1)))
    for e,v in pair.items():
        a,b,d=e
        link[e]=mean(v[2:4])
        if d and band or not band and not mult(mode,*e):continue
        x,y=single[a],single[b]
        A=[min(r*s,S*z) for r,s,z in zip(G[x][2],G[y][2],v)]
        blocks[e]=((a,b),mean(A,den=U),mean(A,den=U,down=True),mean(v[4:]))
        for m,i,j,cut in [(a,x,y,d+2),(b,y,x,d)]:
            partner=mean(G[j][2])
            for _,h,p,_ in ports[i]:
                if h!=cut:ports[e].append((m,h,[up(w*partner) for w in p],partner))
    if band:
        for m,i in single.items():
            if pop(m)==2:
                blocks[-1-i]=((m,),a0,Q(int(a0*U),U),up(d0))
                ports[-1-i]=ports[i]
    else:
        for m in single:
            degree=sum(max(mult(mode,*e) for e in pair if (m,d) in ((e[0],e[2]+2),(e[1],e[2]))) for d in range(4) if m>>d&1)
            assert degree<=4
    adj=defaultdict(list)
    alpha={}
    for i,(ms,A,a,b) in blocks.items():
        assert A>=a>0 and b>0
        if band:alpha[i]=Q(50 if len(ms)==4 and b>15*a else 7 if 15 in ms else 2 if len(ms)>1 else 1)
        else:alpha[i]=max(Q(1),b/a)
        for j,(m,d,p,u) in enumerate(ports[i]):
            adj[d].append((i,j,m,p,u))
    share=defaultdict(Q)
    checks=[]
    for d in (2,3):
        for (i,p,x,r,a),(j,q,y,s,b) in product(adj[d],adj[d-2]):
            scale=blocks[i][2]*blocks[j][2]
            if band and isinstance(i,int) and i<0 and isinstance(j,int) and j<0:
                charge=l0/scale
            else:
                part=r[0]*s[1]+r[1]*s[0]+sum(c*r[u+2]*s[v+2] for u,v,c in J[d])
                charge=center[d]+part/scale
                if a and b:charge=min(charge,a*b*link[x,y,d-2]/scale)
            checks.append(((i,p),(j,q),charge))
            for u,v,k in ((i,j,p),(j,i,q)):
                share[u,k]=max(share[u,k],charge*alpha[u]/(alpha[u]+alpha[v]))
    assert all(share[a]+share[b]>=c for a,b,c in checks)
    tally=(len(blocks),len(share),len(checks))
    assert tally==((158,440,24592) if band else (175,425,22671))
    out={};peak=0
    for i,(ms,A,a,b) in blocks.items():
        amount=b/a+sum(share[i,j] for j in range(len(ports[i])))
        assert 0<amount<16*K
        peak=max(peak,amount)
        value=A/(1-amount/(16*K))**16
        out[i]=value if band else up(value)
    print('mode',mode,tally,'maximum V',float(peak))
    return out
def band():
    tab=price(2)
    vertical=up(tab[single[10]],2**18)
    special=up(max(tab[-1-i] for m,i in single.items() if pop(m)==2),10**8)
    assert vertical==Q(6637,32768) and special==Q('0.11835664')
    assert vertical-special>Q(8,100) and 2*special<3*(vertical-special)
    def flip(x):return (x&5)+((x&2)<<2)+((x&8)>>2)
    def fee(m,n):return up(max(tab[m,n,0],tab[flip(m),flip(n),0]),2**18)
    tags=defaultdict(int)
    for i,(n,ms,_,_) in G.items():
        if n!=4:continue
        a,b,c,d=ms
        for x,y,r,p in [ms,tuple(map(flip,(d,c,b,a)))]:
            j=pop(x)+pop(y)-4
            if j<=2:tags[j,p,r]=max(tags[j,p,r],ceil(tab[i]*100000/(fee(x,y)*fee(p,r))))
    assert len(tags)==30 and max(tags.values())==80915
    print('band',special,vertical,'30 positive tags, max',max(tags.values()))
def wide():
    T=Q(999,1000)
    A,B=price(0),price(1)
    W=[0]*16;W[0]=D
    for m,i in single.items():W[m]=int(D*rt(T*T*A[i]*B[i],D))
    E=[[[D]*16 for _ in range(16)] for __ in range(2)]
    for e in pair:
        i,j,d=e
        z=Q(1)
        for t,tab in enumerate((A,B)):
            if e in tab:z*=min(1,tab[e]/(tab[single[i]]*tab[single[j]]))**mult(t,*e)
        E[d][i][j]=int(D*rt(z,D,8))
        assert 0<E[d][i][j]<=D
    rates={}
    for key,choices in perim.items():
        need=[]
        for i in choices:
            n,ms=G[i][:2]
            low=ms[:n//2]; high=ms[n//2:][::-1]
            mass=prod(Q(W[m],D) for m in ms)
            for row in (low,high):
                mass*=prod(Q(E[0][x][y],D) for x,y in zip(row,row[1:]))
            mass*=prod(Q(E[1][x][y],D) for x,y in zip(low,high) if x&8)
            if n==6:mass*=prod(Q(rates.get(sub,D),D) for sub in (key[:2],key[1:]))
            for k,d,other in P[i]:
                m=ms[k]
                mass*=min(Q(E[d%2][m][x] if d>=2 else E[d%2][x][m],D) for x in single if x&(1<<(d^2)))
            need.append(T**(2*n)*A[i]*B[i]/mass**2)
        rates[key]=int(D*rt(max(need),D))
        assert 0<rates[key]<D
    digest=sha(json.dumps([W,*E,[[list(key),rates[key]] for key in sorted(rates)]],separators=(',',':')).encode())
    assert digest=='e99a25bb3f22a631e4696c46d16e4309a11bd841948e7ba61cd93972dffbafb0'
    print('wide',len(rates),digest)
band()
wide()
