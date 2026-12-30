"""Prepare short-perimeter corrections and marked-block prices.

Use independent rational comparisons for each nonnegative inequality after
linear optimization. The routine assumes every GROUP and PAIR entry used is
an upper bound for the corresponding marked or ordinary operator.
"""
from fractions import Fraction as F
from pathlib import Path
from collections import defaultdict
from math import prod,isqrt
import hashlib,json,argparse
import numpy as np
from scipy import sparse
from scipy.optimize import linprog
S=1<<60
U=S*S
B=1<<28
A=1000000
deg=lambda m:bin(m).count('1')
up=lambda q:-((-q)//1)
def upper(pair):
    q=prod(pair)*U
    return isqrt(q-1)+1 if q else 0
def lower(pair):return isqrt(prod(pair)*U)

def read_table(rows):
    # Reuse the immutable row reader. The subsequent prices are all new.
    from wide import code
    text=code[code.index('def mixed_bound('):code.index('  def row_ports():',code.index('def mixed_bound('))]
    text+='  return names,ids,singles,ord0,normal,internal,ports,link,centers,J\n'
    h={}
    exec(text,h)
    return h['mixed_bound'](rows,None,None,None,None)
def setup(rows,h,tilt,enabled=True,margin=F(105,100)):
    W,H,V=h['W'],h['H'],h['V']
    names,ids,singles,ord0,normal,internal,ports,link,centers,J=read_table(rows)
    bare=lambda m:F(W[m],B)/tilt
    def weight(m,d,n):
        assert m&(1<<d) and n&(1<<(d^2))
        i,j=(m,n) if d>=2 else (n,m)
        return F((H,V)[d%2][i][j],B)
    for m,i in singles.items():assert bare(m)**2*U>=prod(ord0[i])
    for j,(m,n,d) in enumerate(link):
        k=max(deg(m),deg(n))
        assert (bare(m)*bare(n)*weight(m,d+2,n)**k*U)**2>=prod(ord0[489+j])
    ordinary={i:normal[i] for i,(t,ms) in enumerate(names) if t in (1,2)}
    contact={};rates={}
    # A horizontal face is represented by a sequence of lower and upper masks.
    # Both choices of the lower middle mask must pass if the rung is absent.
    if enabled:
        for key in sorted(h['rates'],key=lambda k:(len(k),k)):
            r=len(key);lo=[m//16 for m in key];hi=[m%16 for m in key]
            assert r in (2,3)
            cases=[lo] if 0 not in lo else [[lo[0],m,lo[2]] for m in (5,7)]
            need=0;details=[]
            for row in cases:
                ms=tuple(row+hi[::-1])
                i=ids[2*r,ms]
                assert i not in ordinary and len(ports[i]) in [1,2]
                q=prod(bare(m) for m in ms)
                for line in (row,hi):
                    for a,b in zip(line,line[1:]):q*=weight(a,2,b)
                for a,b in zip(row,hi):
                    if a&8:q*=weight(a,3,b)
                if r==3:q*=prod(F(rates.get(key[k:k+2],B),B) for k in range(2))
                tags=[]
                for pos,d,v in ports[i]:
                    tags.append({x:weight(ms[pos],d,x) for x in singles if x&(1<<(d^2))})
                low=q*prod(min(t.values()) for t in tags)
                need=max(need,up(B*margin*upper(ord0[i])/(U*low)))
                details.append((i,low,tags))
            if need>=B:continue
            assert need>0
            rates[key]=need
            for i,low,tags in details:
                q=low*F(need,B)
                assert q*q*U>=prod(ord0[i])
                ordinary[i]=int(q*U)
                for p,t in enumerate(tags):
                    for x,v in t.items():contact[i,p,x]=int(q*U*v/min(t.values()))
    assert min(ordinary.values())>0
    return rates,ordinary,contact,(names,ids,singles,ord0,normal,internal,ports,link,centers,J)

def factors(rows,h,tilt):
    rates,s,c,tab=setup(rows,h,tilt)
    h['note']('perimeter corrections',len(rates),'forced groups',len(s)-109)
    return rates

def cap(rows,h,tilt,enabled=True,margin=F(105,100),offer=None):
    rates,s,c,tab=setup(rows,h,tilt,enabled,margin)
    names,ids,singles,ord0,normal,internal,ports,link,centers,J=tab
    # Work in millionths. All variables are nonnegative.
    keys={};contacts=defaultdict(list);rhs=[];I=[];K=[];V=[]
    def idx(k):return keys.setdefault(k,len(keys))
    def le(left,b):
        for k,q in left:
            i=idx(k)
            I.append(len(rhs));K.append(i);V.append(q)
        rhs.append(int(b))
    for i in sorted(s):
        t,ms=names[i]
        for p,(k,d,x) in enumerate(ports[i]):
            a=U if t==1 else upper(ord0[singles[ms[k^1]]]) if t==2 else 0
            contacts[d].append((i,p,ms[k],x,a))
        terms=[(('p',i,p),1) for p in range(len(ports[i]))]
        if t==1:
            terms.extend((('q',ms[0],d),1) for _,d,x in ports[i])
        elif t==2:
            m,n,dr=list(link)[i-489]
            den=max(deg(m),deg(n))
            for x,y in ((m,dr+2),(n,dr)):
                terms.extend((('q',x,d),1-(den if d==y else 0)) for _,d,a in ports[singles[x]])
        terms.append(('cap',-len(ms)))
        le(terms,-up(F(internal[i]*A,s[i])))
    for d in (2,3):
        for i,p,m,x,a in contacts[d]:
            for j,q,n,y,b in contacts[d-2]:
                z=c.get((i,p,n),s[i])*c.get((j,q,m),s[j])
                lhs=centers[d]*z+S*(x[0]*y[1]+x[1]*y[0])
                lhs+=sum(t*x[2+r]*y[2+k] for r,k,t in J[d])
                required=up(F(lhs*A,S*z))
                if a and b:required=min(required,up(F(link[m,n,d-2]*a*b*A,U*z)))
                le([(('p',i,p),-1),(('p',j,q),-1)],-required)
    mat=sparse.csr_matrix((np.array(V,dtype=np.int64),(I,K)),shape=(len(rhs),len(keys)))
    if offer is None:
        objective=np.zeros(len(keys));objective[keys['cap']]=1.
        opt=linprog(objective,A_ub=mat,b_ub=np.array(rhs,dtype=float),bounds=(0,None),
                    method='highs',options=dict(threads=1,parallel=False))
        assert opt.success,opt.message
        values=[max(0,int(np.ceil(z-.00001))) for z in opt.x]
        for (k,i) in keys.items():
            if k[0]=='p':values[i]+=1
        values[keys['cap']]+=50
    else:values=offer
    assert len(values)==len(keys) and min(values)>=0 and all(type(v)==int for v in values)
    def checked(vals):
        totals=[0]*len(rhs)
        for i,k,v in zip(I,K,V):totals[i]+=v*vals[k]
        return all(x<=y for x,y in zip(totals,rhs))
    assert checked(values)
    broken=values.copy();broken[keys['cap']]=0
    assert not checked(broken)
    print('marked inequalities',len(rhs),'variables',len(keys),'rates',len(rates),'support',len(s),
          'mark cap',values[keys['cap']]/A,'control rejected',flush=True)
    return values,F(values[keys['cap']],A)

if __name__=='__main__':
    import wide
    p=argparse.ArgumentParser()
    p.add_argument('source')
    p.add_argument('--tilt',type=F,default=F(101,100))
    p.add_argument('--out',type=Path)
    p.add_argument('--plain',action='store_true')
    a=p.parse_args()
    h=wide.base()
    if a.source=='sprint':
        script=wide.code
        from lzma import decompress
        from base64 import b85decode
        g=dict(np=np,b85decode=b85decode,decompress=decompress)
        exec(script[script.index('def restore_ports('):script.index('def fin_boxes(')],g)
        rows=g['fin_data']()
    else:
        path=Path(a.source)
        print('file',str(path),wide.hashfile(path))
        rows=json.loads(path.read_text())
    h['W'],h['H'],h['V']=wide.prepare(*wide.extract(rows),a.tilt,F(1))
    vals,b=cap(rows,h,a.tilt,enabled=not a.plain)
    if a.out:
        assert not a.out.exists()
        a.out.write_text(json.dumps(dict(offer=vals,cap=str(b),plain=a.plain,tilt=str(a.tilt)))+'\n')
        assert cap(rows,h,a.tilt,enabled=not a.plain,offer=json.loads(a.out.read_text())['offer'])[1]==b
