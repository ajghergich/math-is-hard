"""Split the five seam terms. Reprice assigned outgoing edges by differences of marks."""
from pathlib import Path
from types import FunctionType
from itertools import product
import numpy as np
import sys,inspect
import strips20 as st
from strips20 import ROOT, sha
assert sha(Path(st.__file__))=='513faf470650667e651326322b9ae89cc63a5218c7ef456fff7b17901d712009'
if not __debug__:raise RuntimeError('enable assertions')
NOSPLIT='--nosplit' in sys.argv
NOEXT='--noext' in sys.argv

def channels(port,J,encode):
    Z=np.zeros((len(port),5,2),np.int32)
    for k,(_,_,d,v) in enumerate(port):
        for s in (0,1):
            o=0 if d>=2 else 1
            terms=[v[2-2*o+s],v[2*o+s]]
            terms.extend(v[4+2*row[o]+s]*(row[2] if o==0 else (1<<60)) for row in J[d|2])
            assert len(terms)==5 and min(terms[2:])>0 and min(terms)>=0
            Z[k,:,s]=[encode(x,60 if j<2 else 120) if x else -(1<<22) for j,x in enumerate(terms)]
    return Z

def splitprice(portlogs,decode,plus,minus,dual,edge,outside,N,L):
    E=len(plus)
    z=outside[N:N+E,None,:]+portlogs[plus]+portlogs[minus]
    h=np.minimum(z[:,:,0],z[:,:,1])
    if len(edge):
        z=outside[L:,None,:]+portlogs[dual[:,0]]+portlogs[dual[:,1]]
        np.minimum.at(h,edge,np.minimum(z[:,:,0],z[:,:,1]))
    assert h.min()>=-(1<<24)
    q=decode(h)
    assert q.shape==(E,5) and q.min()>0 and q.max()<1<<58
    return q.sum(axis=1)

def verify_crossings(pairs,a,b,d,seam,tiles,n):
    # Direct check for every proposed split in the small census.
    bygraph={}
    for i,j,k,q in zip(a,b,d,seam):
        g,h=divmod(int(i),n)
        assert int(j)//n==g
        bygraph.setdefault(g,[]).append((1<<h,1<<(int(j)%n),int(k)+2,int(q)))
    for u,v,o,t,s in pairs:
        for i,j,k,h,p in zip(u,v,o,t,s):
            x=int(tiles[i]);y=int(tiles[j]);z=int(tiles[k])
            assert x|y==z and not x&y
            # Every tile in a split is in the same diagram. Use its first
            # singleton or edge if available, else recover its graph below.
            if i<n*len(bygraph):g=int(i)//n
            elif i<n*len(bygraph)+len(a):g=int(a[i-n*len(bygraph)])//n
            elif j<n*len(bygraph):g=int(j)//n
            else:
                assert j<n*len(bygraph)+len(a)
                g=int(a[j-n*len(bygraph)])//n
            seen=[]
            for l,r,d0,c in bygraph[g]:
                if x&l and y&r:seen.append((d0,c))
                if y&l and x&r:seen.append((d0^2,c))
            assert {q for q,_ in seen}=={h} and sum(c for _,c in seen)==p

def extensions(marked,seam,ed,big,tiles,a,b,d,L,N,E,fin_mark,B,layers):
    assert not NOEXT
    assert marked.min()>=0 and seam.min()>=0 and max(seam.max(),marked.max())<1<<54
    # A record (u,v,g,t,s) covers two subpieces u, v with union g.
    # All their shared lattice edges face direction t as seen from u.
    # s is the sum of the prices of these links.
    pairs=[(a,b,N+np.arange(E,dtype=np.int32),d+2,seam)]
    quad=np.full(N,-1,np.int32)
    start=N+E
    for z,j,e,f in big:
        num,o=z.shape
        loc=start+np.arange(num,dtype=np.int32)
        start+=num
        if o==4:
            quad[z[:,0]]=loc
            # A 2x2 square consists of parallel dominoes.
            for u,v,t in ((ed[z[:,0],3],ed[z[:,1],3],2),(ed[z[:,0],2],ed[z[:,3],2],3)):
                assert min(u.min(),v.min())>=0
                x,y=ed[a[u],t],ed[b[u],t]
                assert min(x.min(),y.min())>=0
                assert np.array_equal(b[x],a[v]) and np.array_equal(b[y],b[v])
                pairs.append((N+u,N+v,loc,np.full(num,t,np.int32),seam[x]+seam[y]))
        elif o==5:
            u=quad[z[:,0]]
            assert u.min()>=0
            # Exactly one wire joins the arm to its base square.
            arm=z[:,4]
            found=np.zeros(num,bool)
            for t in range(4):
                h=ed[arm,t]
                k=(h>=0)&np.any((b[h] if t>=2 else a[h])[:,None]==z[:,:4],axis=1)
                assert not np.any(k&found)
                found|=k
                if k.any():pairs.append((arm[k],u[k],loc[k],np.full(k.sum(),t,np.int32),seam[h[k]]))
            assert found.all()
        else:
            assert o==6
            # The outer two rungs and a present middle rung yield two splits.
            vert=ed[z[:,0],3]
            t=np.where((vert>=0)&(b[vert]==z[:,1]),3,2).astype(np.int32)
            rs=t^1
            for i,j0,i1,i2 in ((0,2,1,4),(1,0,1,4)):
                valid=quad[z[:,i]]
                f0=ed[z[:,j0],rs]
                if i==0:
                    x,y=ed[z[:,i1],t],ed[z[:,i2],t]
                else:
                    x,y=ed[z[:,0],t],ed[z[:,5],t]
                assert min(f0.min(),x.min(),y.min())>=0
                v=N+f0
                good=(valid>=0)&((tiles[valid]|tiles[v])==tiles[loc])&((tiles[valid]&tiles[v])==0)
                signed=t if i==0 else t^2
                if good.any():
                    pairs.append((valid[good],v[good],loc[good],signed[good],(seam[x]+seam[y])[good]))
    assert start==L
    for u,v,g,t,s in pairs:
        assert np.all((tiles[u]&tiles[v])==0) and np.array_equal(tiles[u]|tiles[v],tiles[g])
    n=N//B
    if n<=11:
        verify_crossings(pairs,a,b,d,seam,tiles,n)
    candidates=[]
    for xx,yy in product((False,True),repeat=2):
        outgoing=np.array([xx,yy,not xx,not yy])
        payer=np.where(outgoing[d+2],a,b)
        tmp=marked.copy()
        bill=np.zeros(N,np.int64)
        np.add.at(bill,payer,seam)
        tmp[:N]+=bill
        tmp[N:N+E]+=bill[a]+bill[b]-seam
        start=N+E
        for z,j,e,f in big:
            chosen=outgoing[f]
            np.add.at(tmp[start:start+len(z)],j[chosen],seam[e[chosen]])
            start+=len(z)
        before=tmp.copy()
        for u,v,g,t,s in pairs:
            own=outgoing[t]
            l=np.where(own,u,v);r=np.where(own,v,u)
            assert np.all(before[l]>=marked[l]+s)
            new=before[l]-marked[l]-s+marked[g]+marked[r]
            np.minimum.at(tmp,l,new)
        assert np.all((tmp>=0)&(tmp<=before))
        candidates.append(fin_mark(B,layers,tmp))
    return np.minimum.reduce(candidates)
def modified(c):
    src=inspect.getsource(st.engine)
    old="    exec(compile(t,'sprint#strips','exec'),out)"
    assert src.count(old)==1
    src=src.replace(old,"    out.update(enhance(c,t,out))")
    g=dict(vars(st),enhance=enhance)
    exec(src,g)
    return g['engine'](c)
def enhance(c,t,out):
    prepare=c.code[c.code.index('def fin_prepare('):c.code.index('def fin_price(')]
    line='  return (np.array(g,np.int32),'
    assert prepare.count(line)==1
    prepare=prepare.replace(line,"  global portlogs\n  portlogs=channels(port,J,encode)\n"+line)
    def replace(old,new):
        nonlocal t
        assert t.count(old)==1,old
        t=t.replace(old,new)
    replace('bridge[p,minus[l]]','np.column_stack((p,minus[l]))')
    replace('bridge[plus[r],q]','np.column_stack((plus[r],q))')
    replace('bridge[p[j],q[o]]','np.column_stack((p[j],q[o]))')
    replace('  edge,comb,rate=pack(allcross)','''  edge,comb,dual=pack(allcross)
  rate=bridge[dual[:,0],dual[:,1]]''')
    replace('  seam=np.minimum(seam,decode(separate)+decode(normal[a//n]+C[d+2]))','''  crossed=decode(separate)
  if not NOSPLIT:
    crossed=np.minimum(crossed,splitprice(portlogs,decode,plus,minus,dual,edge,outside,N,L))
  seam=np.minimum(seam,crossed+decode(normal[a//n]+C[d+2]))''')
    replace('  big=[]','  big=[]; whole=[]')
    replace('    big.append((z,j[f>=2],edge[f>=2]))','''    big.append((z,j[f>=2],edge[f>=2]))
    whole.append((z,j,edge,f))''')
    replace('  bill=np.zeros(N,np.int64)','''  original=marked.copy()
  bill=np.zeros(N,np.int64)''')
    replace('  return base,pay','''  if not NOEXT:
    assert not forbidden.any()
    alt=extensions(original,seam,ed,whole,tiles,a,b,d,L,N,E,fin_mark,B,layers)
    assert np.all((alt>=0)&(alt<=pay))
    pay=alt
  return base,pay''')
    out.update(channels=channels,extensions=extensions,splitprice=splitprice,NOSPLIT=NOSPLIT,NOEXT=NOEXT)
    exec(compile(prepare+t,'sprint#cuts','exec'),out)
    return {}
if __name__=='__main__':
    print('cuts',dict(split=not NOSPLIT,extensions=not NOEXT))
    for flag in ('--nosplit','--noext'):
        if flag in sys.argv:sys.argv.remove(flag)
    original=st.main
    call=FunctionType(original.__code__,dict(original.__globals__,engine=modified,**{'__file__':__file__}))
    call()
