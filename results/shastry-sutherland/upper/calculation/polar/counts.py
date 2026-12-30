"""Count cap prefixes, collecting multiplicities for identical frontier and column."""
import numpy as np
def count(W,K):
    T=3*W
    L=(1<<T)-1
    def bits(x):return ~(x|x>>1|x>>2)&(L//7)
    f=np.zeros(1,np.int64)
    wt=np.ones(1,np.int64)
    for n in range(1,K+1):
      states=[];weights=[]
      ids=np.arange(len(f))
      last=f%W if n>1 else np.array([-1])
      for j in range(1,W+1):
        z=f[ids]//W;pos=last[ids]+j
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
          states.append(v*W+x[u]);weights.append(wt[ids[u]])
        ids=ids[m==0]
        if not len(ids):break
      f,inv=np.unique(np.concatenate(states),return_inverse=True)
      wt=np.bincount(inv,weights=np.concatenate(weights)).astype(np.int64)
      print(W,n,len(f),wt.sum())
      if wt.sum()>8000000 or len(f)>2000000:break
for w,k in [(7,12),(8,12),(9,12),(10,12)]:count(w,k)
