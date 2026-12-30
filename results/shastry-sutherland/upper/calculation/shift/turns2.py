"""Switch the sweep when no group or horizontal edge crosses the current cut."""
import inspect,sys,hashlib,argparse,json
from pathlib import Path
from fractions import Fraction as Q
from types import SimpleNamespace
import numpy as np
R=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def fin_dag(B,n,root,mask,Z,can,cap):
  # F[k,s] is the least prefix cost at frontier s using direction k next.
  assert B<=8000 and n<=17 and can.shape==(B,n)
  assert np.max(np.abs(Z))<1<<20
  order=np.argsort(root,kind='stable').astype(np.int32)
  ptr=np.r_[np.int32(0),np.cumsum(np.bincount(root,minlength=B*n),dtype=np.int32)]
  layers=[]
  switches=[]
  q=np.arange(B,dtype=np.int32)<<n
  F=np.zeros((2,B),np.int32)
  Z=np.vstack((Z,np.zeros((1,2),np.int32))).T.copy()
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
    for k in range(2):np.minimum.at(G[k],dest,F[k,u]+Z[k,j])
    # A switch requires an empty remaining block mask and no horizontal exit.
    h=n-1-i
    ix=np.flatnonzero((q&((1<<h)-1))==0)
    ix=ix[can[q[ix]>>h,i]]
    G[:,ix]=np.minimum(G[0,ix],G[1,ix])
    switches.append(ix)
    layers.append((F,u,j,dest))
    F=G
  assert np.array_equal(q,np.arange(B))
  if not cap:
    # The terminal direction is free for a closed finite drawing.
    outside=np.full_like(Z,1<<26)
    backward=np.zeros((2,B),np.int32)
    for (A,u,j,dest),ix in zip(reversed(layers),reversed(switches)):
      backward[:,ix]=np.minimum(backward[0,ix],backward[1,ix])
      S=np.full_like(A,1<<26)
      for k in range(2):
        d=backward[k,dest]
        np.minimum.at(outside[k],j,A[k,u]+d)
        np.minimum.at(S[k],u,d+Z[k,j])
      backward=S
    assert np.array_equal(F.min(0),backward.min(0))
    return outside[:,:-1].T,F.T,layers,None
  # Keep a prescribed terminal orientation t for an end of a longer drawing.
  # H[k,j,t] excludes the price of the selected arc j in its direction k.
  H=np.full((2,len(Z[0]),2),1<<26,np.int32)
  for t in range(2):
    backward=np.full((2,B),1<<26,np.int32)
    backward[t]=0
    for (A,u,j,dest),ix in zip(reversed(layers),reversed(switches)):
      backward[:,ix]=np.minimum(backward[0,ix],backward[1,ix])
      S=np.full_like(A,1<<26)
      for k in range(2):
        d=backward[k,dest]
        np.minimum.at(H[k,:,t],j,A[k,u]+d)
        np.minimum.at(S[k],u,d+Z[k,j])
      backward=S
    assert np.array_equal(F[t],backward.min(0))
  H=H[:,:-1]
  aligned=np.column_stack((H[0,:,0],H[1,:,1]))
  return aligned,F.T,layers,H

def adapt(code,enabled=True):
    a=code.index("def fin_dag(")
    b=code.index("def fin_mark(",a)
    old=code[a:b]
    assert old.count("layers.append((F,u,j,dest))")==1
    code=code[:a]+inspect.getsource(fin_dag)+code[b:]
    ins="""  can=(v.reshape(B,n)&(8 if tr else 4))==0
  if not extra_info:assert can[:,-1].all()
  XXX
  outside,normal,layers,Hcost=fin_dag(B,n,root,tiles,Z,can,bool(extra_info))
  def joined(positions,prices):
    # Fix the orientation of the inserted arc before optimizing the exterior.
    return np.minimum(Hcost[0,positions]+prices[:,0,None],
                      Hcost[1,positions]+prices[:,1,None])"""
    sub=[
      ("  outside,normal,layers=fin_dag(B,n,root,tiles,Z)",ins.replace("XXX","" if enabled else "can[:]=False")),
      ("marked=gm(outside[:L]+g[idx,2:])","marked=gm(joined(slice(None,L),g[idx,2:]))"),
      ("seam=gm(outside[N:N+E]+link[D])","seam=gm(joined(slice(N,N+E),link[D]))"),
      ("r0=gm(outside[N:N+E]+common)","r0=gm(joined(slice(N,N+E),common))"),
      ("gm(outside[L:]+rate)","gm(joined(slice(L,None),rate))")]
    for k,v in sub:
        assert code.count(k)==1,k
        code=code.replace(k,v)
    return code

def tests():
    def run(Z,mask,root,can,caps=False):
        a=np.array(can,bool).reshape(1,-1)
        return fin_dag(1,len(can),np.array(root,np.int32),np.array(mask,np.int32),
                       np.array(Z,np.int32),a,caps)
    z=[[-5,-1],[-1,-5]]
    # An empty mask alone cannot authorize a turn across a horizontal edge.
    good=run(z,[1,2],[0,1],[True,True])
    bad=run(z,[1,2],[0,1],[False,True])
    assert good[1].tolist()==[[-10,-10]] and bad[1].tolist()==[[-6,-6]]
    # A group with an unvisited member must block the switch.
    z=[[0,0],[0,0],[-1,-5],[-5,-1]]
    a=run(z,[1,2,4,3],[0,1,2,0],[True,False,True])
    assert a[1].tolist()==[[-6,-6]]
    # Keep the last arc prescribed. A mismatch on the first arc can help.
    d=run(z[:1]+[[-1,-5]],[1,2],[0,1],[True,False],True)
    assert d[1].tolist()==[[-1,-5]]
    assert d[3][0,0,1]==-5 and d[3][0,1,1]>1<<24
    print("PASS toy switches, horizontal crossing, spanning group and prescribed terminal")

def share_preparation(e,*peers):
    # fin_prepare writes these two arrays into its own execution namespace.
    # All three controls use the same prepared tab, including these arrays.
    assert "forbidden" in e and "nugrid" in e
    for peer in peers:
        assert not peer["omit"] and not e["omit"]
        peer.update(forbidden=e["forbidden"],nugrid=e["nugrid"])
        for f,k in (("fin_price","forbidden"),("nucost","nugrid")):
            assert peer[f].__globals__[k] is e[k]

def finite(a,s):
    import census as c
    assert c.A==s if hasattr(c,'A') else Path(c.__file__).resolve()==s/'census.py'
    src=c.code
    c.code=adapt(src,not a.disable)
    e=c.environment()
    rows=c.read(a.table)
    c.witness(rows,e["fin_data"]())
    tab=e["fin_prepare"](rows)
    if a.check:
        c.code=src
        legacy=c.environment()
        c.code=adapt(src,False)
        unchanged=c.environment()
        share_preparation(e,unchanged,legacy)
        c.code=adapt(src,not a.disable)
    parts={}
    ref=json.loads(a.ref.read_text())
    assert c.hashfile(a.table)==ref["data_sha"] and Q(ref["b"])==c.BETA
    print("finite source",hashlib.sha256(c.code.encode()).hexdigest(),"reference",a.ref,sha(a.ref))
    for w in range(a.lo,a.hi+1):
        if 2*w>a.ceiling-2:continue
        acc=[[0,0,0] for i in range(a.ceiling-11)]
        checked=0
        for n,M in e['fin_graphs'](w,a.ceiling):
            c.check_graph(M[0],n)
            c.check_graph(M[-1],n)
            for tr in range(1+(w!=M.shape[1])):
                u,v=e['fin_price'](M,tr,tab)
                if a.check and checked<4:
                    cu,cv=unchanged['fin_price'](M,tr,tab)
                    bu,bv=legacy['fin_price'](M,tr,tab)
                    assert np.array_equal(cu,bu) and np.array_equal(cv,bv)
                    assert np.all(u<=bu) and np.all(v<=bv)
                    checked+=1
                if a.both:
                    T=M.transpose(0,2,1)
                    T=((T&5)<<1)|((T&10)>>1)
                    p,q=e['fin_price'](T,not tr,tab)
                    u=np.minimum(u,p);v=np.minimum(v,q)
                x,y=c.two_sums(u,v)
                z=acc[n-12]
                z[0]+=len(M);z[1]+=x;z[2]+=y
        old=ref['parts'][str(w)][:len(acc)]
        assert all(k==n and u<=x and v<=y for (k,x,y),(n,u,v) in zip(old,acc))
        if a.disable:assert acc==old
        print("width",w,"n up to",a.ceiling,"checked",checked,"old",c.micro(*c.evaluate(old)),"new",c.micro(*c.evaluate(acc)),flush=True)
        parts[w]=acc
    pre=[sum(x) for x in zip(*(c.evaluate(ref["parts"][str(w)][:len(parts[w])]) for w in parts))]
    post=[sum(x) for x in zip(*(c.evaluate(h) for h in parts.values()))]
    c.note("turn totals",c.micro(*pre),"to",c.micro(*post),"saving",c.micro(*(x-y for x,y in zip(pre,post))))
    if a.save:
        for w,t in parts.items():ref["parts"][str(w)][:len(t)]=t
        c.verify(c.combine(ref["parts"]))
        ref["turns"]=dict(lo=a.lo,hi=a.hi,through=a.ceiling,both=a.both,
                          source=sha(Path(__file__)),original=sha(a.ref),disabled=a.disable)
        with a.save.open("x") as f:json.dump(ref,f,separators=(",",":"))
        print("saved",a.save,sha(a.save))

def narrow_part(a,s):
    sys.path.insert(0,str(R/"aggregate"))
    import half
    a.coarse=False
    h=half.build(a)
    assert Path(h.__file__).resolve()==s/'shortside.py'
    h.code=adapt(h.code,not a.disable)
    # Mark the adapted source for merge. Both halves must use the same code.
    print("turn source",hashlib.sha256(h.code.encode()).hexdigest(),"disabled",a.disable,"module",sha(Path(__file__)))
    h.run(a)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("case")
    p.add_argument("--disable",action="store_true")
    q=p.add_subparsers(dest="mode",required=True)
    f=q.add_parser("finite")
    f.add_argument("table",type=Path)
    f.add_argument("ref",type=Path)
    f.add_argument("--ceiling",type=int,choices=range(12,18),default=14)
    f.add_argument("--lo",type=int,default=2)
    f.add_argument("--hi",type=int,default=7)
    f.add_argument("--check",action="store_true")
    f.add_argument("--both",action="store_true")
    f.add_argument("--save",type=Path)
    z=q.add_parser("part")
    z.add_argument("axis",type=int,choices=(0,1))
    z.add_argument("table")
    z.add_argument("special")
    z.add_argument("--spans",nargs="+",default=["5","6","7","8","9","10","12","15"])
    z.add_argument("--save",type=Path)
    a=p.parse_args()
    assert __debug__
    s=R/a.case
    assert s.is_dir() and s.parent==R
    sys.path.insert(0,str(s))
    tests()
    print("price check",a.case,sha(Path(a.table)),"worker",sha(Path(__file__)),vars(a))
    if a.mode=="finite":
        assert 2<=a.lo<=a.hi<=7
        finite(a,s)
    else:
        a.end=12;a.join=11
        narrow_part(a,s)

if __name__=="__main__":main()
