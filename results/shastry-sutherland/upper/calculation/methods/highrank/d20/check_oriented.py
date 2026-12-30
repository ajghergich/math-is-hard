"""Audit changed internal orientations by exhaustive fragment orders."""
from pathlib import Path
from types import FunctionType
from itertools import permutations
from functools import lru_cache
import argparse,re,math,sys
import audit,check_patch
from audit import ROOT,BAD,S,shape,near
from light import HARD

class Rotated(audit.Audit):
    def verify(self,i,s,closed=None):
        k,ms=self.sig[i]
        if closed is not None:ms=closed
        points=shape(k,ms)
        n=len(points)
        house=tuple(range(n))
        window=(0,1) if s==0 else (0,3)
        allwires=[]
        joints={}
        for u,m in enumerate(ms):
            for d in range(4):
                if m&(1<<d):
                    p=near(points[u],d)
                    v=points.index(p) if p in points else None
                    allwires.append((u,d,v))
                    if v is not None:
                        assert ms[v]&(1<<(d^2))
                        if d>=2:joints[tuple(sorted((u,v)))]=self.edge[m,ms[v],d-2]
        blocks={}
        def add(label,positions):
            ix=tuple(sorted(positions))
            assert ix not in blocks
            local={(positions[x],d):t for (x,d),t in self.port[label].items()}
            blocks[ix]=(self.group[label],local)
        for u,m in enumerate(ms):add(self.site[m],[u])
        for edge,price in joints.items():blocks[edge]=(price,{})
        for idx,p,u in self.pattern:
            if len(p)>=n:continue
            for x0,y0 in points:
                row=[(x0+x-p[0][0],y0+y-p[0][1]) for x,y in p]
                if all(x in points for x in row):
                    positions=[points.index(x) for x in row]
                    if tuple(ms[a] for a in positions)==u:add(idx,positions)
        front={f:[(x,d,y) for x,d,y in allwires if x in f and y not in f] for f in blocks}
        @lru_cache(None)
        def classes(f,left,observer):
            endpoints=[(u,d,v) for u,d,v in front[f] if (u,d)!=observer]
            target={h for h,(_,d,v) in enumerate(endpoints) if (v in left if v is not None else d in window)}
            whole=set(range(len(endpoints)))
            result=[]
            for a,subset in enumerate(((0,1),(0,3))):
                source={h for h,(_,d,v) in enumerate(endpoints) if d in subset}
                if not source or source==whole or source==target or source==whole-target:result.append(a)
            return result
        def partitions(rem):
            if not rem:
                yield ()
                return
            q=min(rem)
            for f in blocks:
                if q in f and rem.issuperset(f):
                    for t in partitions(rem.difference(f)):
                        yield (f,)+t
        ordinary=None
        inner={};cross={};exposure={}
        def take(t,k,v):t[k]=min(t.get(k,v),v)
        covers=list(partitions(set(house)))
        for part in covers:
            unit=S**(n-len(part))
            for word in permutations(part):
                left=frozenset()
                stages=[]
                missing=0
                full=unit
                for f in word:
                    bits=classes(f,left,None)
                    v=min((blocks[f][0][a] for a in bits),default=0)
                    missing+=int(v==0)
                    if missing>1:break
                    full*=v or 1
                    stages.append((f,left,bits,v))
                    left=left.union(f)
                if missing>1:continue
                if not missing:ordinary=full if ordinary is None else min(ordinary,full)
                if closed is not None:continue
                for f,before,bits,v in stages:
                    if missing and v:continue
                    outside=full//(v or 1)
                    bounds,local=blocks[f]
                    for a in bits:
                        take(inner,f,outside*bounds[a-2])
                        if f in joints:take(cross,f,outside*bounds[a+2])
                        for label,data in local.items():
                            if label not in self.port[i]:continue
                            for h in range(4,12,2):
                                if data[h+a]!=BAD:take(exposure,(label,h),outside*data[h+a])
                    for label,data in local.items():
                        if label not in self.port[i]:continue
                        for a in classes(f,before,label):take(exposure,(label,2),outside*data[2+a])
        denom=S**(n-1)
        assert ordinary is not None
        if closed is not None:return ordinary
        if i in self.partial:ordinary=min(ordinary,denom*self.partial[i]['ordinary'][s])
        assert self.group[i][s]*denom>=ordinary,('ordinary',i,s)
        assert set(joints)==set(cross)
        def combined(p):
            return sum(inner[f] for f in p)+sum(x for (u,v),x in cross.items() if all(u not in f or v not in f for f in p))
        minimum=min(combined(p) for p in covers if all(f in inner for f in p))
        assert self.group[i][s+2]*denom>=minimum,('derivative',i,s)
        for pt,prices in self.port[i].items():
            x,d=pt
            dropped=list(ms);dropped[x]^=1<<d
            if dropped[x].bit_count()>1 and tuple(dropped) not in self.ids:
                assert prices[s]*denom>=self.verify(i,s,tuple(dropped)),('closed',i,pt,s)
            if i in self.partial:
                row,=[r for r in self.partial[i]['ports'] if tuple(r[:2])==pt]
                v=row[2]
                assert prices[:2]==(v if type(v)==list else self.group[v][:2])
                take(exposure,(pt,2),row[3+s]*denom)
            for h in range(2,12,2):
                if (pt,h) in exposure:
                    assert prices[h+s]<BAD and prices[h+s]*denom>=exposure[pt,h],('port',i,pt,h,s)
                else:assert prices[h+s]==BAD
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('label')
    p.add_argument('--demo',action='store_true')
    p.add_argument('--folder',default='oriented')
    p.add_argument('--measured',nargs='+',default=['controls.jsonl','light.jsonl'])
    p.add_argument('--partial',nargs='*',default=['or.jsonl'])
    x=p.parse_args()
    assert all(re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*',v) for v in (x.label,x.folder,*x.measured,*x.partial))
    if x.demo:
        assert x.label=='j15'
        f=ROOT/'oriented-j15/minimum-fit.json'
        assert audit.digest(f)=='1a7cf75b2bc61d6341eb0ebe0dfe748ae6f798dc999b7e81b75ac9fc6a25a2d2'
        t=Rotated(audit.load(f))
        t.partial={}
        t.run(set(range(489))-set(HARD))
    else:
        old=check_patch.verify
        call=FunctionType(old.__code__,dict(old.__globals__,extend=lambda:Rotated))
        call(x.label,x.folder,x.measured,x.partial)
