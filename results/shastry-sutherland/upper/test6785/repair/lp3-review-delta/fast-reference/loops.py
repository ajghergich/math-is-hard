"""Cycle contractions of a one-leg canonical plaquette tensor, in floating point."""
from itertools import combinations
import numpy as np
from tree import Tree
from plaquettes import SPINS,H0,G,crossing


class Vertex:
    def __init__(self,m,y):
        self.model,self.y=m,y
        self.x=m.tensor(y)
        self.d=m.d
        r,_=m.params(y)
        self.s=np.sqrt(r[m.channels])
        self.edge=np.diag(self.s).ravel()
        self.P=np.eye(self.d**2)-np.outer(self.edge,self.edge)
        self.w=np.outer(1/np.sqrt(self.s),1/np.sqrt(self.s)).ravel()
        self.Id=np.eye(16)
        self.ts={}
        self.norm={}
        self.energy={}
        self.checks=[]

    def value(self,legs,op=None):
        """Keep the selected double-layer legs. Close the rest by tree vectors."""
        n=len(legs)
        if op is None:
            op=self.Id
        key=(tuple(legs),op.tobytes())
        if key in self.ts:
            return self.ts[key]
        d=self.d
        A=self.x.transpose([j+1 for j in legs]+[0]+[j+1 for j in range(4) if j not in legs])
        A=A.reshape(d**n,16,-1)
        B=(op@A).reshape(d**n,-1)
        T=(B@A.reshape(d**n,-1).T).reshape([d]*(2*n)).transpose(
            [q for i in range(n) for q in (i,i+n)]).reshape([d*d]*n)
        for i in range(n):
            T*=self.w.reshape([1]*i+[-1]+[1]*(n-i-1))
        if n<3:
            self.ts[key]=T
        return T

    def operator(self,i):
        return np.diag(SPINS[i])

    def cycle(self,jobs):
        a=np.eye(self.d**2)
        for legs,M in jobs:
            a=a@self.value(legs,M)
        return np.trace(a)

    def square(self,g=G):
        # Counterclockwise paths SW, SE, NE, NW.
        nodes=((3,2),(0,3),(1,0),(2,1))
        def place(obs):
            return self.cycle([(legs,obs.get(i)) for i,legs in enumerate(nodes)])
        def added(k):
            rest=np.eye(self.d**2)
            for j in range(1,4):
                rest=rest@self.value(nodes[(j+k)%4])
            return rest
        norm=place({})
        on=float(self.value((),H0))
        onsite=sum(place({i:H0})/norm-on for i in range(4))
        internal=np.zeros(2)
        external=np.zeros(2)
        base=np.zeros(2)
        directions=((0,1,0),(1,2,1),(3,2,0),(0,3,1))
        Z=[self.operator(i) for i in range(4)]
        for t in range(2):
            M=crossing(g,t)
            for a,b in zip(*np.nonzero(M)):
                a0=self.value([t+2],Z[a]);b0=self.value([t],Z[b])
                z=a0@b0
                base[t]+=3*M[a,b]*z
                for i,j,q in directions:
                    if q!=t:
                        continue
                    internal[t]+=3*M[a,b]*(place({i:Z[a],j:Z[b]})/norm-z)
                    for k,e,o,left in ((i,t,Z[b],a0),(j,t+2,Z[a],b0)):
                        T=self.value((*nodes[k],e),o)
                        forced=np.tensordot(T,left,axes=([2],[0]))
                        external[t]+=3*M[a,b]*(np.trace(forced@added(k))/norm-z)
        E=g*on+sum(base)
        de=g*onsite+sum(internal)+sum(external)
        return np.array([norm,on,onsite,*base,*internal,*external,E/4,de/4])

    def response(self):
        for i,j in combinations(range(4),2):
            M=self.value((i,j))
            x=self.edge
            res=max(np.linalg.norm(M@x-x),np.linalg.norm(x@M-x))
            B=self.P@M@self.P
            s=np.linalg.svd(B,compute_uv=False)
            print("pair",i,j,"canonical",round(res,10),"operator",round(s[0],8),
                  "frobenius",round(np.linalg.norm(s),8),"leading",s[:12].round(5))
        T=self.value((0,1,2))
        for i in range(3):
            T=np.moveaxis(np.tensordot(self.P,T,axes=([1],[i])),0,i)
        print("three-leg centered F",np.linalg.norm(T))
        for i in range(3):
            sv=np.linalg.svd(np.moveaxis(T,i,0).reshape(self.d**2,-1),compute_uv=False)
            print("three-leg centered",i,"to rest",sv[:8])
        for w,h in [(1,1),(2,1),(2,2),(3,1),(3,2),(4,1),(4,2)]:
            seq=[(3,2)]+[(0,2)]*(w-1)+[(0,3)]+[(1,3)]*(h-1)+[(1,0)]+[(2,0)]*(w-1)+[(2,1)]+[(3,1)]*(h-1)
            print("rectangle",w,h,"norm weight",self.cycle([(p,None) for p in seq])-1)
        print("norm, site, dsite, bases, internal, external, tree energy, square correction")
        v=self.square(G)
        print(v)
        w=self.square(G+.01)
        print("tree plus square estimate",v[-2:].sum(),"cross",G+.01*(-.375-v[-2:].sum())/(w-v)[-2:].sum())


if __name__=='__main__':
    import sys
    y=np.load(sys.argv[1])
    f=int(sys.argv[2]) if len(sys.argv)>2 else 2
    V=Vertex(Tree(f),y)
    V.response()
