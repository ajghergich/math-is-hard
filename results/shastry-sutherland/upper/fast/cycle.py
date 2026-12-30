"""First variation of a tree with one closed path, with all external tree tails."""
import numpy as np
from loops import Vertex
from general import General
from plaquettes import H0,SPINS,G,crossing


class Cavity(Vertex):
    def __init__(self,m,y):
        super().__init__(m,y)
        self.z=np.stack([np.diag(x) for x in SPINS])
        self.one=np.array([[self.value((e,),Z) for Z in self.z] for e in range(4)])
        self.base=float(self.value((),H0))
        self.raw={}; self.center={}
        self.ex={}

    def edgeJ(self,g,e):
        J=crossing(g,e%2)
        return (J if e>=2 else J.T)*3

    def two(self,i,j):
        ij=(i,j)
        if ij not in self.raw:
            self.raw[ij]=np.array([self.value(ij,Z) for Z in self.z])
        return self.raw[ij]

    def base_energy(self,g):
        return g*self.base+sum(np.sum(self.edgeJ(g,e)*
                                      (self.one[e]@self.one[e^2].T)) for e in (2,3))

    def responses(self,g):
        s=self.edge
        n=len(s)
        M=np.eye(4*n)
        H=np.zeros((4,n))
        self.msg={}
        for e in range(4):
            self.msg[e]=self.edgeJ(g,e)@self.one[e^2]
        for i in range(4):
            H[i]=g*self.value((i,),H0)
            for j in range(4):
                if i==j: continue
                H[i]+=np.einsum('kij,kj->i',self.two(i,j),self.msg[j],optimize=True)
                M[i*n:(i+1)*n,(j^2)*n:((j^2)+1)*n] -= self.P@self.value((i,j))@self.P
            H[i]-=s*(H[i]@s)
        dm=np.linalg.solve(M,H.ravel()).reshape(4,n)
        return dm

    def dressed(self,ij,dm):
        """Apply observed and unobserved insertions on both remaining incident trees."""
        d=self.d
        i,j=ij
        a,b=[e for e in range(4) if e!=i and e!=j]
        X=self.x.transpose(0,1+a,1+b,1+i,1+j).reshape(16,d,d,d*d)
        def f(e):
            return ((self.msg[e].T@SPINS).T+dm[e^2]) * self.w
        A=f(a).reshape(16,d,d)
        B=f(b).reshape(16,d,d)
        L=(A@X.reshape(16,d,d**3)).reshape(X.shape)+(B[:,None,:,:]@X)
        value=L.reshape(-1,d*d).T@X.reshape(-1,d*d)
        return (value.reshape([d]*4).transpose(0,2,1,3).reshape(d*d,d*d)
                *self.w[:,None]*self.w)

    def terms(self,g):
        dm=self.responses(g)
        self.edges={}
        b0=g*self.base
        for e in range(4):
            self.edges[e]=np.sum(self.one[e]*self.msg[e])
        self.B=b0+.5*sum(self.edges.values())
        self.local={}
        for i,j in ((3,2),(0,3),(1,0),(2,1),(0,2),(1,3),(2,0),(3,1),
                    (0,1),(3,0),(2,3),(1,2)):
            T=self.value((i,j))
            correction=b0+sum(self.edges.values())-self.edges[i]-self.edges[j]
            self.local[(i,j)]=g*self.value((i,j),H0)+self.dressed((i,j),dm)-correction*T
        print("g",g,"base energy",self.B,"external norm",np.linalg.norm(dm),
              "check",max(abs(self.edge@v@self.edge) for v in self.local.values()),flush=True)
        return dm

    def trace_cycle(self,g,seq):
        d=self.d**2
        n=len(seq)
        A=[self.value(p) for p in seq]
        assert all(seq[(i+1)%n][0]==(seq[i][1]^2) for i in range(n))
        U=np.eye(d)
        for X in A:
            U=U@X
        norm=np.trace(U)
        de,loc=0.,0.
        for k,(i,j) in enumerate(seq):
            ii,jj=seq[(k+1)%n]
            K=np.eye(d)
            for u in range(2,n):
                K=K@A[(k+u)%n]
            local=self.local[(i,j)]
            loc+=np.sum((local@A[(k+1)%n])*K.T)
            fields=self.edgeJ(g,j)
            M=0.
            for a,b in zip(*np.nonzero(fields)):
                M=M+fields[a,b]*(self.two(i,j)[a]@self.two(ii,jj)[b])
            de+=np.sum(M*K.T)-norm*self.edges[j]
        return np.array([norm-1,loc,de,(de+loc)/norm])


def sequence(dirs):
    return [(dirs[j-1]^2,t) for j,t in enumerate(dirs)]


def rectangle(w,h):
    return sequence([2]*w+[3]*h+[0]*w+[1]*h)


def contribution(v,g,largest=3):
    v.terms(g)
    print("norm-1, site-plus-exterior, internal, total correction")
    E=[v.B]
    for n in range(2,largest+1):
        corr=0.
        for h in range(1,n//2+1):
            w=n-h
            x=v.trace_cycle(g,rectangle(w,h))
            print("rect",w,h,x,flush=True)
            corr+=(2 if w!=h else 1)*x[-1]
        if n==4:
            x=v.trace_cycle(g,sequence([2,2,3,0,3,0,1,1]))
            print("L",x)
            corr+=4*x[-1]
        E.append(corr)
    return np.array(E)


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('file')
    p.add_argument('js')
    p.add_argument('--n',type=int,default=4)
    a=p.parse_args()
    m=General(tuple(map(int,a.js)),freeze=True)
    y=np.load(a.file)
    v=Cavity(m,y)
    # Keep only the local tensor and channel labels.
    v.model=None
    del m
    print("canonical",max(np.linalg.norm(v.value((k,))-v.edge) for k in range(4)))
    base=contribution(v,G,a.n)
    trial=contribution(v,G+.01,a.n)
    for n in range(len(base)):
        E=base[:n+1].sum()
        F=trial[:n+1].sum()
        print('one-cycle diagnostic through',2*(n+1) if n else 0,
              'energy/spin',E/4,'crossing',G+.01*(-1.5-E)/(F-E))
