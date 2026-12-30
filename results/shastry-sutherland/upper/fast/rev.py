"""Small reverse pass for the tensor fitting program."""
import numpy as np


class Node:
    __array_priority__ = 10000

    def __init__(self,x,*args):
        self.x = np.asarray(x)
        self.edges = [(a,b) for a,b in args if isinstance(a,Node)]
        self.shape = self.x.shape
        self.dx = None

    def backward(self):
        order = []
        used = set()
        def visit(v):
            if v in used:
                return
            used.add(v)
            for p,f in v.edges:
                visit(p)
            order.append(v)
        visit(self)
        del visit
        self.dx = np.ones_like(self.x)
        for v in reversed(order):
            if v.dx is None:
                continue
            for p,f in v.edges:
                adj = f(v.dx)
                p.dx = adj if p.dx is None else p.dx+adj
            if v.edges:
                v.dx = None

    def shape_to(self, *sizes):
        return Node(self.x.reshape(*sizes),(self,lambda dx: dx.reshape(self.shape)))

    def flat(self):
        return self.shape_to(-1)

    def perm(self,*p):
        inv = tuple(np.argsort(p))
        return Node(self.x.transpose(p),(self,lambda dx: dx.transpose(inv)))

    @property
    def T(self):
        assert len(self.shape)==2
        return self.perm(1,0)

    def __matmul__(self,b):
        x,y = self.x,val(b)
        assert x.ndim>=2 and y.ndim>=2
        return Node(x@y,(self,lambda dx: uncast(dx@y.swapaxes(-1,-2),x.shape)),
                    (b,lambda dx: uncast(x.swapaxes(-1,-2)@dx,y.shape)))

    def __rmatmul__(self,a):
        return Node(a@self.x,(self,lambda dx: uncast(a.swapaxes(-1,-2)@dx,self.shape)))

    def __add__(self,b):
        y = val(b)
        return Node(self.x+y,(self,lambda dx: uncast(dx,self.shape)),(b,lambda dx: uncast(dx,y.shape)))

    def __radd__(self,b):
        return self+b

    def __mul__(self,b):
        y = val(b)
        return Node(self.x*y,(self,lambda dx: uncast(dx*y,self.shape)),(b,lambda dx: uncast(dx*self.x,y.shape)))

    def __rmul__(self,b):
        return self*b

    def sum(self):
        return Node(self.x.sum(),(self,lambda dx: np.broadcast_to(dx,self.shape)))

    def get(self,idx):
        """Select distinct coordinates."""
        def rev(dx):
            d = np.zeros_like(self.x)
            d[idx] = dx
            return d
        return Node(self.x[idx],(self,rev))

    def const_left(self,M):
        return Node(M@self.x,(self,lambda dx:M.T@dx))


def val(x):
    return x.x if isinstance(x,Node) else np.asarray(x)


def uncast(v,shape):
    if v.shape==shape:
        return v
    while v.ndim>len(shape):
        v = v.sum(axis=0)
    for k,t in enumerate(shape):
        if t==1 and v.shape[k]!=1:
            v = v.sum(axis=k,keepdims=True)
    return v


def cat(nodes,axis=0):
    x = np.concatenate([v.x for v in nodes],axis=axis)
    p = 0
    links=[]
    for v in nodes:
        q = p+v.shape[axis]
        sel = (slice(None),)*axis+(slice(p,q),)
        links.append((v,lambda d,s=sel:d[s]))
        p = q
    return Node(x,*links)


def station(M,t,r):
    """Solve (I-M+r t^T)x=r with t^T x=1 when M is trace preserving."""
    B = np.eye(len(t)) + np.outer(r,t)-M.x
    x = np.linalg.solve(B,r)
    return Node(x,(M,lambda dx: np.outer(np.linalg.solve(B.T,dx),x)))


def kron(A,B):
    a,b=A.shape
    c,d=B.shape
    return (A.shape_to(a,1,b,1)*B.shape_to(1,c,1,d)).shape_to(a*c,b*d)
