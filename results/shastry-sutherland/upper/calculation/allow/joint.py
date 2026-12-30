"""Read the trivalent angular projections once for both theta and lobe prices."""

from functools import lru_cache
import numpy as np
from itertools import product
from fractions import Fraction as F


def fuse_closures(c,bow,dumb,paths):
    """Close the unused port with its vacuum tensor and centered field."""
    paths.raw=lru_cache(maxsize=160)(paths.raw)
    both=lru_cache(maxsize=100)(c.short_loop)
    bow.short_loop=both

    def close(C,P,word,remaining):
        j,=remaining
        ports=tuple(sorted(set(range(4))-{word[0],word[-1]^2}))
        assert len(ports)==2 and j in ports
        e=ports[1-ports.index(j)]
        Y,D,S=both(C,P,word,ports)
        if j!=ports[0]:
            Y,D,S=Y.T,D.T,[x.T for x in S]
        E=C.V.edge
        flat=lambda m,x:(m@x).reshape(-1)
        N=flat(Y,E)
        site=flat(D,E)+flat(Y,C.u[e^2])-C.b[e]*N
        for k,w in enumerate(S):
            if (e,k) in C.msg:
                site+=flat(w,C.msg[e,k])
        return N,site,[flat(x,E) for x in S]
    dumb.short_loop=close
    return both


def emitters(ex,c,gen,cp,lobe,patch):
    # For both orientations use the same angular basis, up to exact signs and reversal.
    for j,k in product(set(ex.JS),repeat=2):
        for s in range(abs(j-k),j+k+1):
            raw=ex.angular_raw(2*j,2*k,2*s)
            for (a,b,m),x in raw.items():
                assert (-1)**b*x==(-1)**(m+2*j-a)*raw[2*j-a,2*k-b,2*s-m]
    print('checked exact reversal phases')
    rows={}
    def collect(X,record):
        if record is None:
            return
        role,legs,op=record
        assert X.m.shape==(121,121,121)
        for axis,j in enumerate(legs):
            if (role=='spin' and axis!=0) or (role=='neighbor' and axis==0):
                continue
            u,z=sorted(set(legs)-{j})
            first=op if role=='neighbor' and legs[0]==u else u
            last=op if role=='neighbor' and legs[0]==z else z
            T=X.m.transpose((legs.index(u),legs.index(z),axis))
            # The output uses the m=0 member of spin 0 or spin 1.
            # An overall sign on the output does not change its norm.
            output=slice(34,55) if role=='spin' else slice(0,13)
            result=[]
            for s,(offset,r) in enumerate(((0,13),(13,21),(76,9))):
                def angular(m,d):
                    t=2*s-m if d else m
                    return slice(offset+r*t,offset+r*(t+1)),(-1)**(m*d)
                blocks=[]
                for m in range(2*s+1):
                    a,p=angular(m,(first^2)//2)
                    b,t=angular(m,last//2)
                    blocks.append((p*t)*T[a,b,output])
                Y=c.Ball(np.stack(blocks)).sum(axis=0)
                M=Y.reshape(-1,Y.m.shape[2])
                gram=M.T@M
                op2=cp.spectral_upper(c.Ball.stack([gram]))[0]
                op1=c.q(lobe.sqrt_upper(c.Ball(op2)))+(2*s+1)*X.r
                result.append(c.ceil_float(op1*c.q(c.RADIALDIM[s])))
            key=(u,z,j,role,op,legs[0] if role=='neighbor' else None)
            assert key not in rows
            rows[key]=np.array(result)
    gen.collect=collect
    patch(gen,'cap_arrays','open_bond=False):','open_bond=False,record=None):')
    patch(gen,'cap_arrays','out = np.zeros((3,)*d)','collect(X,record)\n    out = np.zeros((3,)*d)')
    patch(gen,'local','W = cap_arrays(T.get(legs),Q,O)',
          "W = cap_arrays(T.get(legs),Q,O,record=('ordinary',legs,None))")
    patch(gen,'local',"D = cap_arrays(T.get(legs,'local'),Q,O)",
          "D = cap_arrays(T.get(legs,'local'),Q,O,record=('derivative',legs,None))")
    patch(gen,'local','[cap_arrays(M,Q,O,True) for M in ops]',
          "[cap_arrays(M,Q,O,True,('spin',order,p)) for p,M in enumerate(ops)]")
    patch(gen,'local','caps=cap_arrays(M,Q,O)',"caps=cap_arrays(M,Q,O,record=('neighbor',order,x))")
    def linear(C,paths,T,u,z,j):
        assert u<z and len(rows)==144
        U=rows[u,z,j,'ordinary',None,None]
        D=rows[u,z,j,'derivative',None,None]
        spin=[rows[u,z,j,'spin',p,None] for p in range(4)]
        W=np.asarray([lobe.sqrt_upper(sum(c.Ball(float(b[s]))*float(b[s]) for b in spin))
                      for s in range(3)])
        cycle=[c.q(c.nuclear_upper(M[z,u^2]))*(2*s+1) for s,(M,_,_) in enumerate(paths.B)]
        dual=c.q(C.u[j].frob_upper())
        scal=c.q(c.Ball.stack([C.z[j,i] for i in range(4)]).frob_upper())
        D=np.array([c.ceil_float(c.q(x)+dual*y) for x,y in zip(D,cycle)])
        W=np.array([c.ceil_float(c.q(x)+scal*y) for x,y in zip(W,cycle)])
        L={x:rows[u,z,j,'neighbor',x,u] for x in range(4) if x!=u^2}
        R={x:rows[u,z,j,'neighbor',x,z] for x in range(4) if x!=z^2}
        return U,D,W,L,R
    lobe.linear_caps=linear
    return rows


def compare(original,lobe,C,paths,T):
    # Compare the full set of local emissions at one triple with the original method.
    fresh=lobe.linear_caps(C,paths,T,0,1,2)
    old=original(C,paths,T,0,1,2)
    def pack(t):
        U,D,W,L,R=t
        return np.stack([U,D,W,*L.values(),*R.values()])
    shift=np.max(np.abs(pack(fresh)-pack(old)))
    print('max local emission change',shift,flush=True)
    assert shift<1e-5
