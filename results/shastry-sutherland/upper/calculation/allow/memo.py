"""Reuse equal interval expressions within one fixed ket and coupling."""
from functools import lru_cache

def install(local,cycle,branch):
    # A permutation of the exposed legs only transposes the result.
    value=local.Local.value
    site=local.Cavity.site_raw
    tensors={}
    marked={}
    def first(V,legs=(),operator=None,fields=None):
        if fields or len(legs)!=3 or operator=='H':
            return value(V,legs,operator,fields)
        key=tuple(sorted(legs))
        ident=(V.state_sha256,key,operator)
        if ident not in tensors:
            tensors[ident]=value(V,key,operator)
        return tensors[ident].transpose(tuple(key.index(i) for i in legs))
    def second(C,legs,fields=None):
        if fields or len(legs)!=3:
            return site(C,legs,fields)
        key=tuple(sorted(legs))
        ident=(C.V.state_sha256,local.G,key)
        if ident not in marked:
            marked[ident]=site(C,key)
        return marked[ident].transpose(tuple(key.index(i) for i in legs))
    local.Local.value=first
    local.Cavity.site_raw=second
    # The deletion order is lexicographic. Only prior members of V can
    # remove a square. Each square has at most three earlier corners.
    original=cycle.square_bins
    import numpy as np
    def fast(V):
        seen=set()
        bins=[0]*4
        for x,y in V:
            left=(x-1,y) in seen
            below=(x,y-1) in seen
            k=1+(not below)
            if not left:
                k+=(x-1,y+1) not in seen
                k+=not below and (x-1,y-1) not in seen
            bins[k-1]+=1
            seen.add((x,y))
        return np.array(bins)
    for n in range(4,13,2):
        for labels,points in cycle.polygons(n):
            assert np.array_equal(fast(points),original(points))
    cycle.square_bins=fast
    branch.square_bins=fast
    return tensors,marked

def polygon_batch(cycle):
    """Bound the errors of the polygon traces at the computed transfer norms."""
    import numpy as np
    from fractions import Fraction as F
    from ball import Ball,enclosing_norm_radius,up
    original=cycle.polygon_values
    tested=set()
    cache={}
    def rates(blocks,n):
        key=(id(blocks),n)
        if key in cache:
            old,s=cache[key]
            assert old is blocks
            return s
        s=[]
        for M,D in blocks:
            x=[M[i,j] for i in range(4) for j in range(4)]
            y=list(D.values())
            h=M.m.shape[-1]
            assert h<=21
            a,b=(F.from_float(float(max(z.frob_upper() for z in m))) for m in [x,y])
            u,v=(F.from_float(float(max(enclosing_norm_radius(z) for z in m))) for m in [x,y])
            assert 0<a<1 and 0<b<1
            e=F(1,2**40)
            w=5*(n*u*a**(n-1)+2*n*e*a**n)+F(1,10**180)
            d=5*((n-2)*u*b*a**(n-3)+v*a**(n-2)+2*n*e*b*a**(n-2))+F(1,10**180)
            rates=(up(float(w)),up(float(d)))
            assert F.from_float(float(rates[0]))>=w and F.from_float(float(rates[1]))>=d
            s.append(rates)
        cache[key]=(blocks,s)
        return s
    def product(labels,blocks):
        N,n=labels.shape
        if n<10 or N<=1:
            return original(labels,blocks)
        assert 8<=n<=18
        w,d=Ball(np.zeros(N)),Ball(np.zeros(N))
        for k,((M,D),(rw,rd)) in enumerate(zip(blocks,rates(blocks,n))):
            h=M.m.shape[-1]
            Y=np.zeros((4,4,4,h,h))
            for p,o in D.items():
                Y[p]=o.m
            m=[M.m[labels[:,i],labels[:,(i+1)%n]] for i in range(n)]
            pre=[m[0]]
            for j in range(1,n):
                pre.append(pre[-1]@m[j])
            w+=Ball(np.trace(pre[-1],axis1=1,axis2=2),rw)*(2*k+1)
            wrap=m[1]
            for j in range(2,n-1):
                wrap=wrap@m[j]
            last=Y[labels[:,n-1],labels[:,0],labels[:,1]]
            der=Ball(np.trace(last@wrap,axis1=1,axis2=2),rd)
            tail=None
            for j in range(n-2,-1,-1):
                mid=Y[labels[:,j],labels[:,j+1],labels[:,(j+2)%n]]
                part=mid if j==0 else pre[j-1]@mid
                if tail is not None:
                    part=part@tail
                der+=Ball(np.trace(part,axis1=1,axis2=2),rd)
                tail=m[j+1] if tail is None else m[j+1]@tail
            d+=der*(2*k+1)
        if n not in tested:
            tested.add(n)
            # Compare the two evaluations on the first three polygons.
            for new,old in zip([w,d],original(labels[:3],blocks)):
                lo,hi=(new[:3]-old).endpoints()
                assert np.all((lo<=0)&(hi>=0))
            print('Transfer trace comparison',n,'radii',w.r.max(),d.r.max(),flush=True)
        return w,d
    cycle.polygon_values=product
