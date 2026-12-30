"""Spin-resolved outward spatial bounds for LP3 theta graphs."""
import argparse
from fractions import Fraction as F
from itertools import combinations, permutations, product
import json
from pathlib import Path

import numpy as np

from common import (A, Ball, DIR, LAMBDA, STATE, ceil_float, field, fv,
                    iprod, link_entries, moments, outer, path_tables, pin_model,
                    q, read_paths, require)
from ball import positive_add as pa, positive_mul as pm, upper_sum
from certify_sparse import arm
from frobenius import Triples, World, norm
from local_checker import P
from certified_cycles import spin_basis


SPINS = tuple((i,j,k) for i,j,k in product(range(3),repeat=3) if abs(i-j)<=k<=i+j)
SP = np.asarray(SPINS)
BLOCKS = (slice(0,13),slice(13,76),slice(76,121))


def maxperm(X):
    return np.maximum.reduce([X.transpose(p) for p in permutations(range(3))])


def cap_transform(C):
    B = []
    for s in range(3):
        o = spin_basis(s)[0]
        B.extend(o[k] for k in range(2*s+1))
    all_basis = Ball(np.concatenate([a.m for a in B],axis=1),
                     np.concatenate([a.r for a in B],axis=1))
    return World.from_ball(all_basis.T),World.from_ball((C.V.Q @ all_basis).T)


def cap_arrays(X, Q, O, open_bond=False):
    d = X.m.ndim
    for j in range(d):
        X = X.axis(O if open_bond and j==0 else Q,j,F(1))
    out = np.zeros((3,)*d)
    for s in product(range(3),repeat=d):
        m = X.m[tuple(BLOCKS[t] for t in s)]
        out[s] = ceil_float(norm(m)+X.r)
    return out


def local(legs):
    C = pin_model()
    T = Triples(C)
    V = C.V
    O,Q=cap_transform(C)
    W = cap_arrays(T.get(legs),Q,O)
    D = cap_arrays(T.get(legs,'local'),Q,O)
    rows = []
    centers = []
    for j,e in enumerate(legs):
        rest = tuple(l for l in legs if l!=e)
        order = (e,*rest)
        X = T.get(order)
        ops = [T.get(order,p) for p in range(4)]
        plain = cap_arrays(X,Q,O,True)
        spin = [cap_arrays(M,Q,O,True) for M in ops]
        vacant = cap_arrays(World.from_ball(V.value(rest)),Q,O)
        cut = cap_arrays(World.from_ball(field(C,rest,e)),Q,O)
        centers.append(dict(port=e,plain=plain.tolist(),spin=[a.tolist() for a in spin],
                            vacant=vacant.tolist(),cut=cut.tolist(),
                            b=float(C.b[e].absolute_upper())))
        for x in range(4):
            if x==e^2:
                continue
            M = sum(ops[i].axis(World.from_ball(V.value((e^2,x),k)).T,0).scale(Ball.fraction(c))
                    for i,k,c in link_entries(e))
            M -= X.axis(World.from_ball(V.value((e^2,x))).T,0).scale(C.b[e])
            missing = outer(field(C,(x,),e^2),V.edge)
            M -= X.axis(World.from_ball(missing),0)
            caps=cap_arrays(M,Q,O)
            rows.append(np.maximum(caps,caps.transpose(0,2,1)))
    print(json.dumps(dict(stage='theta-junction-caps',state=STATE,legs=legs,
                          ordinary=maxperm(W).tolist(),derivative=maxperm(D).tolist(),
                          adjacent=np.maximum.reduce(rows).tolist(),central=centers)),flush=True)


def assign(files):
    stages=[]
    for f in files:
        txt=Path(f).read_text().splitlines()
        data, = [json.loads(l) for l in txt if l.startswith('{"stage": "theta-junction-caps"')]
        require(data['state']==STATE and txt[-1].startswith('Light exit 0,'),'invalid local cap evidence')
        stages.append(data)
    require(sorted(tuple(s['legs']) for s in stages)==list(combinations(range(4),3)),
            'missing or duplicate trivalent incidence mask')
    W,D,E=(np.maximum.reduce([np.asarray(t[key]) for t in stages]) for key in ('ordinary','derivative','adjacent'))
    C=[]
    for e in range(4):
        tests = [x for t in stages for x in t['central'] if x['port']==e]
        require(len(tests)==3,'missing direct-link cap')
        p,s,v,l,b=(np.maximum.reduce([np.asarray(x[key]) for x in tests]) for key in
                   ('plain','spin','vacant','cut','b'))
        C.append((np.maximum(p,p.transpose(0,2,1)),np.maximum(s,s.transpose(0,1,3,2)),
                  np.maximum(v,v.T),np.maximum(l,l.T),float(b)))
    direct=np.zeros((3,3))
    for e in range(4):
        p,s,v,l,b = C[e]
        a,r,w,m,_ = C[e^2]
        M = pa(pm(l,w),pm(v,m))
        M = pa(M,pm(b,upper_sum(pm(p,a),axis=0)))
        for i,j,c in link_entries(e):
            M = pa(M,pm(ceil_float(abs(c)),upper_sum(pm(s[i],r[j]),axis=0)))
        direct = np.maximum(direct,M)
    idx=tuple(SP.T)
    N,H=(W[idx],D[idx])
    adjs=[E[tuple(np.concatenate((SP[:,j:j+1],np.delete(SP,j,axis=1)),axis=1).T)]
          for j in range(3)]
    return pm(N,N),pm(2.,pm(N,H)),[pm(2.,pm(N,a)) for a in adjs],direct


ROWS=list(combinations(range(4),2))
L,R,T=[],[],[]
for (i,j),(k,l) in product(ROWS,repeat=2):
    a,b,c,d=4*i+k,4*i+l,4*j+k,4*j+l
    L.append((a,b,c,d))
    R.append((d,c,b,a))
    T.append([4*p+q for p in range(4) if p not in (i,j) for q in range(4) if q not in (k,l)])
L,R,T=map(np.array,(L,R,T))


def paired(a,b):
    return upper_sum(pm(a[:,L,:],b[:,R,:]),axis=2)


def third(a):
    return upper_sum(a[:,T,:],axis=2)


def sum3(weights,u,v):
    a = upper_sum(upper_sum(pm(u,v),axis=2),axis=1)
    return q(iprod(weights,a))


def samples(x,n,xy):
    V = np.zeros((3,16,xy.shape[-1]))
    I,J = xy
    good = (abs(I)+abs(J)<=n)
    V[:,:,good] = x.reshape(3,16,2*n+1,2*n+1)[:,:,n+I[good],n+J[good]]
    return V


def directions(U,D,cut,far_b):
    xy = np.asarray([(x,y) for x in range(far_b+1) for y in range(-far_b,far_b+1)
                     if (x,y)>(0,0) and x+abs(y)<=far_b]).T
    by=[]
    for n in range(1,cut):
        w=samples(arm(U[n-1],n,'ordinary'),n,xy)
        d=samples(arm(D[n-1],n,'ordinary'),n,xy)
        if n>1:
            l=samples(arm(U[n-2],n,'left'),n,xy)
            r=samples(arm(U[n-2],n,'right'),n,xy)
            e=pm(.5,pa(l,r))
        else:
            e=np.zeros_like(w)
        by.append((w,d,e))
    return by


def generic(F0,V,E,direct,perim,minimum,cut,far_b):
    U,D=path_tables(read_paths(),cut)
    by=directions(U,D,cut,far_b)
    C=[tuple(third(h) for h in row) for row in by]
    del U,D
    xs,ys,zs=SP.T
    ii,jj=np.indices((3,3)).reshape(2,-1)
    w=d=fw=fd=F(0)
    for a in range(1,far_b+1):
        za,da,ea=by[a-1]
        for b in range(max(a,perim+1-a),far_b+1):
            if a%2!=b%2:
                continue
            zb,db,eb=by[b-1]
            plain=paired(za[xs],zb[ys])
            marked=pa(paired(da[xs],zb[ys]),paired(za[xs],db[ys]))
            la=paired(ea[xs],zb[ys])
            lb=paired(za[xs],eb[ys])
            K=paired(np.repeat(za[:1],9,axis=0),zb[ii]) if a==1 else None
            lo=max(b,minimum-a-b)
            lo+=(b-lo)%2
            for c in range(lo,cut-a-b+1,2):
                O,Ds,Es=C[c-1]
                no=sum3(F0,plain,O[zs])
                der=sum3(V,plain,O[zs])+sum3(F0,marked,O[zs])+sum3(F0,plain,Ds[zs])
                der+=sum3(E[0],la,O[zs])+sum3(E[1],lb,O[zs])+sum3(E[2],plain,Es[zs])
                if K is not None:
                    der+=sum3(direct.ravel(),K,O[jj])
                n=a+b+c-1
                w+=n*A**(n-1)*no
                d+=A**n*der
            start=max(lo,cut+1-a-b)
            start+=(b-start)%2
            O,T0,D0=tuple(tuple(2*y for y in row) for row in moments(start-1))
            P,M,L0,L1 = [upper_sum(upper_sum(t,axis=2),axis=1)
                         for t in (plain,marked,la,lb)]
            for i,s in enumerate(zs):
                ps,ms,l0,l1=map(q,(P[i],M[i],L0[i],L1[i]))
                f,v,e0,e1,e2=map(q,(F0[i],V[i],E[0][i],E[1][i],E[2][i]))
                fw+=A**(a+b-1)*f*ps*((a+b)*O[s]+T0[s])
                dc=v*ps*O[s]+f*(ms*O[s]+ps*D0[s])
                dc+=e0*l0*O[s]+e1*l1*O[s]+e2*ps*3*O[s]/LAMBDA[s]
                fd+=A**(a+b)*dc
            if K is not None:
                kp=upper_sum(upper_sum(K,axis=2),axis=1)
                fd+=A**(a+b)*sum(q(x)*q(y)*O[s] for x,y,s in zip(direct.ravel(),kp,jj))
    # The remaining pairs have b > far_b. Allow all ordered a,b,c with
    # b,c > far_b and drop the endpoint and position conditions.
    M=[moments(0,1),moments(far_b,1),moments(far_b,1)]
    bounds=[moments(1,1)[0],M[1][0],M[2][0]]
    ew=ed=F(0)
    for i,r in enumerate(SPINS):
        o,t,m = ([M[j][k][s] for j,s in enumerate(r)] for k in range(3))
        z=o[0]*o[1]*o[2]
        f,v=q(F0[i]),q(V[i])
        cost=v
        for j,s in enumerate(r):
            adjacent=3*bounds[j][s]/LAMBDA[s]
            cost += (f*m[j]+q(E[j][i])*adjacent)/o[j]
        ew += 24*A*z*f*(2+sum(x/y for x,y in zip(t,o)))
        ed += 24*A**2*z*cost
    ed+=24*A**2*sum(q(x)*M[1][0][i]*M[2][0][j]
                   for x,i,j in zip(direct.ravel(),ii,jj))
    return w,d,fw,fd,ew,ed


def main():
    p=argparse.ArgumentParser()
    p.add_argument('section',choices=('local','sum'))
    p.add_argument('files',nargs='*')
    p.add_argument('--missing',type=int,choices=range(4))
    p.add_argument('--min-edges',type=int,default=10)
    p.add_argument('--short-pair-through',type=int,default=4)
    p.add_argument('--cut',type=int,default=28)
    p.add_argument('--far-b',type=int,default=18)
    a=p.parse_intermixed_args()
    if a.section=='local':
        require(a.missing is not None,'missing incidence label is required')
        local(tuple(e for e in range(4) if e!=a.missing))
        return
    require(2<=a.short_pair_through<a.cut and a.far_b>=a.cut//2 and a.far_b<a.cut-1,
            'invalid short and far cutoffs')
    from time import monotonic
    start=monotonic()
    O,V,E,direct=assign(a.files)
    print('checked direct marked coefficients',direct.tolist(),flush=True)
    w,d,fw,fd,ew,ed=generic(O,V,E,direct,a.short_pair_through,a.min_edges,a.cut,a.far_b)
    print(json.dumps(dict(family='theta-positive',short_pair_through=a.short_pair_through,
                          min_edges=a.min_edges,cut=a.cut,far_b=a.far_b,
                          finite=list(map(ceil_float,(w,d))),matched_far=list(map(ceil_float,(fw,fd))),
                          unrestricted_far=list(map(ceil_float,(ew,ed))),
                          ordinary=ceil_float(w+fw+ew),derivative=ceil_float(d+fd+ed),
                          wall=monotonic()-start)),flush=True)


if __name__=='__main__':
    main()
