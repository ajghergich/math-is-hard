"""Outward lobe and bridge sums for every LP3 dumbbell with a nonsquare lobe."""
import argparse
from fractions import Fraction as F
from itertools import combinations, product
import json

import numpy as np

from common import (A, Ball, ExactPaths, LAMBDA, ROOTDIM, ceil_float, dot, field,
                    iprod, link_entries, loop_path, moments, nuclear_upper, pin_model,
                    q, require, rooted_polygons, short_loop)
from certified_branches import BranchChecks
from certified_cycles import reduced_blocks, spin_basis
from certify_paths import spectral_upper
from certify_sparse import Primitive, sqrt_upper
from local_checker import scalar_interval


def scalar(C, X, j):
    B = spin_basis(0)[j//2][0]
    return (C.V.Q @ B @ (B.T @ X)).reshape(-1)


def one_lobe(C, paths, word, j):
    V = C.V
    N,D,S = short_loop(C, paths, word, (j,))
    w = paths.polygon_radial(word)
    U = (V.Q @ N).reshape(-1)
    D = scalar(C, D-w*C.u[j], j)
    W = Ball.stack([s-w*C.z[j,i] for i,s in enumerate(S)])
    return U,D,W


def force(C, u, w, j, x):
    V = C.V
    sides = (j^2,x)
    E = sum((w[i] @ V.value(sides, k)).reshape(-1)*c
            for i,k,c in link_entries(j))
    E -= C.b[j]*(u @ C.transfer(*sides)).reshape(-1)
    return (E @ V.Q).reshape(-1)


def controls(C, paths):
    B = BranchChecks(C,reduced_blocks(C))
    for word,j in (((2,3,0,1),0),((2,2,3,0,0,1),1)):
        U,D,W = one_lobe(C,paths,word,j)
        V = C.V
        N,Y,Z = B.lobe(j,word)
        n, d = B.cycle(tuple(a^2 for a in word[-1:]+word[:-1]))
        refs = ((V.Q @ N).reshape(-1), scalar(C, Y-(1+n)*C.u[j], j),
                Ball.stack([z-(1+n)*C.z[j,i] for i,z in enumerate(Z)]))
        for label,x,y in zip(("U","D","W"),(U,D,W),refs):
            lo,hi = (x-y).endpoints()
            require(np.all((lo <= 0)&(0 <= hi)), f"{label} intervals disjoint: {(x-y).frob_upper()}")
        bad = scalar(C, Y-C.u[j], j)
        lo,hi = (bad-D).endpoints()
        require(np.any((lo>0)|(hi<0)), 'wrong disconnected lobe factor was not detected')
        print('raw comparison and disconnected-product control',len(word),
              [x.frob_upper() for x in (U,D,W)],flush=True)


def explicit(C, paths, perim, start, stop):
    buckets = [[F(0)]*5 for _ in range(4)]
    candidates = [(word,j) for word in rooted_polygons(perim) if word[0] < word[-1]^2
                  for j in range(4) if j not in (word[0],word[-1]^2)]
    for word,j in candidates[start:stop]:
        U,D,W = one_lobe(C,paths,word,j)
        u,d,w = (q(X.frob_upper()) for X in (U,D,W))
        f = max(q(force(C,U,W,j,x).frob_upper()) for x in range(4) if x != j^2)
        for k,h in enumerate((u,perim*u,d,w,f)):
            buckets[j][k] += A**perim*h
    return len(candidates[start:stop]),len(candidates),buckets


def rows(C):
    V = C.V
    m = a = b = Jmax = emax = fmax = F(0)
    for j,x in product(range(4), repeat=2):
        if x == j^2:
            continue
        S = spin_basis(0)[j//2][0]
        T = spin_basis(0)[(x^2)//2][0]
        plain = S.T @ C.transfer(j^2,x) @ T
        # The ordinary spin-0 basis is the same from either side.
        site = S.T @ C.site(j^2,x) @ T
        p,s = map(q,spectral_upper(Ball.stack([plain,site])))
        m,a = max(m,p),max(a,s)
        for z in range(4):
            if z != x^2:
                U = spin_basis(0)[(z^2)//2][0]
                b = max(b,q(spectral_upper(Ball.stack([S.T @ C.bond(j^2,x,z) @ U]))[0]))

        J = Ball(np.zeros((4,4)))
        for o,k,c in link_entries(j):
            M = np.zeros((4,4))
            M[o,k] = 1.
            J += Ball(M)*c
        Jmax = max(Jmax,q(spectral_upper(Ball.stack([J]))[0]))
        emax = max(emax,q(C.b[j].absolute_upper()))
        # Outgoing scalar projection. Each W_j is a spin-one magnetic-zero vector.
        Q0 = V.Q @ T
        L1 = spin_basis(1)[(j^2)//2][1]
        data = []
        for op in range(4):
            U = sum(L1.T @ V.value((j^2,x),k) @ Q0*c
                    for o,k,c in link_entries(j) if o == op)
            if not isinstance(U,Ball):
                U = Ball(np.zeros((21,13)))
            data.append(U)
        Z = Ball.stack(data).reshape(-1,13)
        # Spectral norm for a rectangular matrix via a validated square Gram.
        g = spectral_upper(Ball.stack([Z.T @ Z]))[0]
        fmax = max(fmax,q(sqrt_upper(Ball(g))))
    return m,a,b,Jmax,emax,fmax


def plus(a,b):
    return [x+y for x,y in zip(a,b)]


def linear(x,y):
    return sum(q(a)*b for a,b in zip(x,y))


def far(C, paths, minimum, cut, bridge):
    """All oriented lobe returns, divided by two for reversal."""
    model = Primitive.__new__(Primitive)
    model.V,model.C,model.zsq = C.V,C,{}
    from local_bounds import FrobeniusChecker
    model.F = FrobeniusChecker(C.V,C)
    V = model.V
    m,a,b,J,emax,fmax = bridge
    out = []
    for j in range(4):
        values = [F(0)]*5
        base_dual = q(C.u[j].frob_upper())
        base_spin = q(Ball.stack([C.z[j,i] for i in range(4)]).frob_upper())
        for u,z in combinations(set(range(4))-{j}, 2):
            projection = tuple(sorted((u,z)))
            legs = tuple(sorted((u,z,j)))
            ordinary = q(sqrt_upper(model.F.projected_sq(legs)))
            derivative = q(sqrt_upper(model.F.projected_sq(legs,True)))
            elementary = [q(model.projected_part(projection,(j,),o)) for o in range(4)]
            spin = q(sqrt_upper(sum(Ball.fraction(v*v) for v in elementary)))
            cycle = np.asarray([ceil_float(q(nuclear_upper(M[z,u^2]))*(2*s+1))
                                for s,(M,_,_) in enumerate(paths.B)])
            # The cap from the independent local check covers every lobe-neighbor merge.
            adjacent = F(6,5)
            for n in range(minimum,cut+1,2):
                O,D,L,R = loop_path(paths,u,z,n)
                t = q(iprod(ROOTDIM,O))
                d = q(iprod(ROOTDIM,D))
                c = q(iprod(cycle,O))
                e = sum(q(iprod(ROOTDIM,Y)) for Y in (*L.values(),*R.values()))
                U = ordinary*t
                W = spin*t+base_spin*c
                H = derivative*t+ordinary*d+adjacent*e+base_dual*c
                Z = fmax*W+emax*m*U
                values = plus(values,[A**n*x for x in (U,n*U,H,W,Z)])
            O,T,D = moments(cut+1)
            t,d,c = linear(ROOTDIM,O),linear(ROOTDIM,D),linear(cycle,O)
            e = 6*linear(ROOTDIM,tuple(o/l for o,l in zip(O,LAMBDA)))
            U = ordinary*t
            N = ordinary*(linear(ROOTDIM,T)+t)
            W = spin*t+base_spin*c
            H = derivative*t+ordinary*d+adjacent*e+base_dual*c
            Z = fmax*W+emax*m*U
            values = plus(values,[A*x for x in (U,N,H,W,Z)])
        out.append(values)
    return out


def account(square, others, bridge):
    m,a,b,J,emax,_ = bridge
    r = 3*A*m
    require(r < 1,'bridge geometric series diverges')
    O = 1/(1-r)
    T = r/(1-r)**2
    P = r/(1-r)
    E = r*r/(1-r)**2
    # All rows are capped coordinatewise across the initial connector direction.
    X = [max(col) for col in zip(*square)]
    Y = [max(col) for col in zip(*others)]

    def price(X,Y):
        u,nu,d,z,f = X
        w,nw,e,y,g = Y
        W = (O*(nu*w+u*nw)+T*u*w)/A
        D = O*(d*w+u*e)
        D += a/m*T*u*w+b/(m*m)*E*u*w
        D += J*z*y+emax*u*w
        D += P/m*(f*w+u*g)
        return W,D
    # Four initial directions, with a quotient of two by full bridge reversal.
    return [2*sum(col) for col in zip(price(X,Y),price(Y,X),price(Y,Y))]


def emit(stage, **kwargs):
    print(json.dumps(dict(family='dumbbell',section=stage,**kwargs)),flush=True)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('section',choices=('controls','4','6','8','10','far','account'))
    p.add_argument('--start',default=0,type=int)
    p.add_argument('--stop',type=int)
    p.add_argument('--minimum',default=10,type=int)
    p.add_argument('--cut',default=18,type=int)
    p.add_argument('inputs',nargs='*')
    a = p.parse_intermixed_args()
    if a.section=='account':
        rows_by_section = {}
        ledgers = []
        for name in a.inputs:
            with open(name) as src:
                lines = src.read().splitlines()
            require(lines[-1].startswith('Light exit 0,'),'incomplete lobe ledger')
            row, = [json.loads(line) for line in lines if line.startswith('{"family": "dumbbell"')]
            ledgers.append(row)
        for ledger in ledgers:
            rows_by_section.setdefault(ledger['section'],[]).append(ledger)
        tail, = rows_by_section.pop('far')
        require(tail['minimum'] in (8,10,12),'unsupported finite lobe coverage')
        require(set(rows_by_section) == {str(x) for x in range(4,tail['minimum'],2)},
                'lobe partition has gap or overlap')
        square = None
        rest = [[q(y) for y in row] for row in tail['rows']]
        for k,rows0 in rows_by_section.items():
            expected = 2*len(rooted_polygons(int(k)))//2
            first = 0
            accum = [[F(0)]*5 for _ in range(4)]
            for row in sorted(rows0,key=lambda z:z['start']):
                require(first==row['start'] and row['total']==expected,'lobe shard gap or mismatch')
                first += row['count']
                accum = [plus(x,list(map(q,y))) for x,y in zip(accum,row['rows'])]
            require(first==expected,'missing end of lobe shards')
            if int(k)==4:
                square = accum
            else:
                rest = [plus(x,y) for x,y in zip(rest,accum)]
        w,d = account(square,rest,list(map(q,tail['bridge'])))
        emit('account',ordinary=ceil_float(w),derivative=ceil_float(d))
        return
    C = pin_model()
    paths = ExactPaths(C,a.section=='far',a.cut)
    if a.section=='controls':
        controls(C,paths)
    elif a.section=='far':
        require(a.minimum>=8 and a.minimum%2==0 and a.cut>=a.minimum and a.cut%2==0,
                'invalid tail interval')
        bridge = rows(C)
        # Round each primitive upward before it is used as a divisor as well as a cap.
        saved = tuple(map(ceil_float,bridge))
        bridge = tuple(map(q,saved))
        out = far(C,paths,a.minimum,a.cut,bridge)
        emit('far',minimum=a.minimum,cut=a.cut,bridge=saved,
             rows=[list(map(ceil_float,row)) for row in out])
    else:
        count,total,out = explicit(C,paths,int(a.section),a.start,a.stop)
        emit(a.section,count=count,total=total,start=a.start,stop=a.stop,
             rows=[list(map(ceil_float,row)) for row in out])


if __name__ == '__main__':
    main()
