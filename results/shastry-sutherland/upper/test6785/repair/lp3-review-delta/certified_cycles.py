"""Validated simple-cycle activities and the all-length simple-cycle tail."""

import argparse
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import ceil, comb
from time import monotonic

import numpy as np

from ball import (Ball, down, enclosing_norm_radius, err_round, positive_add,
                  positive_mul, up, upper_sum)
from exact_tensor import D, JS, SOURCE, STARTS, angular_raw
from local_checker import (Cavity, EDGES, Local, P, REPAIR_BITS, minimum_gershgorin,
                           require, scalar_interval, summary)
from log_context import context


DIR = ((-1,0),(0,-1),(1,0),(0,1))
TRIPLES = tuple((a,b,c) for a,b,c in product(EDGES, repeat=3)
                if a != b^2 and b != c^2)
EXPECTED = {4:1, 6:2, 8:7, 10:28, 12:124, 14:588, 16:2938, 18:15268}
IDENTITY = {k:Ball(np.eye(n)) for k,n in enumerate((13,21,9))}


def raw_cg(a, b, c):
    coefficients = angular_raw(a,b,c)
    factor = sum(x*x * comb(a,i)*comb(b,j)
                 for (i,j,k),x in coefficients.items() if k == 0)
    for (i,j,k),x in coefficients.items():
        q = x*x * F(comb(a,i)*comb(b,j), comb(c,k)) / factor
        entry = Ball.fraction(q).sqrt()
        yield i,j,k,(-entry if x < 0 else entry)


@lru_cache(None)
def spin_basis(spin):
    """Columns for the two opposite representations on a double leg."""
    m = 2*spin+1
    labels = [(a,b) for a,b in product(range(len(JS)), repeat=2)
              if abs(JS[a]-JS[b]) <= spin <= JS[a]+JS[b]]
    assert len(labels) == (13,21,9)[spin]
    shape = (m,P,len(labels))
    lhs, rhs = np.zeros(shape), np.zeros(shape)
    left_r, right_r = np.zeros(shape), np.zeros(shape)
    for col,(a,b) in enumerate(labels):
        j,k = JS[a],JS[b]
        for i1,i2,im,value in raw_cg(2*j,2*k,2*spin):
            # Incoming spin reversal is on the ket of the double index.
            r1 = (STARTS[a]+2*j-i1)*D + STARTS[b]+i2
            r2 = (STARTS[a]+i1)*D + STARTS[b]+2*k-i2
            lhs[im,r1,col] = (-1)**i1*value.m
            rhs[im,r2,col] = (-1)**i2*value.m
            left_r[im,r1,col] = right_r[im,r2,col] = value.r
    return Ball(lhs,left_r), Ball(rhs,right_r)


def reduced_blocks(C):
    """Twirled marked transfers; exact scalar norm transfers by Schur."""
    T = {(a,b):C.transfer(a,b^2) for a,b in product(EDGES, repeat=2) if a!=b^2}
    A = {(a,b):C.site(a,b^2) for a,b in T}
    Y = {(a,b,c):A[a,b]@T[b,c] + C.bond(a,b^2,c^2) for a,b,c in TRIPLES}
    M, S = [], []
    for spin in range(3):
        order = IDENTITY[spin].m.shape[0]
        arms = spin_basis(spin)
        mid, rad = np.zeros((4,4,order,order)), np.zeros((4,4,order,order))
        for (a,b),value in T.items():
            left = arms[a//2][spin]
            right = arms[b//2][spin]
            reduced = left.T @ value @ right
            mid[a,b],rad[a,b] = reduced.m,reduced.r
        M.append(Ball(mid,rad))
        block = {}
        for (a,b,c),mark in Y.items():
            left = arms[a//2].transpose(0,2,1)
            right = arms[c//2]
            block[a,b,c] = (left @ mark @ right).sum(axis=0) / (2*spin+1)
        S.append(block)
    for (a,b),actual in T.items():
        rebuild = Ball(0.)
        for spin,transfer in enumerate(M):
            arms = spin_basis(spin)
            left = arms[a//2]
            right = arms[b//2].transpose(0,2,1)
            rebuild += (left @ transfer[a,b] @ right).sum(axis=0)
        diff = rebuild-actual
        lo,hi = diff.endpoints()
        require(np.all((lo <= 0)&(hi >= 0)), "spin block reconstruction failed")
    return list(zip(M,S))


def independent_square(C, blocks):
    seq = np.array([[3,0,1,2]], dtype=int)
    w,d = polygon_values(seq, blocks)
    x,y = C.cycle(((3,2),(0,3),(1,0),(2,1)))
    for control in (w[0]-x,d[0]-y):
        low,high = control.endpoints()
        require(low <= 0 <= high, "projected square differs from direct square")
    assert w.m[0] > 0 and d.m[0] < 0


def invert(A):
    """Enclose the inverse of an exactly specified binary64 center matrix."""
    K = Ball(np.linalg.inv(A.m))
    R = Ball(np.eye(A.m.shape[-1])) - K@A
    eta = R.inf_upper()
    require(eta < 1, "gauge inverse residual fails")
    tail = up(up(up(eta*eta)*K.inf_upper())/down(1-eta))
    center = K+R@K
    return Ball(center.m,positive_add(center.r,tail))


def gauge(blocks, broken=False):
    """Prove a common positive-map contraction rate in each spin block."""
    strategies = []
    for spin,(T,U) in enumerate(blocks):
        X = T.m
        p = X.shape[-1]
        I = np.eye(p)
        Pn = np.stack([I]*4)
        for _ in range(120):
            new = I+np.sum(X @ Pn[None,:,:,:] @ X.transpose(0,1,3,2), axis=1)/0.16
            if np.linalg.norm(new-Pn) < 1.e-10*np.linalg.norm(new):
                break
            Pn = new
        L = Ball(np.linalg.cholesky(Pn))
        H = Ball.stack([invert(L[i]) for i in EDGES])
        R = H[:,None] @ T @ L[None,:]
        D = {k:H[k[0]]@value@L[k[2]] for k,value in U.items()}
        Q = (R @ R.transpose(0,1,3,2)).sum(axis=1)
        guess = max(np.linalg.eigvalsh((q+q.T)*.5).max() for q in Q.m)
        rate = F(ceil(1.e6*(guess+2.e-6)),10**6)
        if broken and spin == 0:
            rate /= 2
        lower = []
        for i in EDGES:
            error = Ball(I)*rate-Q[i]
            try:
                C = Ball(np.linalg.inv(np.linalg.cholesky((error.m+error.m.T)*.5)))
            except np.linalg.LinAlgError as err:
                raise ValueError("quadratic transfer failed PSD") from err
            lower.append(minimum_gershgorin(C@error@C.T))
        require(min(lower)>0, "quadratic transfer failed PSD")
        strategies.append((R,D,rate,min(lower)))
    return strategies


def polygons(n):
    """One east-first walk for each translated, unoriented polygon."""
    seen = {(0,0),(1,0)}
    directions = [2]

    def go(x,y):
        left = n-len(directions)
        if left == 1:
            if (x,y) == (0,1):
                steps = directions+[1]
                yield tuple(d^2 for d in steps[-1:]+steps[:-1]), tuple(sorted(seen))
            return
        for j,(a,b) in enumerate(DIR):
            u,v = x+a,y+b
            if v < 0 or (v == 0 and u < 0) or (u,v) in seen:
                continue
            if abs(u)+abs(v-1)>left-1:
                continue
            seen.add((u,v))
            directions.append(j)
            yield from go(u,v)
            directions.pop()
            seen.remove((u,v))

    yield from go(1,0)


def from_gauge(strategies):
    return [(M,D) for M,D,_,_ in strategies]


def polygon_values(labels, blocks):
    """Batch the prefix, suffix and wrapped insertion for one perimeter."""
    count,n = labels.shape
    all_w,all_d = Ball(np.zeros(count)),Ball(np.zeros(count))
    rows = np.arange(count)
    for spin,(M,D) in enumerate(blocks):
        mult = 2*spin+1
        order = IDENTITY[spin].m.shape[0]
        head = [Ball(np.eye(order))]
        raw = [M[labels[:,j],labels[:,(j+1)%n]] for j in range(n)]
        for step in raw:
            head.append(head[-1] @ step)
        all_w += head[-1].trace()*mult

        data_m = np.zeros((4,4,4,order,order))
        data_r = data_m.copy()
        for key,mark in D.items():
            data_m[key],data_r[key] = mark.m,mark.r
        data = Ball(data_m,data_r)
        tail = Ball(np.eye(order))
        wrapped = tail
        for j in range(1,n-1):
            wrapped = wrapped @ raw[j]
        k = (labels[:,n-1],labels[:,0],labels[:,1])
        deriv = (data[k] @ wrapped).trace()
        for j in range(n-2,-1,-1):
            k = (labels[:,j],labels[:,j+1],labels[:,(j+2)%n])
            a = head[j] @ data[k]
            term = a * tail.transpose(0,2,1) if tail.m.ndim == 3 else a*tail.T
            deriv += term.reshape(count,-1).sum(axis=1)
            tail = raw[j+1] @ tail
        all_d += deriv*mult
    return all_w,all_d


def square_bins(V):
    """Count the unit squares still permitted at each lexicographic deletion."""
    out = []
    removed = set()
    for x,y in V:
        k = sum(not any((x+a+dx,y+b+dy) in removed for dx,dy in product((0,1),repeat=2))
                for a,b in product((-1,0),repeat=2))
        assert 1 <= k <= 4
        out.append(k)
        removed.add((x,y))
    return np.bincount(out,minlength=5)[1:]


def powers(x,n):
    output = [Ball(1.)]
    for _ in range(n):
        output.append(output[-1]*x)
    return output


def batches(iterable,limit=128):
    group = []
    for item in iterable:
        group.append(item)
        if len(group) == limit:
            yield group
            group = []
    if group:
        yield group


def signed_component_bounds(w,d,n,bins,span,cut,square,q_down,q_up):
    """Upper contributions and uniform boundary correction for finite shapes."""
    a = Ball.fraction(1/(1-q_down))
    lo = 1-q_down+Ball(np.arange(1.,5.))*square/(1+q_up)**3
    hi = 1+q_up-Ball(np.arange(3.,-1.,-1.))*square*a*a*a
    assert np.all(lo.endpoints()[1]<=hi.endpoints()[0])
    lo_p = [powers(lo[i].reciprocal(),cut) for i in range(4)]
    hi_p = [powers(hi[i].reciprocal(),cut) for i in range(4)]
    a_p = powers(a,cut)
    counts = np.asarray(bins)
    fast_lo = [Ball.stack(lo_p[i])[counts[:,i]] for i in range(4)]
    fast_hi = [Ball.stack(hi_p[i])[counts[:,i]] for i in range(4)]
    ratio_upper = fast_lo[0]*fast_lo[1]*fast_lo[2]*fast_lo[3]
    ratio_lower = fast_hi[0]*fast_hi[1]*fast_hi[2]*fast_hi[3]
    good = np.where(d.endpoints()[1]>=0,ratio_upper.endpoints()[1],ratio_lower.endpoints()[0])
    pos = (Ball(np.maximum(w.endpoints()[1],0.))*n*a_p[n-1]).sum()
    neg = (Ball(np.maximum(-w.endpoints()[0],0.))*n*a_p[n-1]).sum()
    energy = (Ball(d.endpoints()[1])*Ball(good)).sum()
    boundary = (Ball(span)*a_p[n]*Ball(d.absolute_upper())).sum()
    numeric_radius = (Ball(d.r)*a_p[n]).sum()
    return [pos,neg,energy,boundary,numeric_radius]


def short_cycles(blocks,cut,q_down,q_up,only=None):
    assert cut in EXPECTED
    square,_ = polygon_values(np.array([[3,0,1,2]],dtype=int),blocks)
    results = []
    for n in range(4,cut+1,2):
        if only is not None and n != only:
            continue
        begin = monotonic()
        count = 0
        z = [Ball(0.) for _ in range(5)]
        for group in batches(polygons(n)):
            seq,vertices = zip(*group)
            count += len(group)
            w,d = polygon_values(np.array(seq,dtype=int),blocks)
            bins = [square_bins(V) for V in vertices]
            span = [max(x for x,y in V)-min(x for x,y in V)+max(y for x,y in V)
                    -min(y for x,y in V)+4 for V in vertices]
            Y = signed_component_bounds(w,d,n,bins,span,cut,square[0],q_down,q_up)
            z = [a+b for a,b in zip(z,Y)]
        require(count == EXPECTED[n], f"wrong polygon count at {n}: {count}")
        results.append(z)
        summary(stage="certified explicit simple cycles", perimeter=n,count=count,
                rooted_positive_upper=float(z[0].endpoints()[1]),
                rooted_negative_upper=float(z[1].endpoints()[1]),
                energy_upper=float(z[2].endpoints()[1]),
                boundary_coefficient_upper=float(z[3].endpoints()[1]),
                energy_interval_radius_upper=float(z[4].endpoints()[1]),
                wall_seconds=monotonic()-begin)
    return [sum(row[i] for row in results) for i in range(5)]


def first_returns(limit):
    """An integer overcount of the closed simple walks with given first labels."""
    counts = defaultdict(int)
    for a,b,c in TRIPLES:
        first,second,last = b^2,c^2,a^2
        if first != 2:
            continue
        point = DIR[first][0]+DIR[second][0],DIR[first][1]+DIR[second][1],second
        paths = {point:1}
        for n in range(3,limit+1):
            new = defaultdict(int)
            for (x,y,prev),count in paths.items():
                for j,(dx,dy) in enumerate(DIR):
                    if j == prev^2:
                        continue
                    xx,yy = x+dx,y+dy
                    if abs(xx)+abs(yy) > limit-n:
                        continue
                    if xx == 0 and yy == 0:
                        if j == last:
                            assert n%2 == 0
                            for t in EDGES:
                                counts[n,(a+t)%4,(b+t)%4,(c+t)%4] += count
                    else:
                        new[xx,yy,j] += count
            paths = new
    for n,num in EXPECTED.items():
        if n <= limit:
            assert sum(counts[(n,*k)] for k in TRIPLES) >= 2*n*num
    return counts


def trace_upper(Y,mid,radius):
    """Use an operator-norm error for the positive path covariance."""
    value = (Y@Ball(mid)@Y.T).trace().endpoints()[1]
    extra = positive_mul(radius,positive_mul(Y.frob_upper(),Y.frob_upper()))
    return max(0.,float(up(value+extra)))


def tail(strategies,start,limit,q_down,broken_count=False):
    """Finite counts and the infinite geometric remainder."""
    table = first_returns(limit)
    if broken_count:
        assert sum(table[(4,*k)] for k in TRIPLES) == 8
        table[4,3,0,1] = 0
        require(sum(table[(4,*k)] for k in TRIPLES) == 8, "square count wrong")
    a = Ball.fraction(1/(1-q_down))
    a_p = powers(a,limit)
    ordinary,energy,far_r,far_d = (Ball(0.) for _ in range(4))
    for spin,(M,D,rate,margin) in enumerate(strategies):
        p = M.m.shape[-1]
        ident = np.eye(p)
        mids = np.stack([np.stack([ident*(i==j) for j in EDGES]) for i in EDGES])
        initial = 0.
        raw = {key:M[key[:2]]@M[key[1:]] for key in TRIPLES}
        block_r,block_d = Ball(0.),Ball(0.)
        for length in range(1,limit-1):
            A = Ball(mids)
            X = sum(M[:,j,None] @ A[j,None] @ M[:,j,None].transpose(0,1,3,2) for j in EDGES)
            symmetric = (X.m+X.m.transpose(0,1,3,2))*0.5
            recenter = X-Ball(symmetric)
            eps = max(float(up(np.sqrt(upper_sum(positive_mul(recenter.absolute_upper()[i,j],
                                                             recenter.absolute_upper()[i,j])))))
                      for i in EDGES for j in EDGES)
            initial = float((Ball(initial)*rate+eps).endpoints()[1])
            mids = symmetric
            n = length+2
            if n < start or n%2:
                continue
            norm_terms,energy_terms = [],[]
            for i,j,k in TRIPLES:
                N = table[n,i,j,k]
                if not N:
                    continue
                c = Ball.fraction(F(N*p)).endpoints()[1]
                marks = (raw[i,j,k],D[i,j,k])
                values = [float(up(np.sqrt(positive_mul(c,trace_upper(Y,mids[k,i],initial)))))
                          for Y in marks]
                norm_terms.append(values[0])
                energy_terms.append(values[1])
            count = F(2*spin+1,2)
            block_r += Ball(norm_terms).sum()*count*a_p[n-1]
            block_d += Ball(energy_terms).sum()*count*a_p[n]

        rho = Ball.fraction(3*rate).sqrt()*a
        rho_p = powers(rho,limit)
        require(rho.endpoints()[1]<1, "infinite cycle tail does not converge")
        scale = rho_p[limit] / (1-rho*rho) * F(2*spin+1,2)*Ball(float(p)).sqrt()
        one_n = scale*a*Ball([X.frob_upper() for X in raw.values()]).sum()
        one_d = scale*a*a*Ball([X.frob_upper() for X in D.values()]).sum()
        ordinary += block_r
        energy += block_d
        far_r += one_n
        far_d += one_d
        summary(stage="certified quadratic map and simple tail",spin=spin,dimension=p,
                first_perimeter=start,finite_limit=limit,
                positive_definite_witness_lower=margin, quadratic_rate=str(rate),
                weighted_geometric_rate_upper=float(rho.endpoints()[1]),
                finite_norm_upper=float(block_r.endpoints()[1]),
                finite_derivative_upper=float(block_d.endpoints()[1]),
                final_covariance_error=initial,
                far_norm_upper=float(one_n.endpoints()[1]),
                far_derivative_upper=float(one_d.endpoints()[1]))
    return ordinary+far_r,energy+far_d


def main():
    opt = argparse.ArgumentParser()
    opt.add_argument("--source",default=SOURCE)
    opt.add_argument("--source-sha256")
    opt.add_argument("--bits",type=int,default=REPAIR_BITS)
    opt.add_argument("--cut",type=int,default=14)
    opt.add_argument("--limit",type=int,default=54)
    opt.add_argument("--only-perimeter",type=int)
    opt.add_argument("--q-down",type=F,default=F(1,50))
    opt.add_argument("--q-up",type=F,default=F(1,25))
    opt.add_argument("--tail-only",action="store_true")
    opt.add_argument("--short-only",action="store_true")
    opt.add_argument("--controls",action="store_true")
    opts = opt.parse_args()
    assert opts.cut in EXPECTED and opts.cut < opts.limit <= 80 and opts.limit%2 == 0
    assert 0 < opts.q_down < 1 and 0 < opts.q_up < 1
    assert not (opts.tail_only and opts.short_only)
    assert opts.only_perimeter is None or (opts.short_only and opts.only_perimeter in EXPECTED
                                           and opts.only_perimeter<=opts.cut)
    case = Local(opts.bits,source=opts.source,expected_hash=opts.source_sha256)
    explicit = ([] if opts.tail_only else list(range(4,opts.cut+1,2))
                if opts.only_perimeter is None else [opts.only_perimeter])
    context("cycles",case,q_down=str(opts.q_down),q_up=str(opts.q_up),
            explicit_perimeters=explicit,first_tail_perimeter=None if opts.short_only else opts.cut+2,
            finite_tail_limit=None if opts.short_only else opts.limit,
            controls=opts.controls)
    cavity = Cavity(case)
    cavity.solve()
    blocks = reduced_blocks(cavity)
    independent_square(cavity,blocks)
    strategies = gauge(blocks)
    fast_blocks = from_gauge(strategies)
    independent_square(cavity,fast_blocks)
    if not opts.tail_only:
        short = short_cycles(fast_blocks,opts.cut,opts.q_down,opts.q_up,opts.only_perimeter)
    if not opts.short_only:
        far = tail(strategies,opts.cut+2,opts.limit,opts.q_down)
    if not opts.short_only and not opts.tail_only and opts.only_perimeter is None:
        room_plus = opts.q_up-short[0]-far[0]
        room_minus = opts.q_down-short[1]-far[0]
        room_energy = -1.5-cavity.base-short[2]-far[1]
        _,tile = cavity.boundary_allowance()
        summary(stage="certified room before branching polymers",
                q_down=str(opts.q_down),q_up=str(opts.q_up),
                rooted_positive_room_lower=float(room_plus.endpoints()[0]),
                rooted_negative_room_lower=float(room_minus.endpoints()[0]),
                energy_room_lower=float(room_energy.endpoints()[0]),
                artificial_and_simple_boundary_coefficient_upper=float((short[3]+tile).endpoints()[1]),
                simple_arithmetic_energy_radius_upper=float(short[4].endpoints()[1]))
    if opts.controls:
        for test,label in ((lambda:gauge(blocks,broken=True),"quadratic transfer failed PSD"),
                           (lambda:tail(strategies,opts.cut+2,6,opts.q_down,True),"square count wrong")):
            try:
                test()
            except ValueError as err:
                require(label in str(err), "unexpected test failure")
                summary(stage="bad control rejected",control=label)
            else:
                raise ValueError("bad control passed")


if __name__ == "__main__":
    main()
