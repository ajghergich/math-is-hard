"""Outward sum of all LP3 bowties above nine edges."""
import argparse
from fractions import Fraction as F
import json

import numpy as np

from common import (A, Ball, DIR, ExactPaths, LAMBDA, ROOTDIM, add, dot, field,
                    iprod, link_entries, loop_path, moments, nuclear_upper, outer,
                    path_vertices, pin_model, projected, q, radial_pair, require,
                    rooted_polygons, short_loop)
from certified_branches import BranchChecks
from certified_cycles import reduced_blocks
from certify_sparse import Primitive
from geometry import edge_set
from local_checker import scalar_interval


def long_mark(C, Y, spins, ports, left, x, broken=False):
    """Fuse a long-loop endpoint mark, including the two omitted-half-edge terms."""
    V = C.V
    u, z = ports
    e = u if left else z
    if left:
        leg = (e^2, x)
        H = sum(V.value(leg, j).T @ spins[i]*c for i, j, c in link_entries(e))
        H -= (V.value(leg).T @ Y)*C.b[e]
        if not broken:
            H -= outer(field(C, (x,), e^2), V.edge @ Y)
        # The other absent half-edge term is killed by Q on the new exterior.
        return projected(V, H)
    leg = (x, e^2)
    H = sum(spins[i] @ V.value(leg, j).T*c for i, j, c in link_entries(e))
    H -= (Y @ V.value(leg).T)*C.b[e]
    if not broken:
        H -= outer(Y @ V.edge, field(C, (x,), e^2))
    return projected(V, H)


def fused_control(C, paths):
    checker = BranchChecks(C, reduced_blocks(C))
    for a, b in (((2,3,0,1),(0,1,2,3)), ((2,3,0,1),(0,0,1,2,2,3))):
        u, z = b[0], b[-1]^2
        ports = (u, z)
        Y, Yd, S = short_loop(C, paths, a, ports)
        parts = (dot(Yd, paths.raw(b)), dot(Y, paths.raw(b, True)),
                 dot(long_mark(C,Y,S,ports,True,b[1]), paths.raw(b[1:])),
                 dot(long_mark(C,Y,S,ports,False,b[-2]^2), paths.raw(b[:-1])))
        ordinary, marked = dot(Y, paths.raw(b)), sum(parts)
        kind, ref_o, ref_d = checker.activity(edge_set((a,b)))
        require(kind == 'bowtie', 'bad bowtie control')
        print("grouped control", *(scalar_interval(x) for x in (ordinary, ref_o, marked, ref_d, *parts)), flush=True)
        for x in (ordinary-ref_o, marked-ref_d):
            lo, hi = scalar_interval(x)
            require(lo <= 0 <= hi, 'grouped and direct bowtie intervals are disjoint')
        bad = parts[0]+parts[1]
        bad += dot(long_mark(C,Y,S,ports,True,b[1],True), paths.raw(b[1:]))
        bad += dot(long_mark(C,Y,S,ports,False,b[-2]^2,True), paths.raw(b[:-1]))
        ok = scalar_interval(marked-bad)
        require(ok[1]<0 or ok[0]>0, 'lost endpoint field control escaped')
        print(json.dumps(dict(case=[len(a),len(b)], ordinary=scalar_interval(ordinary),
                              derivative=scalar_interval(marked), bad_field_difference=ok)), flush=True)


def explicit_bowties(C, paths, edges, start, stop):
    shapes=[]
    for n in range(4,edges//2+1,2):
        m=edges-n
        for a in rooted_polygons(n):
            if a[0] >= a[-1]^2:
                continue
            occupied=set(path_vertices(a))-{(0,0)}
            ports=tuple(sorted(set(range(4))-{a[0],a[-1]^2}))
            for b in rooted_polygons(m):
                if (b[0],b[-1]^2)!=ports or (m==n and a>=b):
                    continue
                if occupied & (set(path_vertices(b))-{(0,0)}):
                    continue
                shapes.append((a,b,ports))
    w=d=F(0)
    for a,b,ports in shapes[start:stop]:
        Y,Yd,S = short_loop(C,paths,a,ports)
        X = paths.raw(b)
        o = dot(Y,X)
        e = dot(Yd,X)+dot(Y,paths.raw(b,True))
        e += dot(long_mark(C,Y,S,ports,True,b[1]),paths.raw(b[1:]))
        e += dot(long_mark(C,Y,S,ports,False,b[-2]^2),paths.raw(b[:-1]))
        w += (edges-1)*A**(edges-2)*q(o.absolute_upper())
        d += A**(edges-1)*q(e.absolute_upper())
    return len(shapes[start:stop]),len(shapes),w,d


def ncap(matrix, i, j):
    return np.asarray([nuclear_upper(x) for x in radial_pair(matrix, i, j)])


def linear(xs, fs):
    return sum(q(x)*y for x, y in zip(xs, fs))


def vertices_ok(word, ports):
    occupied = set(path_vertices(word)) - {(0, 0)}
    return occupied, all(DIR[u] not in occupied for u in ports)


def sum_short(C, paths, k, cut, minimum, start=0, stop=None):
    """Canonical short lobe, allow both when the lobe lengths tie."""
    counts = 0
    ordinary = derivative = F(0)
    candidates = []
    for word in rooted_polygons(k):
        a, b = word[0], word[-1]^2
        if a > b or a == b^2:
            continue
        ports = tuple(sorted(set(range(4))-{a,b}))
        occupied, good = vertices_ok(word, ports)
        if good:
            candidates.append((word, ports, occupied))
    for word, ports, occupied in candidates[start:stop]:
        counts += 1
        u, z = ports
        Y, DY, S = short_loop(C, paths, word, ports)
        W = ncap(projected(C.V, Y), u^2, z)
        D = ncap(projected(C.V, DY), u^2, z)
        L = {x: ncap(long_mark(C, Y, S, ports, True, x), x^2, z)
             for x in range(4) if x != u^2 and add(DIR[u], x) not in occupied}
        R = {x: ncap(long_mark(C, Y, S, ports, False, x), u^2, x)
             for x in range(4) if x != z^2 and add(DIR[z], x) not in occupied}
        lo = max(minimum-k,k)
        for n in range(lo, cut+1, 2):
            O, M, left, right = loop_path(paths, u, z, n)
            v = k+n-1
            ordinary += v*A**(v-1)*q(iprod(W,O))
            charge = q(iprod(D,O))+q(iprod(W,M))
            charge += sum(q(iprod(F0,left[x])) for x,F0 in L.items())
            charge += sum(q(iprod(F0,right[x])) for x,F0 in R.items())
            derivative += A**v*charge
        first = max(lo, cut+2)
        O, T, M = moments(first-1)
        ordinary += A**(k-1)*(k*linear(W,O)+linear(W,T))
        charges = linear(D,O)+linear(W,M)
        for F0 in (*L.values(), *R.values()):
            charges += linear(F0, tuple(y/l for y,l in zip(O,LAMBDA)))
        derivative += A**k*charges
    return counts, len(candidates), ordinary, derivative


def unconditioned_loop(paths, u, z, minimum, cut):
    out = [F(0)]*4
    for n in range(minimum, cut+1, 2):
        O, D, L, R = loop_path(paths, u, z, n)
        a, d = q(iprod(ROOTDIM,O)), q(iprod(ROOTDIM,D))
        e = sum(q(iprod(ROOTDIM,H)) for H in (*L.values(),*R.values()))
        for i,x in enumerate((a,n*a,d,e)):
            out[i] += A**n*x
    O,T,D = moments(cut+1)
    a, t, d = linear(ROOTDIM,O), linear(ROOTDIM,T), linear(ROOTDIM,D)
    e = 6*linear(ROOTDIM, tuple(y/l for y,l in zip(O,LAMBDA)))
    for i,x in enumerate((a,t+a,d,e)):
        out[i] += A*x
    return out


def long_long(paths, minimum, cut):
    M,H,W = (F(19,20), F(5,4), F(6,5))
    ordinary = derivative = F(0)
    for u,z,v,b in ((0,1,2,3),(0,3,1,2)):
        a,i,d,e = unconditioned_loop(paths,u,z,minimum,cut)
        p,l,g,h = unconditioned_loop(paths,v,b,minimum,cut)
        ordinary += M*(i*p+a*l)/A**2
        derivative += (H*a*p+M*(d*p+a*g)+W*(e*p+a*h))/A
    return ordinary, derivative


def main():
    p = argparse.ArgumentParser()
    p.add_argument('section', choices=('controls','local','long','4','6','8','10','12'))
    p.add_argument('--cut', default=26, type=int)
    p.add_argument('--minimum', default=14, type=int)
    p.add_argument('--start', default=0, type=int)
    p.add_argument('--stop', type=int)
    p.add_argument('--long-minimum', default=10, type=int)
    a = p.parse_args()
    require(a.cut >= 10 and a.cut%2 == 0, 'cut must be at least ten and even')
    if a.section == 'local':
        model = Primitive('lp3')
        require(model.V.state_sha256 == 'c7fc82fedf3f683b06f5d7fa8f2c1ed5adddb299f7aba2a92d55aad59e54e174',
                'local caps use different state')
        model.checked()
        return
    C = pin_model()
    paths = ExactPaths(C, a.section in ('4','6','8','long'), a.cut)
    if a.section == 'controls':
        fused_control(C, paths)
        return
    if a.section == 'long':
        count = total = None
        w, d = long_long(paths, a.long_minimum, a.cut)
    elif a.section in ('10','12'):
        count,total,w,d=explicit_bowties(C,paths,int(a.section),a.start,a.stop)
    else:
        count, total, w, d = sum_short(C, paths, int(a.section), a.cut, a.minimum, a.start, a.stop)
    from common import ceil_float
    print(json.dumps(dict(family='bowtie', section=a.section, start=a.start, stop=a.stop,
                          count=count, total=total, cut=a.cut, minimum=a.minimum, long_minimum=a.long_minimum,
                          ordinary=ceil_float(w), derivative=ceil_float(d))), flush=True)


if __name__ == '__main__':
    main()
