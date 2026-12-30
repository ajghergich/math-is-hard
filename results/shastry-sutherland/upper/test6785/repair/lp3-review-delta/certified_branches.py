"""Exact enumeration and validated contraction of branch cores through nine edges."""

import argparse
from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations
from time import monotonic

import numpy as np

from ball import Ball
from certified_cycles import DIR, polygon_values, reduced_blocks, signed_component_bounds, square_bins
from exact_tensor import D, SOURCE
from local_checker import (Cavity, EDGES, Local, P, REPAIR_BITS, axis_operator, link_entries,
                           scalar_interval, require, summary)
from log_context import context


def normalize_vertices(vertices):
    a = min(x for x,y in vertices)
    b = min(y for x,y in vertices)
    return frozenset((x-a,y-b) for x,y in vertices)


def adjacent(edge_list):
    neighbors = defaultdict(list)
    for v,w in edge_list:
        neighbors[v].append(w)
        neighbors[w].append(v)
    return neighbors


def components(adj):
    unseen = set(adj)
    output = []
    while unseen:
        work = [min(unseen)]
        seen = set(work)
        for v in work:
            for u in adj[v]:
                if u not in seen:
                    work.append(u)
                    seen.add(u)
        unseen -= seen
        output.append(seen)
    return output


def shape_scan():
    """Exhaust connected leafless nonsimple graphs with E <= 9."""
    layer = {frozenset({(0,0)})}
    output = []
    for n in range(2,9):
        layer = {normalize_vertices(V|{(x+dx,y+dy)}) for V in layer
                 for x,y in V for dx,dy in DIR if (x+dx,y+dy) not in V}
        for V in layer:
            allowed = tuple(sorted(((x,y),p) for x,y in V
                                   for p in ((x+1,y),(x,y+1)) if p in V))
            for k in range(n+1,min(len(allowed),9)+1):
                for es in combinations(allowed,k):
                    adj = adjacent(es)
                    if set(adj)!=set(V) or any(len(adj[v])<2 for v in V):
                        continue
                    if len(components(adj))==1:
                        output.append(es)
    output.sort(key=lambda es:(len(es),es))
    require(len(output)==24 and [sum(len(es)==n for es in output) for n in (7,8,9)]==[2,2,20],
            "short branching census differs")
    return output


def direction(a,b):
    return DIR.index((b[0]-a[0],b[1]-a[1]))


def cycle_labels(adj):
    start = min(adj)
    v,previous = start,None
    steps = []
    while True:
        u = min(y for y in adj[v] if y!=previous)
        steps.append(direction(v,u))
        if u == start:
            break
        v,previous = u,v
    assert len(steps)==len(adj)
    return tuple(x^2 for x in steps[-1:]+steps[:-1])


def branches(es):
    """Read the paths connecting the degree-three or degree-four vertices."""
    adj = adjacent(es)
    junctions = sorted(v for v in adj if len(adj[v])>2)
    seen = set()
    paths = []
    for v in junctions:
        for u in adj[v]:
            if tuple(sorted((v,u))) in seen:
                continue
            walk = [v,u]
            while walk[-1] not in junctions:
                walk.append(next(q for q in adj[walk[-1]] if q!=walk[-2]))
            side = tuple(direction(a,b) for a,b in zip(walk,walk[1:]))
            seen.update(tuple(sorted((a,b))) for a,b in zip(walk,walk[1:]))
            paths.append((walk[0],walk[-1],side))
    require(seen==set(es), "path decomposition lost edges")
    return sorted(paths,key=lambda path:len(path[-1]))


def dot(first,second):
    return (first*second).sum()


def chain(steps):
    value = Ball(np.eye(P))
    for step in steps:
        value = value @ step
    return value


def angle(triple,left,right):
    return axis_operator(axis_operator(triple,left.T,0),right.T,1)


@dataclass
class Arm:
    entry: int
    exit: int
    plain: Ball
    marked: Ball
    left_fields: dict
    right_fields: dict


class BranchChecks:
    def __init__(self,C,blocks):
        self.C = C
        self.V = C.V
        self.blocks = blocks
        self.cached_arms = {}
        self.cached_cycles = {}
        self.cached_sites = {}

    def arm(self,dirs):
        if dirs in self.cached_arms:
            return self.cached_arms[dirs]
        C,V = self.C,self.V
        seq = [(i^2,j) for i,j in zip(dirs,dirs[1:])]
        T = [V.value(key) for key in seq]
        plain = chain(T)
        changed = -sum(C.b[j] for j in dirs)*plain
        for i,key in enumerate(seq):
            if key not in self.cached_sites:
                self.cached_sites[key] = C.site_raw(key)
            changed += chain(T[:i]+[self.cached_sites[key]]+T[i+1:])
            if i+1 < len(seq):
                interaction = sum((V.value(key,a)@V.value(seq[i+1],b))*c
                                  for a,b,c in link_entries(key[1]))
                changed += chain(T[:i]+[interaction]+T[i+2:])

        i,j = dirs[0],dirs[-1]^2
        tail,head = chain(T[1:]),chain(T[:-1])
        left,right = {},{}
        left_types,right_types = list(link_entries(i)),list(link_entries(j))
        for spin in sorted({a for a,_,_ in left_types}):
            left[spin] = sum(V.value(seq[0],b)*c for a,b,c in left_types if a == spin) @ tail
        for spin in sorted({a for a,_,_ in right_types}):
            right[spin] = head @ sum(V.value(seq[-1],b)*c for a,b,c in right_types if a == spin)
        tested = Arm(i,j,plain,changed,left,right)
        self.cached_arms[dirs] = tested
        return tested

    def pair_field(self,matrix):
        dressed = matrix*self.V.w[:,None]*self.V.w[None,:]
        return dressed.reshape(D,D,D,D).transpose(0,2,1,3).reshape(P,P)

    def bowtie(self,east,west):
        C,V = self.C,self.V
        L,R = self.arm(east),self.arm(west)
        a,b = (L.entry,L.exit),(R.entry,R.exit)
        assert len(set(a+b))==4
        X,Y = self.pair_field(L.plain),self.pair_field(R.plain)
        fields = {a:X,b:Y}
        w = V.value(fields=fields)
        d = C.site_raw((),fields)
        d += V.value(fields={a:self.pair_field(L.marked),b:Y})
        d += V.value(fields={a:X,b:self.pair_field(R.marked)})
        for arm,k1,k2,hold in ((L,a,b,Y),(R,b,a,X)):
            for spin in sorted(set(arm.left_fields)|set(arm.right_fields)):
                f = arm.left_fields.get(spin,0)+arm.right_fields.get(spin,0)
                d += V.value((),spin,{k1:self.pair_field(f),k2:hold})
        return w,d

    def lobe(self,exit_side,dirs):
        C,V = self.C,self.V
        path = self.arm(dirs)
        pair = (path.entry,path.exit)
        legs = (exit_side,)
        field = {pair:self.pair_field(path.plain)}
        w = V.value(legs,fields=field)
        d = C.site_raw(legs,field)+V.value(legs,fields={pair:self.pair_field(path.marked)})
        for i in sorted(set(path.left_fields)|set(path.right_fields)):
            f = path.left_fields.get(i,0)+path.right_fields.get(i,0)
            d += V.value(legs,i,{pair:self.pair_field(f)})
        z = [V.value(legs,i,field) for i in EDGES]
        return w,d,z

    def dumbbell(self,bridge,left,right):
        C = self.C
        w,d,z = self.lobe(bridge,left)
        v,e,y = self.lobe(bridge^2,right)
        norm = dot(w,v)
        deriv = dot(w,e)+dot(d,v)-C.b[bridge]*norm
        deriv += sum(dot(z[a],y[b])*c for a,b,c in link_entries(bridge))
        return norm,deriv

    def theta(self,bridge,left,right):
        C,V = self.C,self.V
        L,R = self.arm(left),self.arm(right)
        a = (L.entry,R.entry,bridge)
        b = (L.exit,R.exit,bridge^2)
        B,T = V.value(a),V.value(b)
        envB = angle(T,L.plain.T,R.plain.T)
        norm = dot(B,envB)
        d = dot(C.site_raw(a),envB)
        del envB
        envT = angle(B,L.plain,R.plain)
        d += dot(C.site_raw(b),envT)
        del envT
        d -= C.b[bridge]*norm
        d += dot(angle(B,L.marked,R.plain),T)
        d += dot(angle(B,L.plain,R.marked),T)
        central = list(link_entries(bridge))
        for spin in sorted(set(L.left_fields)|set(R.left_fields)|{a for a,_,_ in central}):
            marked = V.value(a,spin)
            if spin in L.left_fields:
                d += dot(angle(marked,L.left_fields[spin],R.plain),T)
            if spin in R.left_fields:
                d += dot(angle(marked,L.plain,R.left_fields[spin]),T)
            if spin in {a for a,_,_ in central}:
                lifted = angle(marked,L.plain,R.plain)
                for sp1,sp2,coeff in central:
                    if sp1==spin:
                        d += dot(lifted,V.value(b,sp2))*coeff
                del lifted
            del marked
        for spin in sorted(set(L.right_fields)|set(R.right_fields)):
            marked = V.value(b,spin)
            if spin in L.right_fields:
                d += dot(angle(B,L.right_fields[spin],R.plain),marked)
            if spin in R.right_fields:
                d += dot(angle(B,L.plain,R.right_fields[spin]),marked)
            del marked
        return norm,d

    def full(self,edges):
        paths = branches(edges)
        direct = [p for p in paths if len(p[-1])==1]
        loops = [p for p in paths if p[0]==p[1]]
        if len(paths)==2:
            assert len(loops)==2
            return "bowtie",self.bowtie(paths[0][-1],paths[1][-1])
        require(len(paths)==3 and len(direct)==1,"unexpected short branch topology")
        first,last,(bridge,) = direct[0]
        if loops:
            require(len(loops)==2 and {p[0] for p in loops}=={first,last},
                    "malformed dumbbell decomposition")
            by_vertex = {p[0]:p[-1] for p in loops}
            return "dumbbell",self.dumbbell(bridge,by_vertex[first],by_vertex[last])
        else:
            longer = [p for p in paths if len(p[-1])>1]
            require(all(p[0]==first and p[1]==last for p in longer),
                    "malformed theta decomposition")
            return "theta",self.theta(bridge,longer[0][-1],longer[1][-1])

    def cycle(self,labels):
        if labels not in self.cached_cycles:
            w,d = polygon_values(np.array([labels],dtype=int),self.blocks)
            self.cached_cycles[labels] = w[0],d[0]
        return self.cached_cycles[labels]

    def activity(self,edges):
        kind,(w,d) = self.full(edges)
        # Invert the subset expansion. Proper nonempty leafless subsets
        # are exhaustively enumerated and must each consist only of cycles.
        excluded = [0,0,0]
        for size in range(len(edges)):
            for sub in combinations(edges,size):
                adj = adjacent(sub)
                if any(len(adj[v])==1 for v in adj):
                    continue
                require(all(len(adj[v])==2 for v in adj), "unexpected proper branch core")
                pieces = [{v:adj[v] for v in component} for component in components(adj)]
                require(len(pieces) < len(excluded),"unexpected disconnected proper core")
                excluded[len(pieces)] += 1
                u,e = Ball(1.),Ball(0.)
                for piece in pieces:
                    x,y = self.cycle(cycle_labels(piece))
                    u,e = u*x,e*x+u*y
                w,d = w-u,d-e
        require(excluded=={"theta":[1,3,0],"bowtie":[1,2,0],"dumbbell":[1,2,1]}[kind],
                "incorrect connected or disconnected proper cores")
        return kind,w,d


def report(args):
    graph_list = shape_scan()
    local = Local(args.bits,source=args.source,expected_hash=args.source_sha256)
    context("branches",local,q_down=str(args.q_down),q_up=str(args.q_up),
            first_index=args.start,stop_index=args.stop,total_classes=len(graph_list))
    C = Cavity(local)
    C.solve()
    reduced = reduced_blocks(C)
    checker = BranchChecks(C,reduced)
    square,_ = checker.cycle((3,0,1,2))
    all_z = [Ball(0.) for _ in range(5)]
    for index,edges in enumerate(graph_list):
        if index < args.start or index >= args.stop:
            continue
        begin = monotonic()
        V = tuple(sorted(adjacent(edges)))
        kind,w,d = checker.activity(edges)
        span = max(x for x,y in V)-min(x for x,y in V)+max(y for x,y in V)-min(y for x,y in V)+4
        z = signed_component_bounds(Ball.stack([w]),Ball.stack([d]),len(V),[square_bins(V)],
                                    [span],len(V),square,args.q_down,args.q_up)
        all_z = [a+b for a,b in zip(all_z,z)]
        summary(stage="certified short branch",index=index,kind=kind,edges=len(edges),
                vertices=len(V),w=scalar_interval(w),d=scalar_interval(d),
                wall_seconds=monotonic()-begin)
    summary(stage="short branch budget",start=args.start,stop=args.stop,
            rooted_positive_upper=float(all_z[0].endpoints()[1]),
            rooted_negative_upper=float(all_z[1].endpoints()[1]),
            energy_upper=float(all_z[2].endpoints()[1]),
            boundary_coefficient_upper=float(all_z[3].endpoints()[1]),
            energy_interval_radius_upper=float(all_z[4].endpoints()[1]))


def main():
    opt = argparse.ArgumentParser()
    opt.add_argument("--source",default=SOURCE)
    opt.add_argument("--source-sha256")
    opt.add_argument("--bits",type=int,default=REPAIR_BITS)
    opt.add_argument("--start",type=int,default=0)
    opt.add_argument("--stop",type=int,default=24)
    opt.add_argument("--q-down",type=F,default=F(1,50))
    opt.add_argument("--q-up",type=F,default=F(1,25))
    args = opt.parse_args()
    assert 0 <= args.start < args.stop <= 24
    report(args)


if __name__ == "__main__":
    main()
