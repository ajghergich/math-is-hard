"""List all nonsimple connected leafless square-grid cores through nine edges."""
from collections import defaultdict
from itertools import combinations,product
from budget import polygons

DIR=[(-1,0),(0,-1),(1,0),(0,1)]


def edge(a,b):
    return tuple(sorted((a,b)))


def translate(E,dx,dy):
    return tuple(sorted(edge((x+dx,y+dy),(u+dx,v+dy)) for (x,y),(u,v) in E))


def shift(E):
    return translate(E,-min(x for ((x,y),(u,v)) in E),-min(min(y,v) for ((x,y),(u,v)) in E))


def rotated(E):
    return shift(tuple(edge((-y,x),(-v,u)) for (x,y),(u,v) in E))


def verts(E):
    return set(sum((list(e) for e in E),[]))


def poly(seq):
    x,y=0,0
    out=[]
    for i,j in seq:
        dx,dy=DIR[j]
        out.append(edge((x,y),(x+dx,y+dy)))
        x,y=x+dx,y+dy
    return shift(out)


def enumerate_cores(N=9):
    # Every connected graph of cycle rank two is two cycles sharing vertices
    # or a pair of disjoint cycles joined by a bridge path. The latter has
    # at most one bridge at this cutoff.
    assert N<=9
    cycles=[poly(S) for S in polygons(N//2*2)]
    g={}
    for A,B in product(cycles,repeat=2):
        if set(A)==set(B) and len(A)==8:continue
        for a,b in product(verts(A),verts(B)):
            for dx,dy in [(0,0)]+(DIR if len(A)+len(B)<N else []):
                C=translate(B,a[0]-b[0]+dx,a[1]-b[1]+dy)
                E=set(A)|set(C)
                if dx or dy:
                    E.add(edge(a,(a[0]+dx,a[1]+dy)))
                if len(E)>N or len(E)-len(verts(E))!=1:continue
                G=shift(E)
                counted=[]
                for c in cycles:
                    if len(c)>=len(E):continue
                    v0=min(verts(c))
                    for v in verts(G):
                        t=translate(c,v[0]-v0[0],v[1]-v0[1])
                        if set(t).issubset(set(G)):
                            counted.append(t)
                covered=set().union(*(set(t) for t in counted))
                if any(sum(v in e for e in G)<2 for v in verts(G)):continue
                g[G]=tuple(sorted(counted,key=len))
    groups={}
    for E in sorted(g):
        orbit=[]
        U=E
        for _ in range(4):
            orbit.append(U)
            U=rotated(U)
        if E==min(orbit):
            groups[E]=(len(set(orbit)),g[E])
    return sorted(groups.items(),key=lambda z:(len(z[0]),z[0]))


def adjacency(E):
    adj=defaultdict(list)
    for a,b in E:
        adj[a].append(b);adj[b].append(a)
    return adj


def paths(E):
    adj=adjacency(E)
    nodes=sorted(x for x in adj if len(adj[x])>2)
    used=set()
    out=[]
    for v in nodes:
        for u in sorted(adj[v]):
            if edge(v,u) in used:continue
            seq=[v,u]
            while seq[-1] not in nodes:
                seq.append(next(y for y in adj[seq[-1]] if y!=seq[-2]))
            for a,b in zip(seq,seq[1:]):used.add(edge(a,b))
            out.append(tuple(DIR.index((b[0]-a[0],b[1]-a[1])) for a,b in zip(seq,seq[1:])))
    assert used==set(E)
    return sorted(out,key=len)


if __name__=='__main__':
    groups=enumerate_cores()
    print("translation classes",sum(n for E,(n,cyc) in groups))
    for i,(E,(n,cyc)) in enumerate(groups):
        print('group',i,'edges',len(E),'placements',n,'cycles',list(map(len,cyc)),
              'paths',paths(E))
