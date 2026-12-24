"""Orbit counts for the dumped generating sets, using group generators and BFS."""
import sys, os, json, itertools
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'checkers'))
from lat import all_equ, tclose, diag
out = {}

def orbit_classes(sets, images):
    """sets: list of sorted index tuples.  images: list of index->index maps."""
    members = set(sets)
    seen = set(); classes = []
    for c in sets:
        if c in seen: continue
        comp = {c}; stack = [c]
        while stack:
            x = stack.pop()
            for im in images:
                y = tuple(sorted(im[i] for i in x))
                if y not in comp:
                    comp.add(y); stack.append(y)
        classes.append(len(comp)); seen |= comp
    return classes, seen

# ---------- Equ(7), window 3,4,5,6 ----------
N = 7
U = all_equ(N); ix = {R: i for i, R in enumerate(U)}
def permute(R, p, n):
    o = 0
    for a in range(n):
        for b in range(n):
            if R >> (a*n+b) & 1: o |= 1 << (p[a]*n + p[b])
    return o
# adjacent transpositions generate S_7
gens = []
for k in range(N-1):
    p = list(range(N)); p[k], p[k+1] = p[k+1], p[k]
    gens.append([ix[permute(U[i], p, N)] for i in range(len(U))])
sets7 = [tuple(sorted(map(int, l.split()))) for l in open('equ7_w3456.txt')]
out['equ7_generating_sets'] = len(sets7)
cls, seen = orbit_classes(sets7, gens)
out['equ7_classes_under_relabelling'] = len(cls)
out['equ7_class_sizes'] = sorted(cls, reverse=True)
out['equ7_orbits_cover_every_set'] = (len(seen) == len(sets7))
out['equ7_class_sizes_sum'] = sum(cls)
print(json.dumps(out, indent=1))

# ---------- Quo(4): orbits under relabelling and arrow reversal ----------
import itertools as _it
N4 = 4
def all_quo(n):
    D = diag(n)
    off = [(a, b) for a in range(n) for b in range(n) if a != b]
    res = set()
    for mask in range(1 << len(off)):
        R = D
        for k, (a, b) in enumerate(off):
            if mask >> k & 1: R |= 1 << (a*n + b)
        if tclose(R, n) == R: res.add(R)
    return sorted(res)
QU = all_quo(N4); assert len(QU) == 355
ixq = {R: i for i, R in enumerate(QU)}
def rev(R, n):
    o = 0
    for a in range(n):
        for b in range(n):
            if R >> (a*n+b) & 1: o |= 1 << (b*n + a)
    return o
gq = []
for k in range(N4-1):
    p = list(range(N4)); p[k], p[k+1] = p[k+1], p[k]
    gq.append([ixq[permute(QU[i], p, N4)] for i in range(355)])
gq.append([ixq[rev(QU[i], N4)] for i in range(355)])          # reversal
sets4 = [tuple(sorted(map(int, l.split()))) for l in open('quo4_all.txt')]
res4 = {'quo4_generating_sets': len(sets4)}
cls4, seen4 = orbit_classes(sets4, gq)
res4['quo4_classes_under_relabel_and_reversal'] = len(cls4)
res4['quo4_class_sizes'] = sorted(cls4, reverse=True)
res4['quo4_orbits_cover_every_set'] = (len(seen4) == len(sets4))
res4['quo4_class_sizes_sum'] = sum(cls4)
# antichain test: no generator contained in another
def antichain(c):
    return all(not (QU[a] & QU[b] in (QU[a], QU[b]))
               for a, b in _it.combinations(c, 2))
res4['quo4_all_generating_sets_are_antichains'] = all(antichain(c) for c in sets4)
res4['quo4_non_antichain_examples'] = [list(c) for c in sets4 if not antichain(c)][:3]
print(json.dumps(res4, indent=1))
