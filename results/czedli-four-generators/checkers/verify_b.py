#!/usr/bin/env python3
"""Checker B: replays the straight-line certificates from checker A using a
different representation (frozensets of pairs for Quo, frozensets of blocks
for Equ), with generators re-typed here from the lead text, and compares the
result with universes enumerated by a different method.
Usage: verify_b.py CERT_DIR
"""
import itertools, json, sys
D = sys.argv[1]

# ---------- Quo(4) ----------
P = [(i, j) for i in range(1, 5) for j in range(1, 5)]
DIAG = frozenset((i, i) for i in range(1, 5))
def is_qo(R):
    if not DIAG <= R: return False
    for (a, b) in R:
        for (c, d) in R:
            if b == c and (a, d) not in R: return False
    return True
U4 = set()
for m in range(1 << 16):  # all 65536 binary relations on 4 points
    R = frozenset(P[t] for t in range(16) if m >> t & 1)
    if is_qo(R): U4.add(R)
def qjoin(R, S):
    T = set(R | S)
    while True:
        new = {(a, d) for (a, b) in T for (c, d) in T if b == c} - T
        if not new: return frozenset(T)
        T |= new
def qmeet(R, S): return R & S
G4 = [frozenset(DIAG | set(p)) for p in (
    [(2,1),(2,4),(3,1),(4,1),(4,2)],
    [(1,2),(2,1),(3,4),(4,3)],
    [(1,3),(1,4),(2,3),(4,1),(4,3)],
    [(1,2),(1,3),(1,4),(3,2),(3,4)])]
c4 = json.load(open(D + '/quo4_cert.json'))
L = list(G4)
for op, a, b in c4['steps']:
    L.append((qmeet if op == 'meet' else qjoin)(L[a], L[b]))
res4 = {'universe': len(U4), 'gens_in_universe': all(g in U4 for g in G4),
        'steps': len(c4['steps']), 'distinct': len(set(L)) == len(L),
        'replay_equals_universe': set(L) == U4}

# ---------- Equ(7) ----------
def partitions(s):
    if not s: yield []; return
    first, rest = s[0], s[1:]
    for p in partitions(rest):
        yield [[first]] + p
        for i in range(len(p)):
            yield p[:i] + [[first] + p[i]] + p[i+1:]
def canon(blocks): return frozenset(frozenset(b) for b in blocks if b)
U7 = {canon(p) for p in partitions(list(range(7)))}
def emeet(X, Y): return canon(a & b for a in X for b in Y)
def ejoin(X, Y):
    parent = {x: x for x in range(7)}
    def f(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    for B in list(X) + list(Y):
        B = sorted(B)
        for x in B[1:]:
            parent[f(x)] = f(B[0])
    cl = {}
    for x in range(7): cl.setdefault(f(x), set()).add(x)
    return canon(cl.values())
G7 = [canon(b) for b in (
    [{0,2,6},{1,5},{3,4}],
    [{0,1},{2,5},{3},{4,6}],
    [{0},{1,4},{2,3},{5},{6}],
    [{0,3},{1},{2},{4},{5},{6}])]
c7 = json.load(open(D + '/equ7_cert.json'))
L = list(G7)
for op, a, b in c7['steps']:
    L.append((emeet if op == 'meet' else ejoin)(L[a], L[b]))
res7 = {'universe': len(U7), 'gens_in_universe': all(g in U7 for g in G7),
        'block_counts': [len(g) for g in G7], 'steps': len(c7['steps']),
        'distinct': len(set(L)) == len(L), 'replay_equals_universe': set(L) == U7}
# broken control: a certificate with one step's operation flipped must fail
bad = list(c7['steps']); k = len(bad) // 2
bad[k] = ('join' if bad[k][0] == 'meet' else 'meet', bad[k][1], bad[k][2])
L = list(G7)
for op, a, b in bad:
    L.append((emeet if op == 'meet' else ejoin)(L[a], L[b]))
res7['flipped_step_control_still_passes'] = (len(set(L)) == len(L) and set(L) == U7)
print(json.dumps({'Quo4': res4, 'Equ7': res7}, indent=1))
