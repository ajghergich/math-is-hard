#!/usr/bin/env python3
"""Checker C: operation-table closure (indices into the universe), used to
reproduce Czedli's published computer counts as controls and to re-find
Equ(7) consecutive-block-count generating tuples independently by sampling.
Reuses the universe builders of checker A only for enumeration (sizes are
checked against Bell numbers / OEIS A000798)."""
import random, sys, time, itertools, json
sys.path.insert(0, sys.argv[1])
import verify_a as A

def tables(U, n):
    ix = {R: i for i, R in enumerate(U)}
    N = len(U)
    M = [[ix[U[i] & U[j]] for j in range(N)] for i in range(N)]
    J = [[ix[A.tclose(U[i] | U[j], n)] for j in range(N)] for i in range(N)]
    return ix, M, J

def closure_size(gs, M, J):
    S = list(dict.fromkeys(gs)); inS = set(S); i = 0
    while i < len(S):
        a = S[i]; Ma = M[a]; Ja = J[a]
        for j in range(i + 1):
            b = S[j]
            m = Ma[b]
            if m not in inS: inS.add(m); S.append(m)
            u = Ja[b]
            if u not in inS: inS.add(u); S.append(u)
        i += 1
    return len(S)

out = {}
t0 = time.time()
# exact counts of 4-element generating sets of Equ(4), Equ(5) (Czedli 2020 files: 50, 5305)
for n in (4, 5):
    U = A.all_equivalences(n); ix, M, J = tables(U, n)
    out[f'equ{n}_num_4gen_sets'] = sum(1 for c in itertools.combinations(range(len(U)), 4) if closure_size(list(c), M, J) == len(U))
# Quo(3) exact (cross-check with checker A's 30)
U = A.all_quasiorders(3); ix, M, J = tables(U, 3)
out['quo3_num_4gen_sets'] = sum(1 for c in itertools.combinations(range(len(U)), 4) if closure_size(list(c), M, J) == len(U))
# Quo(4) witness via tables
U = A.all_quasiorders(4); ix, M, J = tables(U, 4)
W = [[(2,1),(2,4),(3,1),(4,1),(4,2)], [(1,2),(2,1),(3,4),(4,3)], [(1,3),(1,4),(2,3),(4,1),(4,3)], [(1,2),(1,3),(1,4),(3,2),(3,4)]]
out['quo4_witness_closure_tables'] = (closure_size([ix[A.rel_from_pairs(p, 4)] for p in W], M, J), len(U))
# Equ(7)
U = A.all_equivalences(7); ix, M, J = tables(U, 7)
out['equ7_tables_built_s'] = round(time.time() - t0, 1)
mus = [[{0,2,6},{1,5},{3,4}], [{0,1},{2,5},{3},{4,6}], [{0},{1,4},{2,3},{5},{6}], [{0,3},{1},{2},{4},{5},{6}]]
out['equ7_witness_closure_tables'] = (closure_size([ix[A.eq_from_blocks(b, 7)] for b in mus], M, J), len(U))
rng = random.Random(20261224)
# control: random 4-subsets of Equ(7); Czedli 2020 reports about 1.57-1.60 % generating
NS = int(sys.argv[2]); hits = 0
for _ in range(NS):
    if closure_size(rng.sample(range(len(U)), 4), M, J) == len(U): hits += 1
out['equ7_random4subsets'] = (hits, NS, round(100 * hits / NS, 3))
# independent re-search in the window 3,4,5,6
byk = {}
for i, R in enumerate(U): byk.setdefault(A.blnum(R, 7), []).append(i)
out['stirling_7k'] = {k: len(v) for k, v in sorted(byk.items())}
found = []; NW = int(sys.argv[3])
for _ in range(NW):
    t = [rng.choice(byk[3]), rng.choice(byk[4]), rng.choice(byk[5]), rng.choice(byk[6])]
    if closure_size(t, M, J) == len(U):
        found.append(t)
def blocks(R):
    seen = set(); bl = []
    for i in range(7):
        if i in seen: continue
        B = sorted(j for j in range(7) if R >> (i*7+j) & 1); seen |= set(B); bl.append(B)
    return bl
out['window3456_samples'] = NW
out['window3456_hits'] = len(found)
out['window3456_first_hits_blocks'] = [[blocks(U[i]) for i in t] for t in found[:3]]
out['total_s'] = round(time.time() - t0, 1)
print(json.dumps(out, indent=1))
