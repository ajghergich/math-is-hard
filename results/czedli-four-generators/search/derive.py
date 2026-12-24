"""Search for a short straight-line derivation, in Czedli's style, of a
Hamiltonian cycle of atoms of Equ(7) from the four witness generators.
By Czedli 2410.15328 Lemma 1.3 those atoms generate Equ(A), so such a
derivation replaces the 873-step machine certificate."""
import sys, os, random, itertools, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'checkers'))
from lat import *

N = 7
MU = [[[0,2,6],[1,5],[3,4]], [[0,1],[2,5],[3],[4,6]],
      [[0],[1,4],[2,3],[5],[6]], [[0,3],[1],[2],[4],[5],[6]]]
GENS = [eq_from_blocks(b, N) | diag(N) for b in MU]
U = all_equ(N)
assert len(U) == 877
US = set(U)
assert all(g in US for g in GENS)
assert [blnum(g, N) for g in GENS] == [3,4,5,6]

# ---- closure ----
S = list(dict.fromkeys(GENS)); inS = set(S); i = 0
while i < len(S):
    a = S[i]
    for j in range(i+1):
        b = S[j]
        for x in (a & b, tclose(a | b, N)):
            if x not in inS: inS.add(x); S.append(x)
    i += 1
assert inS == US, (len(inS), 877)

# ---- depth ----
depth = {g: 0 for g in GENS}
frontier = list(GENS); d = 0
known = list(GENS)
while len(depth) < 877:
    d += 1
    new = {}
    for a in known:
        for b in known:
            if depth[a] != d-1 and depth[b] != d-1: continue
            for x in (a & b, tclose(a | b, N)):
                if x not in depth: new[x] = d
    depth.update(new); known = list(depth)
MAXD = max(depth.values())

order = sorted(US, key=lambda x: (depth[x], x))
pos = {x: k for k, x in enumerate(order)}

# ---- all parent pairs, respecting the fixed topological order ----
parents = {x: [] for x in US}
L = order
for ii in range(len(L)):
    a = L[ii]
    for jj in range(ii+1):
        b = L[jj]
        for op, x in (('meet', a & b), ('join', tclose(a | b, N))):
            if pos[x] > ii:          # strictly later than both a and b
                parents[x].append((op, a, b))

def derive_cost(targets, built, rng):
    """Greedy: add targets one at a time, cheapest first, sharing what is built."""
    built = set(built)
    prog = []          # (op, a, b, x) in order
    remaining = list(targets)
    while remaining:
        best = None
        for t in remaining:
            if t in built:
                best = (0, t, []); break
            cost = {}
            choice = {}
            for x in order:
                if x in built: cost[x] = 0; continue
                bc = None
                for (op, a, b) in parents[x]:
                    ca, cb = cost.get(a), cost.get(b)
                    if ca is None or cb is None: continue
                    c = ca + cb + 1
                    if bc is None or c < bc: bc = c; choice[x] = (op, a, b)
                if bc is not None: cost[x] = bc
            if t not in cost: continue
            # materialise the chosen sub-DAG
            need = []
            seen = set()
            def walk(x):
                if x in built or x in seen: return
                seen.add(x)
                op, a, b = choice[x]
                walk(a); walk(b); need.append((op, a, b, x))
            walk(t)
            c = len(need)
            if best is None or c < best[0] or (c == best[0] and rng.random() < 0.3):
                best = (c, t, need)
        if best is None: return None
        c, t, need = best
        for step in need:
            prog.append(step); built.add(step[3])
        built.add(t)
        remaining.remove(t)
    return prog

def prune(prog, targets):
    """Drop steps whose results are not needed for the targets."""
    need = set(targets)
    keep = []
    for step in reversed(prog):
        if step[3] in need:
            keep.append(step); need.add(step[1]); need.add(step[2])
    return list(reversed(keep))

cycles = []
for perm in itertools.permutations(range(1, N)):
    if perm[0] > perm[-1]: continue
    cyc = (0,) + perm
    atoms = tuple(sorted(at(cyc[k], cyc[(k+1) % N], N) for k in range(N)))
    cycles.append((cyc, atoms))
print('hamiltonian cycles:', len(cycles), 'max depth:', MAXD, file=sys.stderr)

rng = random.Random(20261224)
best = None
for trial in range(int(sys.argv[1]) if len(sys.argv) > 1 else 40):
    cyc, atoms = cycles[rng.randrange(len(cycles))]
    tg = list(atoms); rng.shuffle(tg)
    p = derive_cost(tg, GENS, rng)
    if p is None: continue
    p = prune(p, atoms)
    if best is None or len(p) < len(best[0]):
        best = (p, cyc, atoms)
        print('trial', trial, 'cycle', cyc, 'steps', len(p), file=sys.stderr)

prog, cyc, atoms = best
json.dump({'cycle': list(cyc), 'steps': [[op, a, b, x] for op, a, b, x in prog]},
          open('best_derivation.json', 'w'))
print('BEST: cycle', cyc, 'steps', len(prog))
for k, (op, a, b, x) in enumerate(prog):
    print('%3d  %s = %s %s %s' % (k+1, pretty(x,N), pretty(a,N), '^' if op=='meet' else 'v', pretty(b,N)))
