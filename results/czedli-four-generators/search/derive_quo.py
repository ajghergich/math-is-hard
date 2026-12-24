"""Short derivation for Quo(4).  By Kulin's Lemma (Czedli 2410.15328, Lemma 1.1)
a sublattice of Quo(A), |A|>=3, that properly contains Equ(A) is all of Quo(A).
By Lemma 1.3 it is enough to reach the four equivalence-atoms of a 4-cycle.
So we search for a short straight-line derivation of those four atoms."""
import sys, os, random, itertools, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'checkers'))
from lat import diag, tclose

N = 4
def rel(pairs):
    R = diag(N)
    for (x, y) in pairs: R |= 1 << ((x-1)*N + (y-1))
    return R
W = [[(2,1),(2,4),(3,1),(4,1),(4,2)], [(1,2),(2,1),(3,4),(4,3)],
     [(1,3),(1,4),(2,3),(4,1),(4,3)], [(1,2),(1,3),(1,4),(3,2),(3,4)]]
GENS = [rel(p) for p in W]

def is_trans(R): return tclose(R, N) == R
def is_sym(R):
    return all(((R>>(i*N+j))&1) == ((R>>(j*N+i))&1) for i in range(N) for j in range(N))
U = [R | diag(N) for R in range(1 << (N*N)) if is_trans(R | diag(N))]
U = sorted(set(U))
assert len(U) == 355, len(U)
US = set(U)
assert all(g in US for g in GENS)
assert any(not is_sym(g) for g in GENS)

def pairs_of(R):
    return sorted((i+1, j+1) for i in range(N) for j in range(N)
                  if i != j and (R>>(i*N+j))&1)
def show(R):
    p = pairs_of(R)
    return '{' + ','.join('%d%d' % t for t in p) + '}' if p else '{}'

def eqatom(x, y): return rel([(x,y),(y,x)])

depth = {g: 0 for g in GENS}
known = list(GENS); d = 0
while len(depth) < 355:
    d += 1; new = {}
    for a in known:
        for b in known:
            if depth[a] != d-1 and depth[b] != d-1: continue
            for x in (a & b, tclose(a | b, N)):
                if x not in depth: new[x] = d
    if not new: break
    depth.update(new); known = list(depth)
order = sorted(US, key=lambda x: (depth[x], x))
pos = {x: k for k, x in enumerate(order)}
parents = {x: [] for x in US}
for ii, a in enumerate(order):
    for jj in range(ii+1):
        b = order[jj]
        for op, x in (('meet', a & b), ('join', tclose(a | b, N))):
            if pos[x] > ii: parents[x].append((op, a, b))

def greedy(targets, built, rng):
    built = set(built); prog = []; rem = list(targets)
    while rem:
        best = None
        for t in rem:
            if t in built: best = (0, t, []); break
            cost = {}; choice = {}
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
            need = []; seen = set()
            def walk(x):
                if x in built or x in seen: return
                seen.add(x); op, a, b = choice[x]; walk(a); walk(b); need.append((op, a, b, x))
            walk(t); c = len(need)
            if best is None or c < best[0] or (c == best[0] and rng.random() < 0.3):
                best = (c, t, need)
        if best is None: return None
        c, t, need = best
        for s in need: prog.append(s); built.add(s[3])
        built.add(t); rem.remove(t)
    return prog

def prune(prog, targets):
    need = set(targets); keep = []
    for s in reversed(prog):
        if s[3] in need: keep.append(s); need.add(s[1]); need.add(s[2])
    return list(reversed(keep))

cycles = []
for perm in itertools.permutations(range(2, N+1)):
    if perm[0] > perm[-1]: continue
    cyc = (1,) + perm
    cycles.append((cyc, tuple(sorted(eqatom(cyc[k], cyc[(k+1) % N]) for k in range(N)))))
rng = random.Random(7)
best = None
for trial in range(int(sys.argv[1]) if len(sys.argv) > 1 else 200):
    cyc, atoms = cycles[rng.randrange(len(cycles))]
    tg = list(atoms); rng.shuffle(tg)
    p = greedy(tg, GENS, rng)
    if p is None: continue
    p = prune(p, atoms)
    if best is None or len(p) < len(best[0]): best = (p, cyc, atoms); print('trial',trial,'cycle',cyc,'steps',len(p), file=sys.stderr)
prog, cyc, atoms = best
json.dump({'cycle': list(cyc), 'steps': [[op,a,b,x] for op,a,b,x in prog]}, open('best_quo4.json','w'))
print('BEST Quo(4): cycle', cyc, 'steps', len(prog))
for k,(op,a,b,x) in enumerate(prog,1):
    print('%3d  %s = %s %s %s' % (k, show(x), show(a), '^' if op=='meet' else 'v', show(b)))
print('--- generators ---')
for i,g in enumerate(GENS,1): print('  R%d = %s  symmetric=%s' % (i, show(g), is_sym(g)))
