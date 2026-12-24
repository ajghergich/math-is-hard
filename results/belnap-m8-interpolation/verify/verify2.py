"""Part 2 of the independent re-verification: the constants, and the variety-level
(HS(M)) version of the exhaustive one-variable search.  Same printed tables as verify.py."""
from itertools import product
from verify import (E, IX, meet, join, neg, imp, fus, leq, des, ev, sigma, alpha, ok, yterms)

print('\n\n=== what the constants t and f do ===')
t, f = IX['a&b'], IX['~av~b']
print('   t = a&b, f = ~t =', E[f], ';  f.f =', E[fus[f][f]])
delta = ('*', ('*', 'f', 'f'), ('&', 'y', ('~', 'y')))
EV = lambda term, env: ev(term, dict(env, t=t, f=f))
Dd = [b for b in range(8) if des[EV(delta, {'y': b})]]
print('   delta = (f.f).(y & ~y) is designated exactly at', sorted(E[b] for b in Dd))
bad_sd = [(E[p], E[q]) for p, q in product(range(8), repeat=2)
          if des[EV(sigma, {'x': p, 'y': q})] and not des[EV(delta, {'y': q})]]
bad_da = [(E[q], E[r]) for q, r in product(range(8), repeat=2)
          if des[EV(delta, {'y': q})] and not des[EV(alpha, {'y': q, 'z': r})]]
ok('sigma entails delta in M (no counterexample)', not bad_sd)
ok('delta entails alpha in M (no counterexample)', not bad_da)
print('   => with t and f in the language the witness has an interpolant in y alone.')

# --- subalgebras and quotients, constant-free, for the variety-level reading
def subuniverses(keep=None):
    out = []
    for mask in range(1, 1 << 8):
        S = [i for i in range(8) if mask >> i & 1]
        if keep is not None and not all(mask >> k & 1 for k in keep): continue
        if all(mask >> neg[x] & 1 for x in S) and all(
                (mask >> op[x][y] & 1) for op in (meet, join, imp) for x in S for y in S):
            out.append(S)
    return out

def partitions(xs):
    if not xs: yield []; return
    h, rest = xs[0], xs[1:]
    for p in partitions(rest):
        for k in range(len(p)): yield p[:k] + [[h] + p[k]] + p[k + 1:]
        yield [[h]] + p

def quotients(S):
    res = []
    for P in partitions(list(S)):
        cl = {e: k for k, blk in enumerate(P) for e in blk}
        good = all(cl[neg[x]] == cl[neg[y]] and all(
            cl[op[x][w]] == cl[op[y][w]] and cl[op[w][x]] == cl[op[w][y]]
            for op in (meet, join, imp) for w in S)
            for x in S for y in S if cl[x] == cl[y])
        if not good: continue
        k = len(P); rep = [b[0] for b in P]
        qm = [[cl[meet[rep[i]][rep[j]]] for j in range(k)] for i in range(k)]
        qj = [[cl[join[rep[i]][rep[j]]] for j in range(k)] for i in range(k)]
        qi = [[cl[imp[rep[i]][rep[j]]] for j in range(k)] for i in range(k)]
        qn = [cl[neg[rep[i]]] for i in range(k)]
        ql = [[qm[i][j] == i for j in range(k)] for i in range(k)]
        qd = [ql[qi[i][i]][i] for i in range(k)]
        res.append((k, qm, qj, qn, qi, qd, ['{' + ','.join(E[e] for e in b) + '}' for b in P]))
    return res

subs = subuniverses()
HSM = [q for S in subs for q in quotients(S)]
print('\n=== the variety-level reading: HS(M) ===')
print('   subuniverses:', len(subs), '; (subalgebra, congruence) pairs:', len(HSM),
      '; sizes', sorted(A[0] for A in HSM))
print('   M is simple:', len(quotients(list(range(8)))) == 2)

def evA(A, term, env):
    if isinstance(term, str): return env[term]
    if term[0] == '~': return A[3][evA(A, term[1], env)]
    u, v = evA(A, term[1], env), evA(A, term[2], env)
    if term[0] == '*': return A[3][A[4][u][A[3][v]]]
    return {'&': A[1], '|': A[2], '>': A[4]}[term[0]][u][v]

cex = [(A[6], A[6][p], A[6][q], A[6][r]) for A in HSM
       for p, q, r in product(range(A[0]), repeat=3)
       if A[5][evA(A, sigma, {'x': p, 'y': q})] and not A[5][evA(A, alpha, {'y': q, 'z': r})]]
ok('sigma entails alpha in every member of HS(M) (counterexamples: %d)' % len(cex), not cex)

U, funcs, hist = yterms([(A[0], A[1], A[2], A[3], A[4]) for A in HSM])
Ds = {frozenset(i for i, (k, b) in enumerate(U) if HSM[k][5][fn[i]]) for fn in funcs}
S = frozenset(i for i, (k, b) in enumerate(U)
              if any(HSM[k][5][evA(HSM[k], sigma, {'x': p, 'y': b})] for p in range(HSM[k][0])))
T = frozenset(i for i, (k, b) in enumerate(U)
              if all(HSM[k][5][evA(HSM[k], alpha, {'y': b, 'z': p})] for p in range(HSM[k][0])))
print('   |U| =', len(U), '; one-variable term functions over HS(M):', len(funcs),
      ' cumulative by depth', hist, '; distinct designated sets:', len(Ds))
ok('S subset T over HS(M)', S <= T)
ok('no one-variable term function interpolates over HS(M)', not [D for D in Ds if S <= D <= T])
