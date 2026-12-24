"""Check every finite claim used in the hand proofs of the two lower bounds.

Run with:  python3 check_handproofs.py
No arguments, no imports beyond the standard library.  Prints one line per
claim and ends with PASS or FAIL.

The two lower bounds in the paper are proved by hand, not by search.  Each
hand proof appeals to a finite list of facts about Ferguson's NC: that certain
equations are identities of NC, and that certain single-premise entailments
fail in NC.  This script checks those, and every calculation behind the
seven-valued matrix N7: its tables, the strict maps, and its blocks.  It does
NOT check the lower bounds themselves, which are mathematical arguments about
every matrix.
"""
import itertools, sys

# ---------------------------------------------------------------- NC itself
# Weak Kleene on K = {f, u, t} coded 0, 1, 2.  u is infectious.
def wk_and(a, b):
    if a == 1 or b == 1: return 1
    return 2 if (a == 2 and b == 2) else 0

def wk_or(a, b):
    if a == 1 or b == 1: return 1
    return 2 if (a == 2 or b == 2) else 0

# NC = K x K with the twist: meet is (and, or), join is (or, and), neg swaps.
# Value 3*a + b for the pair <a, b>.  Designated: first coordinate t.
VALS = range(9)
LAB = [x + y for x in 'fut' for y in 'fut']
MEET = [[3 * wk_and(x // 3, y // 3) + wk_or(x % 3, y % 3) for y in VALS] for x in VALS]
JOIN = [[3 * wk_or(x // 3, y // 3) + wk_and(x % 3, y % 3) for y in VALS] for x in VALS]
NEG = [3 * (x % 3) + x // 3 for x in VALS]
DES = frozenset(x for x in VALS if x // 3 == 2)

# ------------------------------------------------------------ term language
# A term is a nested tuple: ('v', i) | ('~', t) | ('&', t, u) | ('|', t, u)
def ev(t, env):
    k = t[0]
    if k == 'v': return env[t[1]]
    if k == '~': return NEG[ev(t[1], env)]
    if k == '&': return MEET[ev(t[1], env)][ev(t[2], env)]
    if k == '|': return JOIN[ev(t[1], env)][ev(t[2], env)]
    raise ValueError(k)

def nvars(t):
    k = t[0]
    if k == 'v': return t[1] + 1
    if k == '~': return nvars(t[1])
    return max(nvars(t[1]), nvars(t[2]))

def show(t):
    k = t[0]
    if k == 'v': return 'pqrz'[t[1]]
    if k == '~': return '~' + show(t[1])
    return '(' + show(t[1]) + k + show(t[2]) + ')'

def is_identity(lhs, rhs):
    n = max(nvars(lhs), nvars(rhs))
    for env in itertools.product(VALS, repeat=n):
        if ev(lhs, env) != ev(rhs, env): return False, env
    return True, None

def entails(lhs, rhs):
    """lhs |=_NC rhs ?  Returns (holds, witness env or None)."""
    n = max(nvars(lhs), nvars(rhs))
    for env in itertools.product(VALS, repeat=n):
        if ev(lhs, env) in DES and ev(rhs, env) not in DES: return False, env
    return True, None

V = lambda i: ('v', i)
NOT = lambda a: ('~', a)
AND = lambda a, b: ('&', a, b)
OR = lambda a, b: ('|', a, b)

p, q, z = V(0), V(1), V(2)
r = lambda a, w: AND(w, OR(w, a))        # r_a(w) = w & (w | a)

ok = True
def claim(name, good, extra=''):
    global ok
    if not good: ok = False
    print(f"  [{'ok ' if good else 'FAIL'}] {name}{extra}")

print('NC: basic sanity')
claim('NC is a De Morgan bisemilattice (idempotent, commutative, associative,',
      all(MEET[x][x] == x and JOIN[x][x] == x and NEG[NEG[x]] == x for x in VALS)
      and all(MEET[x][y] == MEET[y][x] and JOIN[x][y] == JOIN[y][x]
              and NEG[MEET[x][y]] == JOIN[NEG[x]][NEG[y]] for x in VALS for y in VALS)
      and all(MEET[x][MEET[y][w]] == MEET[MEET[x][y]][w]
              and JOIN[x][JOIN[y][w]] == JOIN[JOIN[x][y]][w]
              and MEET[x][JOIN[y][w]] == JOIN[MEET[x][y]][MEET[x][w]]
              and JOIN[x][MEET[y][w]] == MEET[JOIN[x][y]][JOIN[x][w]]
              for x in VALS for y in VALS for w in VALS))
print('       De Morgan, both distributive laws)')

print('\nSection 4.3: the identities governing r_a')
claim('(i)   r_a(z) = z | (z & a)', is_identity(r(p, z), OR(z, AND(z, p)))[0])
claim('(ii)  r_{a&b} = r_a o r_b', is_identity(r(AND(p, q), z), r(p, r(q, z)))[0])
claim('(ii)  r_{a|b} = r_a o r_b', is_identity(r(OR(p, q), z), r(p, r(q, z)))[0])
claim('(iii) r_{~a}(z) = ~ r_a(~z)', is_identity(r(NOT(p), z), NOT(r(p, NOT(z))))[0])
claim('(iv)  r_a(a) = a', is_identity(r(p, p), p)[0])
claim('      absorption FAILS in NC (so blocks are proper)',
      not is_identity(r(q, p), p)[0])

print('\nSection 4.4: the lemma on four values in one block (s, t here are d, e there)')
P, Q = AND(p, NOT(p)), OR(q, NOT(q))
sig, tau = r(Q, P), r(P, Q)
h, w = entails(sig, tau)
claim('sigma |= tau FAILS in NC', not h,
      f'  (witness p={LAB[w[0]]}, q={LAB[w[1]]}, sigma={LAB[ev(sig, w)]}, tau={LAB[ev(tau, w)]})')
claim('(a) [sigma] = [tau]      (z&(z|sigma) = z&(z|tau))', is_identity(r(sig, z), r(tau, z))[0])
claim('(b) [sigma] is ~-fixed   (z&(z|sigma) = z&(z|~sigma))', is_identity(r(sig, z), r(NOT(sig), z))[0])
claim('(c) sigma & ~sigma = sigma   (so s <= ~s)', is_identity(AND(sig, NOT(sig)), sig)[0])
claim('(d) ~tau & tau = ~tau        (so ~t <= t)', is_identity(AND(NOT(tau), tau), NOT(tau))[0])

print('\nSection 4.4: the lemma that gives a value to start from')
C = AND(q, NOT(q))
X = AND(p, C)
h, w = entails(X, OR(X, NOT(X)))
claim('x |= x | ~x FAILS in NC', not h,
      f'  (witness p={LAB[w[0]]}, q={LAB[w[1]]}, x={LAB[ev(X, w)]}, x|~x={LAB[ev(OR(X, NOT(X)), w)]})')
claim('[c] is ~-fixed for c = q & ~q', is_identity(r(C, z), r(NOT(C), z))[0])
claim('[c] <= [x]   (r_c o r_x = r_x)', is_identity(r(C, r(X, z)), r(X, z))[0])
claim('[x] = [p] join [c]   (since x = p & c)', is_identity(r(X, z), r(p, r(C, z)))[0])

print('\nEntailments of NC used elsewhere in the paper')
for name, lhs, rhs, want in [
        ('simplification  A & B |= A', AND(p, q), p, True),
        ('A |= ~~A', p, NOT(NOT(p)), True),
        ('de Morgan ~(A&B) |= ~A|~B', NOT(AND(p, q)), OR(NOT(p), NOT(q)), True),
        ('A |= A | B  (addition) FAILS', p, OR(p, q), False),
        ('A | B |= B  FAILS', OR(p, q), q, False),
        ('A |= A & (A | B)  FAILS', p, AND(p, OR(p, q)), False),
        ('A & (A | B) |= A', AND(p, OR(p, q)), p, True)]:
    claim(name, entails(lhs, rhs)[0] == want)

print('\nAdjunction and the two readings')
claim('D_NC is closed under meet (adjunction holds in NC)',
      all(MEET[x][y] in DES for x in DES for y in DES))
claim('D_NC is an up-set of the meet order',
      all((MEET[x][y] in DES) <= (x in DES and y in DES) for x in VALS for y in VALS))

print('\nThe blocks of NC itself (the bound 4+2+2+1 = 9 is attained)')
blocks = {}
for a in VALS:
    blocks.setdefault(tuple(MEET[w][JOIN[w][a]] for w in VALS), []).append(a)
sizes = sorted((len(b) for b in blocks.values()), reverse=True)
claim('NC has blocks of sizes 4, 2, 2, 1', sizes == [4, 2, 2, 1], f'  (got {sizes})')
for key, b in sorted(blocks.items(), key=lambda kv: -len(kv[1])):
    fixed = tuple(MEET[w][JOIN[w][NEG[b[0]]]] for w in VALS) == key
    print(f"        {{{', '.join(LAB[x] for x in b)}}}"
          f"{' ' * (18 - len(', '.join(LAB[x] for x in b)))}"
          f"~-fixed: {str(fixed):5s} designated: "
          f"{{{', '.join(LAB[x] for x in b if x in DES)}}}")

print('\nRemark in Section 3.1: Zach (2023) p. 162, displayed formulas against the tables')
cm = [[3 * wk_and(x // 3, y // 3) + wk_and(x % 3, y % 3) for y in VALS] for x in VALS]
cj = [[3 * wk_or(x // 3, y // 3) + wk_or(x % 3, y % 3) for y in VALS] for x in VALS]
dm = sum(1 for x in VALS for y in VALS if cm[x][y] != MEET[x][y])
dj = sum(1 for x in VALS for y in VALS if cj[x][y] != JOIN[x][y])
claim('componentwise conjunction differs from the tables in 18 cells', dm == 18, f'  (got {dm})')
claim('componentwise disjunction differs from the tables in 18 cells', dj == 18, f'  (got {dj})')
claim('componentwise reading violates De Morgan (so we read it as a slip)',
      any(NEG[cm[x][y]] != cj[NEG[x]][NEG[y]] for x in VALS for y in VALS))

print('\nThe matrices FDE, AC2, FC and N7 (Section 3)')
# FDE values as (first mark, second mark); AC2 values as the set of undefined marks.
MARKS = {'T': 'tf', 'F': 'ft', 'B': 'tt', 'N': 'ff'}
UNDEF = {'n': frozenset(), 't': frozenset({0}), 'f': frozenset({1}), 'b': frozenset({0, 1})}
FROM_MARKS = {m: k for k, m in MARKS.items()}
FROM_UNDEF = {u: k for k, u in UNDEF.items()}
m_and = lambda a, b: 'u' if 'u' in a + b else ('f' if 'f' in a + b else 't')
m_or = lambda a, b: 'u' if 'u' in a + b else ('t' if 't' in a + b else 'f')
nc_and = lambda x, y: m_and(x[0], y[0]) + m_or(x[1], y[1])
nc_or = lambda x, y: m_or(x[0], y[0]) + m_and(x[1], y[1])
NCV = [a + b for a in 'fut' for b in 'fut']
claim('NC by marks agrees with the tables used above',
      all(NCV.index(nc_and(NCV[x], NCV[y])) == MEET[x][y]
          and NCV.index(nc_or(NCV[x], NCV[y])) == JOIN[x][y] for x in VALS for y in VALS)
      and all(NCV.index(NCV[x][::-1]) == NEG[x] and (NCV[x][0] == 't') == (x in DES) for x in VALS))
fde_and = lambda x, y: FROM_MARKS[nc_and(MARKS[x], MARKS[y])]
fde_or = lambda x, y: FROM_MARKS[nc_or(MARKS[x], MARKS[y])]
fde_not = lambda x: FROM_MARKS[MARKS[x][::-1]]
ac_op = lambda x, y: FROM_UNDEF[UNDEF[x] | UNDEF[y]]
ac_not = lambda x: {'t': 'f', 'f': 't'}.get(x, x)
FC = [x + y for x in 'TFBN' for y in 'ntfb']
fc_and = lambda v, w: fde_and(v[0], w[0]) + ac_op(v[1], w[1])
fc_or = lambda v, w: fde_or(v[0], w[0]) + ac_op(v[1], w[1])
fc_not = lambda v: fde_not(v[0]) + ac_not(v[1])
des_fde, des_ac = set('TB'), set('nf')
des_fc = {v for v in FC if v[0] in des_fde and v[1] in des_ac}
N7 = [v for v in FC if v[0] == 'N' or v[1] == 'b']
des_n7 = {v for v in N7 if v[0] in des_fde or v[1] in des_ac}
claim('N7 is the 7 pairs xy with x = N or y = b, closed under the operations of FC',
      len(N7) == 7 and all(fc_and(v, w) in N7 and fc_or(v, w) in N7 for v in N7 for w in N7)
      and all(fc_not(v) in N7 for v in N7))
claim('the designated values of N7 are Bb, Tb, Nn, Nf', des_n7 == {'Bb', 'Tb', 'Nn', 'Nf'})
ORDER = 'Fb Nb Bb Tb Nn Nt Nf'.split()
T_AND = """Fb Fb Fb Fb Fb Fb Fb/Fb Nb Fb Nb Nb Nb Nb/Fb Fb Bb Bb Fb Fb Fb/Fb Nb Bb Tb Nb Nb Nb/
Fb Nb Fb Nb Nn Nt Nf/Fb Nb Fb Nb Nt Nt Nb/Fb Nb Fb Nb Nf Nb Nf"""
T_OR = """Fb Nb Bb Tb Nb Nb Nb/Nb Nb Tb Tb Nb Nb Nb/Bb Tb Bb Tb Tb Tb Tb/Tb Tb Tb Tb Tb Tb Tb/
Nb Nb Tb Tb Nn Nt Nf/Nb Nb Tb Tb Nt Nt Nb/Nb Nb Tb Tb Nf Nb Nf"""
rows = lambda s: [r.split() for r in s.split('/')]
claim('the tables printed in the paper are these operations',
      all(rows(T_AND)[i][j] == fc_and(a, b) and rows(T_OR)[i][j] == fc_or(a, b)
          for i, a in enumerate(ORDER) for j, b in enumerate(ORDER))
      and [fc_not(a) for a in ORDER] == 'Tb Nb Bb Fb Nn Nf Nt'.split())
def strict(dom, g, a, o, n, d, a2, o2, n2, d2):
    return (all(g(a(x, y)) == a2(g(x), g(y)) and g(o(x, y)) == o2(g(x), g(y)) for x in dom for y in dom)
            and all(g(n(x)) == n2(g(x)) and (x in d) == (g(x) in d2) for x in dom))
F4 = (fde_and, fde_or, fde_not, des_fde); A4 = (ac_op, ac_op, ac_not, des_ac)
C16 = (fc_and, fc_or, fc_not, des_fc); S7 = (fc_and, fc_or, fc_not, des_n7)
claim('x -> xb is a strict map FDE -> N7', strict('TFBN', lambda x: x + 'b', *F4, *S7))
claim('y -> Ny is a strict map AC2 -> N7', strict('ntfb', lambda y: 'N' + y, *A4, *S7))
claim('x -> xn is a strict map FDE -> FC', strict('TFBN', lambda x: x + 'n', *F4, *C16))
claim('y -> By is a strict map AC2 -> FC', strict('ntfb', lambda y: 'B' + y, *A4, *C16))
h_map = lambda v: ''.join('u' if i in UNDEF[v[1]] else MARKS[v[0]][i] for i in (0, 1))
claim('h (write u over the undefined marks) is a strict map from FC onto NC',
      strict(FC, h_map, *C16, nc_and, nc_or, lambda x: x[::-1], {x for x in NCV if x[0] == 't'})
      and {h_map(v) for v in FC} == set(NCV))
claim('Bb and Nf are designated in N7 but Bb & Nf = Fb is not',
      {'Bb', 'Nf'} <= des_n7 and fc_and('Bb', 'Nf') == 'Fb' and 'Fb' not in des_n7)
b7 = {}
for a in ORDER:
    b7.setdefault(tuple(fc_and(z, fc_or(z, a)) for z in ORDER), []).append(a)
claim('N7 has the blocks drawn in Figure 2',
      sorted(b7.values()) == sorted([['Fb', 'Nb', 'Bb', 'Tb'], ['Nn'], ['Nt'], ['Nf']]))

print('\n' + ('PASS' if ok else 'FAIL'))
sys.exit(0 if ok else 1)
