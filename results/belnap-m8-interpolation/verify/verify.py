"""Independent re-verification for the note, built ONLY from the tables printed in
Swirydowicz, ILLC report LP-95-03, section 2 "The Belnap matrix M_8", printed p. 4
(PDF page 6), read off the scan by the writer of the note.  No import from the
earlier agents' code.
"""
from itertools import product, permutations

E = ['0', 'a', '~a', 'b', '~b', 'a&b', '~av~b', '1']       # column order as printed
IX = {e: i for i, e in enumerate(E)}
IMP_PRINTED = {                                            # row -> col, as printed
    '0':      '1  1  1  1  1  1      1       1',
    'a':      '0  a  ~a 0  0  0      ~a      1',
    '~a':     '0  a  a  0  0  0      a       1',
    'b':      '0  0  0  b  ~b 0      ~b      1',
    '~b':     '0  0  0  b  b  0      b       1',
    'a&b':    '0  a  ~a b  ~b a&b    ~av~b   1',
    '~av~b':  '0  0  0  0  0  0      a&b     1',
    '1':      '0  0  0  0  0  0      0       1'}
NEG_PRINTED = {'0': '1', 'a': '~a', 'b': '~b', 'a&b': '~av~b'}   # printed half
NEG = dict(NEG_PRINTED); NEG.update({v: k for k, v in NEG_PRINTED.items()})  # rest by involution
DES_PRINTED = {'a', 'b', 'a&b', '1'}                        # printed in the matrix definition
# lattice from the printed Hasse diagram: atoms ~a, a&b, ~b ; coatoms a, ~av~b, b
ATOMS = {'0': set(), '~a': {'~a'}, 'a&b': {'a&b'}, '~b': {'~b'},
         'a': {'~a', 'a&b'}, 'b': {'a&b', '~b'}, '~av~b': {'~a', '~b'},
         '1': {'~a', 'a&b', '~b'}}
INV = {frozenset(v): k for k, v in ATOMS.items()}

imp = [[IX[v] for v in IMP_PRINTED[r].split()] for r in E]
neg = [IX[NEG[e]] for e in E]
meet = [[IX[INV[frozenset(ATOMS[x] & ATOMS[y])]] for y in E] for x in E]
join = [[IX[INV[frozenset(ATOMS[x] | ATOMS[y])]] for y in E] for x in E]
fus = [[neg[imp[x][neg[y]]] for y in range(8)] for x in range(8)]
leq = [[meet[x][y] == x for y in range(8)] for x in range(8)]
des = [leq[imp[x][x]][x] for x in range(8)]                 # t-free tau: x->x <= x

ok = lambda s, v: print(('PASS  ' if v else '**FAIL**  ') + s)
R8 = range(8)

print('=== the matrix, from the printed tables ===')
print('designated by (x->x) <= x :', sorted(E[i] for i in R8 if des[i]))
ok('designated set agrees with the printed one {a, b, a&b, 1}',
   {E[i] for i in R8 if des[i]} == DES_PRINTED)
t = IX['a&b']
ok('a&b is a fusion unit and designated = up(a&b)',
   all(fus[t][x] == x for x in R8) and all(des[x] == leq[t][x] for x in R8))

bad = []
for x, y, z in product(R8, R8, R8):
    if meet[x][meet[y][z]] != meet[meet[x][y]][z]: bad.append('meet-assoc')
    if join[x][join[y][z]] != join[join[x][y]][z]: bad.append('join-assoc')
    if meet[x][join[y][z]] != join[meet[x][y]][meet[x][z]]: bad.append('distributivity')
    if fus[x][fus[y][z]] != fus[fus[x][y]][z]: bad.append('fusion-assoc')
    if fus[x][join[y][z]] != join[fus[x][y]][fus[x][z]]: bad.append('fusion-join')
    if leq[fus[x][y]][z] != leq[y][imp[x][z]]: bad.append('residuation')
for x, y in product(R8, R8):
    if meet[x][y] != meet[y][x] or join[x][y] != join[y][x]: bad.append('lattice-comm')
    if meet[x][join[x][y]] != x or join[x][meet[x][y]] != x: bad.append('absorption')
    if fus[x][y] != fus[y][x]: bad.append('fusion-comm')
    if neg[meet[x][y]] != join[neg[x]][neg[y]]: bad.append('De Morgan')
for x in R8:
    if neg[neg[x]] != x: bad.append('involution')
    if not leq[x][fus[x][x]]: bad.append('square-increasing')
ok('all De Morgan monoid axioms hold (unit a&b)', not bad)
if bad: print('   failures:', sorted(set(bad)))

# --- R is sound on this matrix: MP, adjunction, axioms A1-A13 of LP-95-03 sec. 1
A, B, C = 'A', 'B', 'C'
I = lambda p, q: ('>', p, q); N = lambda p: ('~', p)
An = lambda p, q: ('&', p, q); Or = lambda p, q: ('|', p, q)
AX = [I(A, A), I(I(A, B), I(I(B, C), I(A, C))), I(A, I(I(A, B), B)), I(I(A, I(A, B)), I(A, B)),
      I(An(A, B), A), I(An(A, B), B), I(An(I(A, B), I(A, C)), I(A, An(B, C))),
      I(A, Or(A, B)), I(B, Or(A, B)), I(An(I(A, B), I(C, B)), I(Or(A, C), B)),
      I(An(A, Or(B, C)), Or(An(A, B), C)), I(I(A, N(B)), I(B, N(A))), I(N(N(A)), A)]

def ev(term, env):
    if isinstance(term, str): return env[term]
    if term[0] == '~': return neg[ev(term[1], env)]
    u, v = ev(term[1], env), ev(term[2], env)
    return {'&': meet, '|': join, '>': imp, '*': fus}[term[0]][u][v]

ok('modus ponens preserves designation',
   all(des[q] for p, q in product(R8, R8) if des[p] and des[imp[p][q]]))
ok('adjunction preserves designation',
   all(des[meet[p][q]] for p, q in product(R8, R8) if des[p] and des[q]))
failax = [k + 1 for k, f in enumerate(AX)
          if not all(des[ev(f, {'A': p, 'B': q, 'C': r})] for p, q, r in product(R8, R8, R8))]
ok('axioms A1-A13 of R are all valid', not failax)
if failax: print('   failing:', failax)

# --- the witness
sigma = ('*', 'x', ('&', 'y', ('~', 'y')))
yz = ('&', 'y', 'z')
alpha = ('>', ('*', yz, yz), yz)
pad = ('&', ('&', sigma, ('>', 'y', 'y')), ('>', 'z', 'z'))
phi = ('>', pad, alpha)

print('\n=== half 1: the entailment ===')
n_des = sum(1 for p, q in product(R8, R8) if des[ev(sigma, {'x': p, 'y': q})])
badphi = [(E[p], E[q], E[r]) for p, q, r in product(R8, R8, R8)
          if not des[ev(phi, {'x': p, 'y': q, 'z': r})]]
ok('phi = [sigma & (y->y) & (z->z)] -> alpha is valid: 512 valuations, 0 failures', not badphi)
print('   sigma designated at', n_des, 'of the 64 (x,y) pairs, i.e.', n_des * 8,
      'of the 512 (x,y,z) valuations')
plain = [(E[p], E[q], E[r]) for p, q, r in product(R8, R8, R8)
         if not des[ev(('>', sigma, alpha), {'x': p, 'y': q, 'z': r})]]
print('   control: plain sigma -> alpha fails at', len(plain), 'valuations, e.g.', plain[:3])
bad1 = [(E[p], E[q], E[r]) for p, q, r in product(R8, R8, R8)
        if des[ev(sigma, {'x': p, 'y': q})] and not des[ev(alpha, {'y': q, 'z': r})]]
ok('sigma entails alpha in the matrix directly (no counterexample in 512)', not bad1)
# and each padding conjunct is needed on its own
for drop, nm in ((('&', sigma, ('>', 'z', 'z')), 'drop (y->y)'),
                 (('&', sigma, ('>', 'y', 'y')), 'drop (z->z)')):
    f = [1 for p, q, r in product(R8, R8, R8) if not des[ev(('>', drop, alpha), {'x': p, 'y': q, 'z': r})]]
    print('   control:', nm, '-> fails at', len(f), 'valuations')

print('\n=== half 2: no interpolant ===')
sv = ev(sigma, {'x': IX['b'], 'y': IX['a']})
print('   sigma(x=b, y=a) =', E[sv], '; designated:', des[sv])
def generated(seed):
    S = {seed}
    while True:
        T = set(S)
        for p in S:
            T.add(neg[p])
            for q in S:
                for op in (meet, join, imp): T.add(op[p][q])
        if T == S: return S
        S = T
ga, g1 = generated(IX['a']), generated(IX['1'])
print('   <a> =', sorted(E[i] for i in ga), '  <1> =', sorted(E[i] for i in g1))
h = {IX['a']: IX['1'], IX['~a']: IX['0']}
is_iso = (set(h) == ga and set(h.values()) == g1
          and all(h[neg[p]] == neg[h[p]] for p in ga)
          and all(h[op[p][q]] == op[h[p]][h[q]] for op in (meet, join, imp, fus)
                  for p in ga for q in ga))
ok('a |-> 1, ~a |-> 0 is an isomorphism <a> -> <1>', is_iso)
ok('it preserves and reflects designation', all(des[p] == des[h[p]] for p in ga))
av = ev(alpha, {'y': IX['1'], 'z': IX['~av~b']})
print('   alpha(y=1, z=~av~b) =', E[av], '; designated:', des[av])

# exhaustive enumeration of one-variable term functions on a list of algebras
def yterms(algs):
    U = [(k, b) for k, A in enumerate(algs) for b in range(A[0])]
    base = tuple(b for _, b in U)
    funcs = {base}; hist = [1]
    while True:
        new = set()
        for f in funcs:
            r = tuple(algs[k][3][f[i]] for i, (k, _) in enumerate(U))
            if r not in funcs: new.add(r)
        for f in funcs:
            for g in funcs:
                for oi in (1, 2, 4):
                    r = tuple(algs[k][oi][f[i]][g[i]] for i, (k, _) in enumerate(U))
                    if r not in funcs: new.add(r)
        if not new:
            return U, funcs, hist
        funcs |= new; hist.append(len(funcs))

M8 = (8, meet, join, neg, imp, des)        # (n, meet, join, neg, imp, des)
U, funcs, hist = yterms([M8])
Ds = {frozenset(i for i, (k, _) in enumerate(U) if M8[5][f[i]]) for f in funcs}
S = frozenset(i for i, (k, b) in enumerate(U)
              if any(M8[5][ev(sigma, {'x': p, 'y': b})] for p in range(M8[0])))
T = frozenset(i for i, (k, b) in enumerate(U)
              if all(M8[5][ev(alpha, {'y': b, 'z': p})] for p in range(M8[0])))
print('   one-variable term functions on M:', len(funcs), ' cumulative by depth', hist,
      ' distinct designated sets:', len(Ds))
ok('S subset T (so sigma entails alpha, again)', S <= T)
print('   S = {y : sigma can be designated} =', sorted(E[U[i][1]] for i in S))
print('   T = {y : alpha designated for every z} =', sorted(E[U[i][1]] for i in T))
inter = [D for D in Ds if S <= D <= T]
ok('no one-variable term function interpolates', not inter)
print('   the least designated set among term functions containing S is',
      sorted(E[U[i][1]] for i in min((D for D in Ds if S <= D), key=len)))
