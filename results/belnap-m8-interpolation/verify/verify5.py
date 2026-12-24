# Checks prompted by the Opus 5.6 review: a hand proof of half 1, and what the
# constants t and f buy when premise and conclusion share one variable.
from itertools import product, permutations
from verify import E, IX, meet, join, neg, imp, fus, leq, des, ev, sigma, alpha, ok
R8 = range(8)

print('\n=== the hand proof of half 1 ===')
t1 = ('>', ('&', ('>', 'p', 'q'), ('>', 'r', 's')), ('>', ('&', 'p', 'r'), ('&', 'q', 's')))
ok('(t1) (p->q)&(r->s) -> (p&r -> q&s) is valid in M',
   all(des[ev(t1, {'p': p, 'q': q, 'r': r, 's': s})] for p, q, r, s in product(R8, repeat=4)))
ok('-> is order-reversing in its first argument',
   all(leq[imp[v][w]][imp[u][w]] for u, v, w in product(R8, repeat=3) if leq[u][v]))
ok('designation is upward closed',
   all(des[w] for u, w in product(R8, R8) if des[u] and leq[u][w]))
ok('0 absorbs fusion: 0.x = 0 for every x', all(fus[IX['0']][x] == IX['0'] for x in R8))
ok('0 -> x is designated for every x', all(des[imp[IX['0']][x]] for x in R8))
ok('case 1: every element other than ~av~b is idempotent',
   all(fus[x][x] == x for x in R8 if x != IX['~av~b']))
ok('case 2: y&z = ~av~b forces y&~y = 0',
   all(meet[q][neg[q]] == IX['0'] for q in R8 if any(meet[q][r] == IX['~av~b'] for r in R8)))

print('\n=== with t and f: premise and conclusion sharing ONE variable ===')
t, f = IX['a&b'], IX['~av~b']
auts = [p for p in permutations(R8)
        if all(p[neg[x]] == neg[p[x]] for x in R8)
        and all(p[imp[x][y]] == imp[p[x]][p[y]] and p[meet[x][y]] == meet[p[x]][p[y]]
                for x in R8 for y in R8)]
print('   automorphisms of M:', len(auts),
      [{E[x]: E[p[x]] for x in R8 if p[x] != x} for p in auts])
Top = ('~', ('>', 'f', ('~', 'f')))
Bot = ('~', Top)
D = lambda u: ('*', Top, ('&', u, 't'))
Eqq = lambda u, v: D(('&', ('>', u, v), ('>', v, u)))
EV = lambda term, b: ev(term, {'y': b, 't': t, 'f': f})
ok('f.f = 1 and its negation is 0',
   all(EV(Top, b) == IX['1'] and EV(Bot, b) == IX['0'] for b in R8))
ok('D(y) = 1 exactly when y is designated, else 0',
   all(EV(D('y'), b) == (IX['1'] if des[b] else IX['0']) for b in R8))
ok('Eq(y,c) = 1 exactly when y = c, for each nameable constant c',
   all(EV(Eqq('y', c), b) == (IX['1'] if EV(c, b) == b else IX['0'])
       for c in (Bot, 't', 'f', Top) for b in R8))
ind = {'0': Eqq('y', Bot), 'a&b': Eqq('y', 't'), '~av~b': Eqq('y', 'f'), '1': Eqq('y', Top)}
ind['ab'] = ('&', D('y'), ('~', ('|', Eqq('y', 't'), Eqq('y', Top))))
ind['nanb'] = ('~', ('|', ('|', ind['0'], ind['a&b']),
                     ('|', ('|', ind['~av~b'], ind['1']), ind['ab'])))
orb = {'0': {'0'}, 'a&b': {'a&b'}, '~av~b': {'~av~b'}, '1': {'1'},
       'ab': {'a', 'b'}, 'nanb': {'~a', '~b'}}
ok('each orbit has a 0/1-valued indicator term built from y, t and f',
   all(all((EV(ind[k], IX[e]) == IX['1']) == (e in orb[k]) for e in E) for k in ind))
inv = [S for k in range(256) for S in [frozenset(i for i in R8 if k >> i & 1)]
       if all(frozenset(p[i] for i in S) == S for p in auts)]
print('   subsets of M invariant under every automorphism:', len(inv))
def term_for(S):
    ks = [k for k in ind if all(IX[e] in S for e in orb[k])]
    if not ks: return Bot
    out = ind[ks[0]]
    for k in ks[1:]: out = ('|', out, ind[k])
    return out
ok('every invariant subset is the designated set of such a term',
   all(frozenset(b for b in R8 if des[EV(term_for(S), b)]) == S for S in inv))
Sset = frozenset(b for b in R8
                 if any(des[ev(sigma, {'x': p, 'y': b, 't': t, 'f': f})] for p in R8))
ok('S for our own witness is automorphism-invariant', Sset in inv)
print('   So in the language with t and f, whenever a premise in x,y and a conclusion')
print('   in y,z satisfy S subset T in M, the term for S interpolates. No pair sharing')
print('   exactly ONE variable can refute the DIP for the matrix M in that language.')

print('\n=== two more facts the hand proof uses ===')
ok('u -> v is designated exactly when u <= v (Swirydowicz, Theorem 2(ii))',
   all(des[imp[u][v]] == leq[u][v] for u in R8 for v in R8))
ok('~av~b <= y only for y in {~av~b, 1}',
   [E[y] for y in R8 if leq[IX['~av~b']][y]] == ['~av~b', '1'] or
   sorted(E[y] for y in R8 if leq[IX['~av~b']][y]) == sorted(['~av~b', '1']))
ok('y in {~av~b, 1} gives y & ~y = 0',
   all(meet[y][neg[y]] == IX['0'] for y in (IX['~av~b'], IX['1'])))
