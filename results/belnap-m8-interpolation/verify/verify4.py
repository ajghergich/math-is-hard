"""Addendum: the two plain-language facts the note leans on."""
from itertools import product
from verify import E, IX, meet, join, neg, imp, fus, leq, des, ev, sigma, alpha, ok
R8 = range(8)
nonidem = [E[x] for x in R8 if fus[x][x] != x]
print('non-idempotent elements (x.x != x):', nonidem, '-> their squares:',
      [E[fus[IX[c]][IX[c]]] for c in nonidem])
bad = [(E[q], E[r]) for q, r in product(R8, R8)
       if des[ev(alpha, {'y': q, 'z': r})] == (meet[q][r] == IX['~av~b'])]
ok('alpha is undesignated exactly when y & z = ~av~b', not bad)
bad2 = [E[q] for q in R8 if (meet[q][neg[q]] != IX['0']) != (E[q] in {'a', '~a', 'b', '~b'})]
ok('y & ~y != 0 exactly for y in {a, ~a, b, ~b}', not bad2)
print('sigma(x=b, y=a): y&~y =', E[meet[IX['a']][neg[IX['a']]]],
      '; b . ~a =', E[fus[IX['b']][IX['~a']]])
print('alpha(y=1, z=~av~b): y&z =', E[meet[IX['1']][IX['~av~b']]],
      '; its square =', E[fus[IX['~av~b']][IX['~av~b']]],
      '; 1 -> ~av~b =', E[imp[IX['1']][IX['~av~b']]])
print('order check: designated = up(a&b)?',
      all(des[x] == leq[IX['a&b']][x] for x in R8))
# subalgebras of size 2 and the two copies
print('<a> closure table:', {('~', 'a'): E[neg[IX['a']]], ('a->a'): E[imp[IX['a']][IX['a']]],
      ('a->~a'): E[imp[IX['a']][IX['~a']]], ('~a->a'): E[imp[IX['~a']][IX['a']]],
      ('~a->~a'): E[imp[IX['~a']][IX['~a']]]})
