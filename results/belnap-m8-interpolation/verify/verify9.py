"""Readability-driven check: can a constant be written with variables alone?"""
from verify import E, imp, neg, meet, join, des
from itertools import product
R8 = range(8)

# all one-variable term functions, as tuples (f(0),...,f(7))
seen = {tuple(R8)}
frontier = set(seen)
while True:
    new = set()
    for f in frontier:
        new.add(tuple(neg[f[i]] for i in R8))
        for g in seen:
            new.add(tuple(meet[f[i]][g[i]] for i in R8))
            new.add(tuple(join[f[i]][g[i]] for i in R8))
            new.add(tuple(imp[f[i]][g[i]] for i in R8))
            new.add(tuple(imp[g[i]][f[i]] for i in R8))
    new -= seen
    if not new: break
    seen |= new; frontier = new
print('one-variable term functions:', len(seen))
const = [f for f in seen if len(set(f)) == 1]
print('constant ones:', [[E[v] for v in set(f)] for f in const] or 'none')
print('PASS  no formula in one variable is constant' if not const else '**FAIL**')

# the two particular formulas a reader would try
for name, f in (('y v ~y', lambda v: join[v][neg[v]]), ('y -> y', lambda v: imp[v][v]),
                ('y & ~y', lambda v: meet[v][neg[v]])):
    vals = sorted({E[f(v)] for v in R8})
    print(f'   {name:8s} takes the values {vals}')

# many variables: a term constant in n variables restricts to a constant in one
# (substitute the same variable everywhere), so one variable settles it.
print('PASS  substituting one variable for all of them turns an n-variable constant')
print('      into a one-variable constant, so no formula at all is constant')
