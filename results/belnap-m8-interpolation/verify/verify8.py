"""Check Astra Max's shorter padding: [sigma & (w->w)] -> alpha with w = y & z."""
from verify import E, IX, imp, neg, meet, join, fus, des, ev
from itertools import product

R8 = list(range(8))
sigma = ('*', 'x', ('&', 'y', ('~', 'y')))
w     = ('&', 'y', 'z')
alpha = ('>', ('*', w, w), w)

cands = {
    'sigma -> alpha':                        ('>', sigma, alpha),
    '[sigma & (y->y)] -> alpha':             ('>', ('&', sigma, ('>', 'y', 'y')), alpha),
    '[sigma & (z->z)] -> alpha':             ('>', ('&', sigma, ('>', 'z', 'z')), alpha),
    '[sigma & (y->y) & (z->z)] -> alpha':    ('>', ('&', ('&', sigma, ('>', 'y', 'y')), ('>', 'z', 'z')), alpha),
    '[sigma & (w->w)] -> alpha   (ASTRA)':   ('>', ('&', sigma, ('>', w, w)), alpha),
    '[(w->w) & sigma] -> alpha   (ASTRA, swapped)': ('>', ('&', ('>', w, w), sigma), alpha),
    '(w->w) -> alpha  (no sigma)':           ('>', ('>', w, w), alpha),
}
print('failures out of 512 valuations of (x, y, z):')
for name, f in cands.items():
    bad = [(E[a], E[b], E[c]) for a, b, c in product(R8, repeat=3)
           if not des[ev(f, {'x': a, 'y': b, 'z': c})]]
    print(f'  {len(bad):4d}   {name}')
    if name.startswith('(w->w)') and bad:
        print('         e.g.', bad[:3])

# Astra's stated reason: whenever sigma is not bottom (0), w = y & z is idempotent.
print()
bad_idem = []
for a, b, c in product(R8, repeat=3):
    s = ev(sigma, {'x': a, 'y': b, 'z': c})
    wv = meet[b][c]
    if E[s] != '0' and fus[wv][wv] != wv:
        bad_idem.append((E[a], E[b], E[c], E[wv]))
print('sigma != 0  implies  w*w == w :', 'PASS' if not bad_idem else f'**FAIL** {bad_idem[:3]}')

# and the weaker fact actually needed: sigma designated implies w idempotent
bad2 = [(E[a], E[b], E[c]) for a, b, c in product(R8, repeat=3)
        if des[ev(sigma, {'x': a, 'y': b, 'z': c})] and fus[meet[b][c]][meet[b][c]] != meet[b][c]]
print('sigma designated implies w*w == w :', 'PASS' if not bad2 else f'**FAIL** {bad2[:3]}')
