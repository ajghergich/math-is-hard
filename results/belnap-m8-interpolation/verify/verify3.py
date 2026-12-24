"""Addendum: the constants argument over HS_t(M) (subalgebras must contain t, f = ~t)."""
from itertools import product
from verify import E, IX, meet, join, neg, imp, des, sigma, alpha, ok
from verify2 import subuniverses, quotients, evA
t, f = IX['a&b'], IX['~av~b']
subs = [S for S in subuniverses(keep=[t, f])]
HS = [(q, S) for S in subs for q in quotients(S)]
print('\n=== constants: HS_t(M) ===')
print('   t-subuniverses:', len(subs), '; quotients:', len(HS), '; sizes', sorted(q[0] for q, _ in HS))
delta = ('*', ('*', 'f', 'f'), ('&', 'y', ('~', 'y')))
bad_sd = bad_da = 0
for q, S in HS:
    # locate t and f inside the quotient by their block labels
    names = q[6]
    ti = [i for i, nm in enumerate(names) if 'a&b' in nm.strip('{}').split(',')][0]
    fi = [i for i, nm in enumerate(names) if '~av~b' in nm.strip('{}').split(',')][0]
    env0 = {'t': ti, 'f': fi}
    for p, b in product(range(q[0]), repeat=2):
        if q[5][evA(q, sigma, dict(env0, x=p, y=b))] and not q[5][evA(q, delta, dict(env0, y=b))]:
            bad_sd += 1
    for b, r in product(range(q[0]), repeat=2):
        if q[5][evA(q, delta, dict(env0, y=b))] and not q[5][evA(q, alpha, dict(env0, y=b, z=r))]:
            bad_da += 1
ok('sigma entails delta over all of HS_t(M) (counterexamples: %d)' % bad_sd, not bad_sd)
ok('delta entails alpha over all of HS_t(M) (counterexamples: %d)' % bad_da, not bad_da)
