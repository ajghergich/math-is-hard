"""Independent verifier for the certificates written by indep2.c.
usage: python3 verify_certs.py certs.txt
NC is built here from the twist formula over weak Kleene (not from the table the C code parsed).
Each certificate is re-checked by evaluating the printed formulas over ALL valuations of p,q."""
import sys, itertools

def wk_and(a, b):
    if 'u' in (a, b): return 'u'
    return 't' if a == b == 't' else 'f'
def wk_or(a, b):
    if 'u' in (a, b): return 'u'
    return 't' if 't' in (a, b) else 'f'
NCV = [a + b for a in 'fut' for b in 'fut']
NC = dict(
    meet=lambda x, y: wk_and(x[0], y[0]) + wk_or(x[1], y[1]),
    join=lambda x, y: wk_or(x[0], y[0]) + wk_and(x[1], y[1]),
    neg=lambda x: x[1] + x[0],
    des=lambda x: x[0] == 't', vals=NCV)

def parse(s):
    s = s.replace(' ', '')
    pos = 0
    def expr():
        nonlocal pos
        c = s[pos]
        if c in 'pq': pos += 1; return c
        if c == '~': pos += 1; return ('~', expr())
        if c == '(':
            pos += 1; a = expr(); op = s[pos]; pos += 1; b = expr()
            assert s[pos] == ')'; pos += 1
            return (op, a, b)
        raise ValueError(s[pos:])
    t = expr(); assert pos == len(s); return t

def ev(t, M, env, memo):
    key = id(t)
    if isinstance(t, str): return env[t]
    if key in memo: return memo[key]
    if t[0] == '~': r = M['neg'](ev(t[1], M, env, memo))
    elif t[0] == '&': r = M['meet'](ev(t[1], M, env, memo), ev(t[2], M, env, memo))
    else: r = M['join'](ev(t[1], M, env, memo), ev(t[2], M, env, memo))
    memo[key] = r; return r

def entails(M, prem, concl):
    for p, q in itertools.product(M['vals'], repeat=2):
        env = {'p': p, 'q': q}; memo = {}
        if all(M['des'](ev(g, M, env, memo)) for g in prem) and not M['des'](ev(concl, M, env, memo)):
            return False
    return True

def alg_from(line):
    parts = dict(x.split('=', 1) for x in line.split() if '=' in x)
    n = int(parts['n']); neg = [int(c) for c in parts['neg'].split(',')]
    meet = [[int(c) for c in row] for row in parts['meet'].split('/')]
    D = set(int(c) for c in parts['D'].split(','))
    join = [[neg[meet[neg[x]][neg[y]]] for y in range(n)] for x in range(n)]
    r = range(n)
    # sanity: DMBL axioms and up-set
    assert all(meet[x][x] == x and neg[neg[x]] == x for x in r)
    assert all(meet[x][y] == meet[y][x] for x in r for y in r)
    assert all(meet[x][meet[y][z]] == meet[meet[x][y]][z] and meet[x][join[y][z]] == join[meet[x][y]][meet[x][z]] for x in r for y in r for z in r)
    assert all(y in D for x in D for y in r if meet[x][y] == x)
    return dict(meet=lambda x, y: meet[x][y], join=lambda x, y: join[x][y], neg=lambda x: neg[x],
                des=lambda x: x in D, vals=list(r)), all(meet[x][y] in D for x in D for y in D)

lines = open(sys.argv[1]).read().split('\n')
i = 0; stats = {}; bad = 0; maxprem = 0
while i < len(lines):
    l = lines[i]
    if not l.startswith('CERT'): i += 1; continue
    kind = l.split()[1]; A, isfilt = alg_from(l); i += 1
    if kind.startswith('M'):
        np_ = int(lines[i].split()[1]); i += 1
        prem = [parse(lines[i + k].strip()[2:]) for k in range(np_)]; i += np_
        concl = parse(lines[i].strip()[2:]); i += 1
        maxprem = max(maxprem, np_)
        assert isfilt
        if kind == 'M1': ok = entails(A, prem, concl) and not entails(NC, prem, concl)
        else: ok = entails(NC, prem, concl) and not entails(A, prem, concl)
    else:
        a = parse(lines[i].strip()[2:]); b = parse(lines[i + 1].strip()[2:]); i += 2
        if kind == 'S1': ok = entails(A, [a], b) and not entails(NC, [a], b)
        else: ok = entails(NC, [a], b) and not entails(A, [a], b)
    stats[kind] = stats.get(kind, 0) + 1
    if not ok: bad += 1; print('BAD CERT', l)
print('verified', sum(stats.values()), 'certificates', stats, '| failures:', bad, '| max premises after minimisation:', maxprem)
