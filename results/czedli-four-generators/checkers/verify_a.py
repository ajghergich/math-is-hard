#!/usr/bin/env python3
"""Checker A (independent of the scout's code).
Relations on {0..n-1} as Python int bitmasks, bit i*n+j means (i,j) in R.
Meet = intersection; join = reflexive-transitive closure of the union.
Generation = closure of the given set under BINARY meet and join only
(0 and 1 are NOT added), i.e. the sublattice generated in the usual sense.
Also writes a straight-line certificate: each new element = op(a,b) of earlier ones.
"""
import itertools, json, sys

def diag(n):
    return sum(1 << (i*n+i) for i in range(n))

def tclose(R, n):
    # Warshall on bit rows
    rows = [(R >> (i*n)) & ((1 << n) - 1) for i in range(n)]
    for k in range(n):
        bk = 1 << k
        rk = rows[k]
        for i in range(n):
            if rows[i] & bk:
                rows[i] |= rk
    out = 0
    for i in range(n):
        out |= rows[i] << (i*n)
    return out

def is_transitive(R, n):
    return tclose(R, n) == R

def all_quasiorders(n):
    d = diag(n)
    off = [i*n+j for i in range(n) for j in range(n) if i != j]
    res = []
    for m in range(1 << len(off)):
        R = d
        for t, b in enumerate(off):
            if m >> t & 1:
                R |= 1 << b
        if is_transitive(R, n):
            res.append(R)
    return res

def all_equivalences(n):
    # restricted growth strings
    res = []
    def rec(s, mx):
        if len(s) == n:
            R = 0
            for i in range(n):
                for j in range(n):
                    if s[i] == s[j]:
                        R |= 1 << (i*n+j)
            res.append(R)
            return
        for c in range(mx + 2):
            rec(s + [c], max(mx, c))
    rec([0], 0)
    return res

def generate(gens, n, cert=None):
    S = list(dict.fromkeys(gens))
    seen = set(S)
    idx = {x: i for i, x in enumerate(S)}
    jcache = {}
    i = 0
    # process elements in order; combine element i with all elements j<=i
    while i < len(S):
        a = S[i]
        for j in range(i + 1):
            b = S[j]
            m = a & b
            if m not in seen:
                seen.add(m); idx[m] = len(S); S.append(m)
                if cert is not None: cert.append(('meet', idx[a], idx[b]))
            u = a | b
            J = jcache.get(u)
            if J is None:
                J = tclose(u, n); jcache[u] = J
            if J not in seen:
                seen.add(J); idx[J] = len(S); S.append(J)
                if cert is not None: cert.append(('join', idx[a], idx[b]))
        i += 1
    return S

def rel_from_pairs(pairs, n, base1=True):
    R = diag(n)
    for (x, y) in pairs:
        if base1: x, y = x - 1, y - 1
        R |= 1 << (x*n+y)
    return R

def eq_from_blocks(blocks, n, base=0):
    R = 0
    for B in blocks:
        for x in B:
            for y in B:
                R |= 1 << ((x-base)*n+(y-base))
    return R

def blnum(R, n):
    seen = set(); c = 0
    for i in range(n):
        if i in seen: continue
        c += 1
        for j in range(n):
            if R >> (i*n+j) & 1: seen.add(j)
    return c

if __name__ == '__main__':
    out = {}
    # ---------- universes ----------
    Q = {n: all_quasiorders(n) for n in (1, 2, 3, 4)}
    E = {n: all_equivalences(n) for n in range(1, 8)}
    out['quo_sizes'] = {n: len(Q[n]) for n in Q}
    out['equ_sizes'] = {n: len(E[n]) for n in E}
    # sanity: equivalences are exactly symmetric quasiorders for n<=4
    for n in (1, 2, 3, 4):
        sym = [R for R in Q[n] if all(((R >> (i*n+j)) & 1) == ((R >> (j*n+i)) & 1) for i in range(n) for j in range(n))]
        assert sorted(sym) == sorted(E[n]), n

    # ---------- Quo(4) witness ----------
    W = [[(2,1),(2,4),(3,1),(4,1),(4,2)],
         [(1,2),(2,1),(3,4),(4,3)],
         [(1,3),(1,4),(2,3),(4,1),(4,3)],
         [(1,2),(1,3),(1,4),(3,2),(3,4)]]
    gens = [rel_from_pairs(p, 4) for p in W]
    Q4 = set(Q[4])
    out['quo4_gens_are_quasiorders'] = [g in Q4 for g in gens]
    out['quo4_gens_distinct'] = len(set(gens)) == 4
    cert = []
    S = generate(gens, 4, cert)
    out['quo4_closure_size'] = len(S)
    out['quo4_closure_equals_Quo4'] = set(S) == Q4
    out['quo4_closure_contains_bottom_top'] = (diag(4) in set(S), (1 << 16) - 1 in set(S))
    json.dump({'gens': gens, 'n': 4, 'steps': cert}, open(sys.argv[1] + '/quo4_cert.json', 'w'))
    # negative controls: every 3-subset of the witness fails (Quo(n) not 3-generated, n>=3)
    out['quo4_witness_3subsets_closure_sizes'] = [len(generate(list(c), 4)) for c in itertools.combinations(gens, 3)]
    # negative control: perturb one generator (drop one pair -> may or may not be quasiorder)
    # ---------- Quo(3): 4-generated, not 3-generated (Lemma 1.1) ----------
    Q3 = Q[3]; Q3s = set(Q3)
    n3gen3 = sum(1 for c in itertools.combinations(Q3, 3) if len(generate(list(c), 3)) == len(Q3))
    out['quo3_num_generating_3subsets'] = n3gen3
    n3gen4 = 0
    for c in itertools.combinations(Q3, 4):
        if len(generate(list(c), 3)) == len(Q3):
            n3gen4 += 1
    out['quo3_num_generating_4subsets'] = n3gen4

    # ---------- Equ(7) witness ----------
    mus = [[{0,2,6},{1,5},{3,4}],
           [{0,1},{2,5},{3},{4,6}],
           [{0},{1,4},{2,3},{5},{6}],
           [{0,3},{1},{2},{4},{5},{6}]]
    eg = [eq_from_blocks(b, 7) for b in mus]
    E7 = set(E[7])
    # each listed block family must be a partition of {0..6}
    out['equ7_blocks_partition'] = [sorted(x for B in b for x in B) == list(range(7)) for b in mus]
    out['equ7_gens_in_Equ7'] = [g in E7 for g in eg]
    out['equ7_blnums'] = [blnum(g, 7) for g in eg]
    cert7 = []
    S7 = generate(eg, 7, cert7)
    out['equ7_closure_size'] = len(S7)
    out['equ7_closure_equals_Equ7'] = set(S7) == E7
    json.dump({'gens': eg, 'n': 7, 'steps': cert7}, open(sys.argv[1] + '/equ7_cert.json', 'w'))
    out['equ7_witness_3subsets_closure_sizes'] = [len(generate(list(c), 7)) for c in itertools.combinations(eg, 3)]

    # ---------- Equ(6) Czedli Lemma 2.5 positive control ----------
    c6 = [[{1,2},{3},{4,5},{6}], [{1},{2},{3,4},{5},{6}], [{1,3},{2,4},{5,6}], [{1,4,6},{2,3,5}]]
    g6 = [eq_from_blocks(b, 6, base=1) for b in c6]
    out['equ6_lemma25_blnums'] = [blnum(g, 6) for g in g6]
    out['equ6_lemma25_closure'] = (len(generate(g6, 6)), len(E[6]))
    # ---------- Czedli Lemma 2.6 (|A|=9) positive control skipped: Bell(9)=21147 ----------
    # ---------- Remark 2.2 negative part: |A|<6 exhaustive ----------
    rem = {}
    for n in (4, 5):
        byk = {}
        for R in E[n]:
            byk.setdefault(blnum(R, n), []).append(R)
        for k in range(1, n - 2):
            cnt = tot = 0
            for t in itertools.product(byk[k], byk[k+1], byk[k+2], byk[k+3]):
                tot += 1
                if len(generate(list(t), n)) == len(E[n]):
                    cnt += 1
            rem[f'n={n},window={k}..{k+3}'] = (cnt, tot)
    out['remark22_small_exhaustive(generating,total)'] = rem
    print(json.dumps(out, indent=1, default=str))
