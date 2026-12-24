"""Check the Lemma of §2.4 directly, and the two facts its proof uses."""
import sys, os, json, itertools
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'checkers'))
from lat import all_equ, tclose, blnum, eq_from_blocks, diag, at
out = {}
for n in (4, 5, 6):
    U = all_equ(n); ix = {R: i for i, R in enumerate(U)}
    ZERO = diag(n); ONE = (1 << (n*n)) - 1
    M = [[ix[U[i] & U[j]] for j in range(len(U))] for i in range(len(U))]
    J = [[ix[tclose(U[i] | U[j], n)] for j in range(len(U))] for i in range(len(U))]
    def closure(seed):
        S = list(dict.fromkeys(seed)); seen = set(S); i = 0
        while i < len(S):
            x = S[i]
            for j in range(i+1):
                y = S[j]
                for z in (M[x][y], J[x][y]):
                    if z not in seen: seen.add(z); S.append(z)
            i += 1
        return len(seen)
    iz, io = ix[ZERO], ix[ONE]
    # (a) the Lemma's conclusion, checked over every 4-subset containing 0_A or 1_A
    bad = []
    rest = [i for i in range(len(U)) if i not in (iz, io)]
    for special in (iz, io):
        for c in itertools.combinations([i for i in range(len(U)) if i != special], 3):
            if closure((special,) + c) == len(U): bad.append((special,) + c)
    out['n%d_4subsets_with_bottom_or_top_that_generate' % n] = len(bad)
    # (b) Equ(A) minus top is not closed under join: the two partitions named in the proof
    mu = eq_from_blocks([list(range(n-1)), [n-1]], n) | ZERO
    nu = eq_from_blocks([[0], list(range(1, n))], n) | ZERO
    out['n%d_named_pair_joins_to_top' % n] = (tclose(mu | nu, n) == ONE
                                              and mu != ONE and nu != ONE)
    # (c) Equ(A) minus bottom is not closed under meet: two atoms
    a1, a2 = at(0, 1, n) | ZERO, at(0, 2, n) | ZERO
    out['n%d_two_atoms_meet_to_bottom' % n] = ((a1 & a2) == ZERO
                                               and a1 != ZERO and a2 != ZERO)
print(json.dumps(out, indent=1))
