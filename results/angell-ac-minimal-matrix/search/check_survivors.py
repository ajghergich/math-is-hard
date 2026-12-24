"""Check that every seven-valued survivor of the search is N7 up to renaming.

usage: python3 check_survivors.py search.txt      (the output of ./acsearch 1 8 > search.txt)
N7 is built here from FDE and AC2, as in Section 3.2 of the paper.
"""
import itertools
import re
import sys

MARKS = {'T': 'tf', 'F': 'ft', 'B': 'tt', 'N': 'ff'}
UNDEF = {'n': '', 't': '1', 'f': '2', 'b': '12'}
back = {m: x for x, m in MARKS.items()}
fde_and = lambda x, y: back[min(MARKS[x][0], MARKS[y][0]) + max(MARKS[x][1], MARKS[y][1])]
ac_op = lambda x, y: next(k for k, u in UNDEF.items() if set(u) == set(UNDEF[x] + UNDEF[y]))
VALS = 'Fb Nb Bb Tb Nn Nt Nf'.split()
MEET = [[VALS.index(fde_and(a[0], b[0]) + ac_op(a[1], b[1])) for b in VALS] for a in VALS]
NEG = [VALS.index(dict(T='F', F='T').get(a[0], a[0]) + dict(t='f', f='t').get(a[1], a[1])) for a in VALS]
DES = {i for i, a in enumerate(VALS) if a[0] in 'TB' or a[1] in 'nf'}
SEVEN = range(7)


def is_n7(neg, des, meet):
    return any(all(p[neg[x]] == NEG[p[x]] for x in SEVEN)
               and {p[x] for x in des} == DES
               and all(p[meet[x][y]] == MEET[p[x]][p[y]] for x in SEVEN for y in SEVEN)
               for p in itertools.permutations(SEVEN))


seen = bad = 0
for line in open(sys.argv[1]):
    m = re.match(r'SURVIVOR-(\w+) n=7 neg=(\d+) D=(\d+) meet=(\S+)', line)
    if not m:
        continue
    seen += 1
    if m.group(1) != 'single' or not is_n7([int(c) for c in m.group(2)], {int(c) for c in m.group(3)},
                                          [[int(c) for c in row] for row in m.group(4).split('/')]):
        bad += 1
        print('NOT N7:', line.strip())
print(seen, 'labelled seven-valued survivors,', bad, 'not isomorphic to N7')
print('PASS' if seen and not bad else 'FAIL')
sys.exit(0 if seen and not bad else 1)
