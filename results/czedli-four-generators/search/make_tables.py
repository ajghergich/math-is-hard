"""Build the meet and join tables the C programs read.

Writes equ4_tables.txt, equ5_tables.txt, equ6_tables.txt, equ7_tables.txt and
quo4_tables4.txt into the directory given as the first argument (default: here).

Each file is: the number of elements, then one line of block counts (zeros for
the quasiorder file, which has no block counts), then the meet table, then the
join table, each as N rows of N indices.
"""
import sys, os, itertools
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'checkers'))
from lat import all_equ, tclose, blnum, diag

OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))

def write(path, U, n, counts):
    """4-section format: size, block counts, meet table, join table."""
    ix = {R: i for i, R in enumerate(U)}
    with open(path, 'w') as f:
        f.write('%d\n' % len(U))
        f.write(' '.join(str(c) for c in counts) + '\n')
        for i in range(len(U)):
            f.write(' '.join(str(ix[U[i] & U[j]]) for j in range(len(U))) + '\n')
        for i in range(len(U)):
            f.write(' '.join(str(ix[tclose(U[i] | U[j], n)]) for j in range(len(U))) + '\n')
    print('%-22s %d elements' % (os.path.basename(path), len(U)))

for n in (4, 5, 6, 7):
    U = all_equ(n)
    write(os.path.join(OUT, 'equ%d_tables.txt' % n), U, n, [blnum(R, n) for R in U])

def all_quo(n):
    D = diag(n)
    off = [(a, b) for a in range(n) for b in range(n) if a != b]
    res = set()
    for mask in range(1 << len(off)):
        R = D
        for k, (a, b) in enumerate(off):
            if mask >> k & 1: R |= 1 << (a*n + b)
        if tclose(R, n) == R: res.add(R)
    return sorted(res)

Q = all_quo(4)
write(os.path.join(OUT, 'quo4_tables4.txt'), Q, 4, [0]*len(Q))

# count4.c and three_gen.c read a 3-section file for Quo(4): size, meet, join,
# with no block-count line.  Write that too, so every program here finds the
# format it expects.
ix = {R: i for i, R in enumerate(Q)}
with open(os.path.join(OUT, 'quo4_tables.txt'), 'w') as f:
    f.write('%d\n' % len(Q))
    for i in range(len(Q)):
        f.write(' '.join(str(ix[Q[i] & Q[j]]) for j in range(len(Q))) + '\n')
    for i in range(len(Q)):
        f.write(' '.join(str(ix[tclose(Q[i] | Q[j], 4)]) for j in range(len(Q))) + '\n')
print('%-22s %d elements (3-section, for count4.c)' % ('quo4_tables.txt', len(Q)))
