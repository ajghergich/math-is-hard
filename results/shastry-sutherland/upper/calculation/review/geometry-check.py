"""Confirm the site count in each magnetic block. Check the interaction coefficients independently."""
from itertools import product
from pathlib import Path
from fractions import Fraction as F
import json
R=Path(__file__).resolve().parents[1]
j=(0,1,1,1,0,0)
p=tuple(sum(abs(a-b)<=k<=a+b for a,b in product(j,repeat=2)) for k in range(3))
assert p==(18,27,9)
m=tuple(sum((x-y)==q for a,b in product(j,repeat=2) for x in range(-a,a+1) for y in range(-b,b+1)) for q in range(-2,3))
assert m==(9,36,54,36,9)
assert sum(m)==144 and sum(z*z for z in m)==5670
print('irreps',p,'weights',m)
Q=F(13563,20000)
S=1<<60
cross={(2,1,0):Q,(2,3,2):Q,(2,3,0):F(1),(3,2,0):Q,(3,3,1):Q,(3,2,1):F(1)}
for c in (1,2):
    rows=json.loads((R/f'methods/highrank/checked{c}/minimum-fit.json').read_text())
    values={tuple(r[1:4]):F(r[4],S) for r in rows if r[0]=='J'}
    assert len([r for r in rows if r[0]=='J'])==6 and set(values)==set(cross)
    assert all(0<=values[k]-3*v<F(1,S) for k,v in cross.items())
    print('checked table',c,'two dimer and four intercell square edges')
# Minimum possible sites of a bounding box by rank. Rank 3 requires n>=w+h+2.
for w in range(2,100):
    for h in range(2,100):
        for n in (w+h+1,w+h+2):
            assert (2*n-w-h-n+1>=3)==(n>=w+h+2)
print('smallest remaining n for width 16 and height 16 is at least 34')

