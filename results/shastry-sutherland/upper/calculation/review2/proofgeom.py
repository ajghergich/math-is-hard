"""Recover the ordered theta keys directly from the archived walks."""
from fractions import Fraction as F
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from hashlib import sha256
import ast,sys,os
R=Path(__file__).resolve().parents[1]
os.chdir(R)
DIR=[(-1,0),(0,-1),(1,0),(0,1)]
for p,names in [('../fast/budget.py',['polygons']),('../test6785/theta/geometry.py',['add','reverse','path_vertices','core_pairs','continuations']),('../group6785/two/theta_group.py',['configurations'])]:
    t=ast.parse(Path(p).read_text())
    exec(compile(ast.Module(body=[q for q in t.body if getattr(q,'name',None) in names],type_ignores=[]),p,'exec'))
def verify(n,t,rows):
    cfg=list(configurations(n))
    assert len(cfg)==len(rows)=={6:82,8:480}[n]
    assert sum(int(row[-1]) for row in rows)==t
    for i,row in enumerate(rows):
        a,b,target,forbid,c0,c1=cfg[i]
        assert [str(i),sha256(repr(cfg[i]).encode()).hexdigest()]==row[2:4]
        assert int(row[-1])==sum((w[0],w[-1])==(c0,c1) for w in continuations(a,b,target,forbid,10-n,14-n))
def run(last):
    assert last in (6,8)
    for n,t in [(6,308),(8,76)]:
        if n>last:break
        path=Path('review2/partial-6.txt' if n==6 else 'lead/upper20.log')
        rows=[l.split() for l in path.read_text().splitlines() if l.startswith('exact-summand '+str(n)+' ')]
        verify(n,t,rows)
        bad=[r.copy() for r in rows]
        bad[-1][3]=bad[0][3]
        try:verify(n,t,bad)
        except AssertionError:pass
        else:raise RuntimeError('duplicated key passed')
        print('Checked ordered theta geometry, hashes and continuation counts',n,len(rows),t,'and rejected duplicate')
if __name__=='__main__':
    assert __debug__
    run(int(sys.argv[1]))

