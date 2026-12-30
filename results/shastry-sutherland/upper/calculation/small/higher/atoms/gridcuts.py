"""Verify cuts and spoke incidences for every distinct grid orientation."""
import charged as c
from charged import b
from stream20 import adapt,graph
import pay
from functools import lru_cache
@lru_cache(None)
def template():return c.source(dict(js="0111010",g="339/500"))
GIDS=(3,13,33,35,36,37,38,39,40,121,154,215,291,329,345,360,389)
def choose(key):
    n,k,ms,inc=graph.make(key)
    s=template()
    a=s[s.index('  def group('):s.index('    def direction(')]
    a+=s[s.index('    def grid():'):s.index('      seq=[1+inc[c].index(Z[j])')]
    a='if True:\n'+a+'''      return c,H,Z,E
    assert full not in plans
    return grid()
'''
    t={'dim2':225}
    exec(a,t)
    center,H,Z,E=t['group'](inc,ms)
    assert ms[center]==15
    parts=[[j for j in range(n) if x>>j&1] for x in H]
    assert len(parts)==4 and sorted(sum(parts,[])+[center])==list(range(n))
    groups=[]
    for i,part in enumerate(parts):
        wires=set()
        for j in part:wires.symmetric_difference_update(inc[j])
        assert wires=={E[i],E[(i+1)%4],Z[i]}
        groups.append(tuple(part))
    assert set(inc[center])==set(Z)
    assert all((inc[center].index(Z[i])^inc[center].index(Z[(i+2)%4]))==2 for i in range(4))
    return center,groups
def main():
    ctx=pay.context('j15')
    assert tuple(i for i,k in enumerate(ctx[2]) if k=='grid')==GIDS
    for i in GIDS:
        print(i,choose(ctx[1][i]))
if __name__=='__main__':main()
