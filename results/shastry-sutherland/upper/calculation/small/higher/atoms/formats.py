"""Exercise the new readers on in-memory fixtures only. Do not export prices."""
import readall,readcharges,pay20
from pay20 import pay,sha,graph
from copy import deepcopy

def controls():
    p=pay.BASE/'a-pilot.log'
    assert sha(p)=='021d45d5e6ad23dfc573afd9b53e3efa2d6000078b3b355a8d5abea2a5d39846'
    raw=pay.observed(p)
    for tag,reader,context in [('stream',pay20.reader,pay20.context),('charged',pay20.reader,readcharges.context),
                               ('all',readall.reader,readall.context)]:
        fixture=deepcopy(raw)
        ctx=context('a12',True,None)
        check,reject=reader()
        # The old log must fail against a different worker identity.
        try:check(raw,ctx)
        except AssertionError as e:assert str(e)=='metadata'
        else:raise AssertionError('wrong worker accepted')
        fixture[0]['meta']=deepcopy(ctx[0])
        if tag=='all':
            # Substitute a grid ID to test only the geometry and format checks.
            i=40
            row=next(z for z in fixture if z.get('i')==3)
            row['i']=i
            key=ctx[1][i]
            row['n']=len(pay.coords(key))
            row['k']=1+len(key)-row['n']
            row['key']=graph.digest(key)
            values=[[r[k] for k in ('i','n','k','key','method','dyadic')] for r in fixture if r['event']=='graph']
            fixture[0]['ids']=[v[0] for v in values]
            fixture[-1]['mask']=hex(sum(1<<v[0] for v in values))
            fixture[-1]['digest']=graph.digest(values)
        reject(fixture,ctx)
        print('PASS format only',tag,'wrong worker rejected')
if __name__=='__main__':controls()
