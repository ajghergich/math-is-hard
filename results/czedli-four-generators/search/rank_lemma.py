"""Check the rank obstruction numerically: no 4-set of Equ(7) with block
counts 3,4,5,6 can satisfy Czedli's Definition 2.3 (eligible system), because
eligibility forces blnum(alpha)+blnum(delta) <= 8 and blnum(beta)+blnum(gamma) <= 9."""
import sys, os, itertools, json, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'checkers'))
from lat import *
N=7; ZERO=diag(N); ONE=(1<<(N*N))-1
U = all_equ(N)
def jn(a,b): return tclose(a|b,N)
out={}
# (i) rank subadditivity on joins, checked on all pairs
bad=0
for a in U:
    ra=N-blnum(a,N)
    for b in U:
        if (N-blnum(jn(a,b),N)) > ra + (N-blnum(b,N)): bad+=1
out['rank_subadditive_violations_all_pairs']=bad
# (ii) join = 1 forces blnum sum <= n+1 for two elements
viol=[]
for a in U:
    for b in U:
        if jn(a,b)==ONE and blnum(a,N)+blnum(b,N) > N+1: viol.append((blnum(a,N),blnum(b,N)))
out['pairs_join_top_with_blnum_sum_gt_8']=len(viol)
# (iii) beta v gamma v at(u,v) = 1 forces blnum(beta)+blnum(gamma) <= 9
viol2=0
for a in U:
    for b in U:
        for u,v in itertools.combinations(range(N),2):
            if jn(jn(a,b),at(u,v,N))==ONE and blnum(a,N)+blnum(b,N) > N+2: viol2+=1
out['triples_join_top_with_blnum_sum_gt_9']=viol2
out['conclusion']='consecutive 3+4+5+6 = 18 > 8+9 = 17, so no (3,4,5,6) set is eligible'
print(json.dumps(out, indent=1))
