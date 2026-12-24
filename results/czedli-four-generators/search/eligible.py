"""Does the Equ(7) witness extend to an 'eligible system' in the sense of
Czedli 2410.15328, Definition 2.3?  If so, his Lemma 2.4 (the +2 induction
step) applies to it directly."""
import sys, os, itertools, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'checkers'))
from lat import *

N = 7
MU = [[[0,2,6],[1,5],[3,4]], [[0,1],[2,5],[3],[4,6]],
      [[0],[1,4],[2,3],[5],[6]], [[0,3],[1],[2],[4],[5],[6]]]
G = [eq_from_blocks(b, N) | diag(N) for b in MU]
ZERO = diag(N); ONE = (1 << (N*N)) - 1

def jn(a, b): return tclose(a | b, N)
def compl(a, b): return jn(a, b) == ONE and (a & b) == ZERO

def eligible(gens):
    hits = []
    for perm in itertools.permutations(range(4)):
        al, be, ga, de = (gens[k] for k in perm)
        if not compl(al, de): continue
        for u, v in itertools.combinations(range(N), 2):
            a = at(u, v, N)
            if compl(be, jn(ga, a)) and compl(jn(be, a), ga):
                hits.append({'alpha': pretty(al,N), 'beta': pretty(be,N),
                             'gamma': pretty(ga,N), 'delta': pretty(de,N),
                             'blnums': [blnum(al,N), blnum(be,N), blnum(ga,N), blnum(de,N)],
                             'u': u+1, 'v': v+1})
    return hits

out = {'witness_eligible_assignments': eligible(G)}

# the same question for Czedli's own Lemma 2.5 system, as a positive control
C6 = [[[0,1],[2],[3,4],[5]], [[0],[1],[2,3],[4],[5]], [[0,2],[1,3],[4,5]], [[0,3,5],[1,2,4]]]
import lat
def eligible6(gens, n):
    ZERO6 = diag(n); ONE6 = (1 << (n*n)) - 1
    res = []
    for perm in itertools.permutations(range(4)):
        al, be, ga, de = (gens[k] for k in perm)
        if not (tclose(al|de,n) == ONE6 and (al & de) == ZERO6): continue
        for u, v in itertools.combinations(range(n), 2):
            a = at(u, v, n)
            if (tclose(be|tclose(ga|a,n),n)==ONE6 and (be & tclose(ga|a,n))==ZERO6
                and tclose(tclose(be|a,n)|ga,n)==ONE6 and (tclose(be|a,n) & ga)==ZERO6):
                res.append({'u': u+1, 'v': v+1, 'blnums':[blnum(x,n) for x in (al,be,ga,de)]})
    return res
G6 = [eq_from_blocks(b, 6) | diag(6) for b in C6]
out['czedli_lemma25_eligible_control'] = eligible6(G6, 6)[:4]
out['czedli_lemma25_eligible_count'] = len(eligible6(G6, 6))

# also: the 26 sampled tuples re-found by checker C, in case the primary fails
print(json.dumps(out, indent=1))
