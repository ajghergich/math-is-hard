"""Exhaustive: does ANY 3-element subset of Quo(4) generate Quo(4)?
Czedli proves not for |X|>=3; this re-runs the |X|=4 case here."""
import sys, os, itertools, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'checkers'))
from lat import diag, tclose
N=4
U=sorted({R|diag(N) for R in range(1<<(N*N)) if tclose(R|diag(N),N)==R|diag(N)})
assert len(U)==355
ix={R:i for i,R in enumerate(U)}
M=[[ix[U[i]&U[j]] for j in range(355)] for i in range(355)]
J=[[ix[tclose(U[i]|U[j],N)] for j in range(355)] for i in range(355)]
def csize(gs):
    S=list(gs); inS=set(S); i=0
    while i<len(S):
        a=S[i]; Ma=M[a]; Ja=J[a]
        for j in range(i+1):
            b=S[j]
            m=Ma[b]
            if m not in inS: inS.add(m); S.append(m)
            u=Ja[b]
            if u not in inS: inS.add(u); S.append(u)
        i+=1
    return len(S)
best=0; gen=0; n=0
for c in itertools.combinations(range(355),3):
    n+=1
    s=csize(list(c))
    if s>best: best=s
    if s==355: gen+=1
out={'three_subsets_tested':n,'generating':gen,'largest_closure':best,
     'expected_count':7393585}
print(json.dumps(out,indent=1))
