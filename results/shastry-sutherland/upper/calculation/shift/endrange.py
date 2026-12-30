"""Check the G20 ordinary lower prices needed by the unchanged midpoint."""
from matchcheck import ROOT,Q,panels,S,sha,json
q=ROOT/'methods/highrank/d20/runs/d20/g20'
p=ROOT/'ordinary/d20/g20/caps44.npz'
assert sha(p)=='cb8bdd2a8790eab292333ad8438110ad1a6a9ac943d49173158e16ebf3d431b7'
s,t=panels(p)
a=min(Q(c,S) for v in s.values() for c in v)
b=min(Q(c,S) for v in t.values() for c in v)
c=Q(json.loads((q/'special.json').read_text())['special'][0])
assert min(a,b,a*a,c,a*c)>Q(15,1000)
print('PASS ordinary prices on the 2^-60 grid with one-wire price')
for k,z in zip(('single','pair','split','special','split-special'),(a,b,a*a,c,a*c)):
    print(k,z,float(z))
# At most 15 occupied steps. A marked path uses exactly one marked field.
assert Q(1,10**190)*Q(1,100)**15*Q(1,10**80)>2*Q(1,2**1022)
assert Q(1,10**190)*Q(1,100)**14*Q(1,10**6)*Q(1,10**40)>2*Q(1,2**1022)
assert Q(1,2**(2*(128+15*12)))>2*Q(1,2**1022)
print('PASS projected ordinary and marked dot terms and squared hook lower bounds')
