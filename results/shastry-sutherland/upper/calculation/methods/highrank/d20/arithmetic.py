"""Recheck the D20 scalar allowances with rationals and the actual layout bounds."""
from build20 import OLD,hashes,sha
from fractions import Fraction as F
from itertools import product
from math import prod
if not __debug__:raise RuntimeError('enable assertions')
p=OLD/'bounds.py'
assert sha(p)==hashes[p.name]
s=p.read_text()
def sub(a,b,n=1):
    global s
    assert s.count(a)==n,(a,s.count(a))
    s=s.replace(a,b)
sub('q=289','q=400')
sub('d=83','d=116')
sub('fw=f(42.6)','fw=f(50.1)')
sub('4624','6400',2)
sub('17**4','20**4')
sub('r(272)','r(320)')
i=s.index('for name,t,du,dz in ')
j=s.index('    show(',i)
s=s[:i]+"""for name,t,du,dz in (('G20',f(2.500001),f('3e-9'),f('1e-9')),) :
"""+s[j:]
sub("1.251 if name=='J15' else .501","1.251")
sub("small,'6e-9'","small,'9e-9'")
sub('6.7e-9','4.3e-9',2)
sub("r(q**2)+r(9**2)","r(d**2)+r(9**2)")
sub("r(q**3)+r(9**3)","r(d**3)+r(9**3)")
sub("f('2e-10')/f(.17)","f('3e-10')/f(.17)")
sub("2*r(d)*10","2*r(d)*11")
sub("gauge+fw*r(q)","gauge+fw*r(q)+f('1e-11')",2)
sub("Q(q**3,4096)+9**3+1","Q(q**3,4096)+5*9**3+1")
sub("15000","40000",4)
sub("'4e-6'","'3e-5'",2)
s=s.replace("show('D15 spin squared factor',Q(73,3),f(5.1)**2)","")
exec(compile(s,'arithmetic#D20','exec'),{})
dims=[1,10,41,90,116,90,41,10,1]
n=[1,5,8,5,1]
assert sum(n)==20 and dims==[sum(n[i]*n[i-z] for i in range(5) if 0<=i-z<5) for z in range(-4,5)]
def length(x):return dims[x+4]
sizes=[prod(map(length,t)) for t in product(range(-4,5),repeat=3) if not sum(t)]
assert sum(sizes)==10895054
profiles=[t for t in product(range(-4,5),repeat=4) if not sum(t) and t>=tuple(-x for x in t)]
for j in range(4):
    trials=[]
    for t in profiles:
        leg=max(length(x) for i,x in enumerate(t) if i!=j)
        full=prod(map(length,t))
        rem=full//leg
        width=39000000//rem
        assert width and rem*min(width,leg)<=39000000
        trials.append((leg+width-1)//width)
    assert len(profiles)==245 and max(trials)<=5
    print('seam',j,'profiles',len(profiles),'tiled',sum(t>1 for t in trials),'total passes',sum(trials))
print('PASS sector geometry, map sizes, cache and charge limits')
