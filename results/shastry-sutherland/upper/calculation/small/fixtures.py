"""Exercise the arithmetic reader on one artificial input and six changes."""
from fractions import Fraction as Q
import audit as a
import graph as g
import hashlib,adapt

keys=g.keys()
print('archived keys',len(keys),g.digest(keys),'legacy mask bits',g.MASK104.bit_count())
print('room',*[a.micro(v,False) for v in a.room()])
n,k,*_=g.make(keys[0])
for x in (Q(1,3),Q(-1,3),Q(-1,10**14),Q(0),Q(1,10**14)):
    assert Q(a.micro(x))/10**6>=x>=Q(a.micro(x,False))/10**6
fees=a.fee(n,(Q(1,2**31),Q(3,2**31),-Q(7,2**30),-Q(5,2**30)))
vals=[float(x*10**6) for x in fees]
rows=[
    dict(event='request',count=1,keys=g.KEYID,requested='0x1',
         kernel=hashlib.sha256(adapt.source().encode()).hexdigest(),ranks=None,
         hashes={p:a.sha(a.HERE/p) for p in ['adapt.py','graph.py','run.py']}),
    dict(event='state',state=a.STATE,spin='011100',source=a.SOURCE,
         g=a.G,b=str(a.B),inverse_upper=str(a.C)),
    dict(event='graph',i=0,n=n,k=k,key=g.digest(keys[0]),method='binary',micro=vals,
         dyadic=[x.hex() for x in (2.**-30,2.**-31,-6*2.**-30,2.**-30)]),
    dict(event='result',count=1,mask='0x1',missing='0x0',micro=vals,costs=list(map(str,fees)))]
a.tests(rows,keys)
