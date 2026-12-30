"""Read only the existing finite schedules and identify two complementary tiles."""
from pathlib import Path
from fractions import Fraction as Q
import closed as c
import sys
P=Path(__file__).resolve().parent
if __name__=='__main__':
    path=P/'finite-cuts17.json'
    base=c.read(path)['small']
    price=c.read(c.ref('g20','patched'))
    paid=c.read(c.P/'small/higher/atoms/g25.json')
    choices={}
    for z in price:
        if z[0]=='GROUP' and z[2] in (4,5,6,7):
            m=z[3:-4]
            choices[z[1]]=tuple(m),c.shape(z[2],m)
    graphs=[]
    for i,key in enumerate(c.keys()):
        n,x,y=base[i]
        score=min(Q(y,1<<66)*Q(500,499)**n,Q(paid.get(str(i),[1,1])[1]))*10**6
        if score<1:continue
        pts=frozenset(c.points(key));masks=dict.fromkeys(pts,0)
        for x,y,d in key:
            masks[x,y]|=1<<d
            masks[c.near((x,y),d)]|=1<<(d^2)
        fits={}
        for h,(m,pts0) in choices.items():
            for x,y in pts:
                if masks[x,y]!=m[0]:continue
                q=[(x+u,y+v) for u,v in pts0]
                if all(a==masks.get(p) for p,a in zip(q,m)):
                    fits[frozenset(q)]=h
        matched=[(k,fits[pts-S]) for S,k in fits.items() if pts-S in fits and k<fits[pts-S]]
        missing=[(h,sorted(masks[x] for x in pts-S)) for S,h in fits.items() if len(pts-S)<=5]
        graphs.append((score,i,matched,missing))
    for v,i,z,q in sorted(graphs,reverse=True)[:24]:
        print('%.6f'%float(v),i,'complete',z,'possible 3..5 site complements',q[:8])
