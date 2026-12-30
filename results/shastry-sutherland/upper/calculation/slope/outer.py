"""Uniform dimer bounds per vertex for the row and unrestricted tails."""
from dimer import *
def caps(rows,z,sp):
    rate=[F(),F()]
    b,U=[F(z[k],z['scale']) for k in ('center','response')]
    special=F(sp[0])
    for s in (0,1):
        O,G,P,Z,Y=read(rows,s)
        ordinary=lambda m:O[m,]
        rho=U*max([F(1)]+[ordinary(m)/special for m, in [t for t in O if len(t)==1 and t[0].bit_count()==2]])
        def push(label,width,base,mark,ports):
            c=F(mark,S)/base
            for p,w in ports:
                c+=b/2+rho*(p/base)+F(3,2)*(w/base)**2
            rate[width]=max(rate[width],c/len(label))
        for row in rows:
            if row[0]=='GROUP':
                _,i,t,*v=row
                m=G[i][1]
                ports=[(P[h],Z[h]) for h in P if h[0]==m]
                if t==1 or t==4 and len(ports)<=3:
                    base=O[m]
                    if t==1 and m[0].bit_count()==2:base=min(base,special)
                    push(m,0,base,row[-2+s],ports)
                if t==1 or t in (4,6) and len(ports)<=2:
                    push(m,1,O[m],row[-2+s],ports)
            elif row[0]=='PAIR':
                _,l,r,d,*v=row
                base=min(Y[l,r,d],ordinary(l)*ordinary(r))
                ports=[]
                for j,(m,n) in enumerate(((l,r),(r,l))):
                    for k in range(4):
                        if k==d+2-2*j or not m>>k&1:continue
                        a=(m,),0,k
                        ports.append((P[a]*ordinary(n),Z[a]*ordinary(n)))
                for width in range(2):push((l,r),width,base,row[-2+s],ports)
    print('per-site row and unrestricted',*[float(v) for v in rate])
    return tuple(map(ceil,rate))
if __name__=='__main__':
    rows,z,sp,meta=record(sys.argv[1])
    changed,special,K=adapt(rows,z,sp)
    print('outward integer caps',caps(changed,z,special))
