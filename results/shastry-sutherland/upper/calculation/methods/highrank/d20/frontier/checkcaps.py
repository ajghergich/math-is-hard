"""Independent integer checks for the new path rows and all their profile fallbacks."""
from cap import *
from collections import Counter
S=1<<60
def ceiling(n,d):return (n+d-1)//d
def dominates(value,e):
    # Enclose (value/2^m)^8192 from above by a 115-bit mantissa.
    assert type(value)==int and value>0
    m=value.bit_length()-1
    t=1<<115
    x=ceiling(t*value,1<<m)
    shift=(m-60)*8192
    y=0
    for j in range(13):
        x=ceiling(x*x,t)
        y*=2
        while x>=2*t:
            x=ceiling(x,2)
            y+=1
    return shift+y<e or (shift+y==e and x==t)
def independently(d):
    pos=[(0,0)]
    for v in d:
        a,b=pos[-1]
        pos.append((a-(v==0)+(v==2),b-(v==1)+(v==3)))
    if len(set(pos[1:-1]))!=len(d)-1:return
    if pos[0] in pos[1:-1] or pos[-1] in pos[1:-1]:return
    if tuple((x+2)%4 for x in reversed(d))<=d:return
    x=[(1<<((a+2)%4))|(1<<b) for a,b in zip(d,d[1:])]
    assert all(v.bit_count()==2 for v in x)
    flags=[]
    for i in (1,-1):
        h=[a+i*b for a,b in pos]
        left=h[1]-h[0];right=h[-1]-h[-2]
        signs=[b-a for a,b in zip(h,h[1:])]
        eligible=(left!=right or (h[-2]-h[1])*left>=0 or all(a+b==0 for a,b in zip(signs,signs[1:])))
        flags.append(eligible)
    if any(flags):return x,flags
def fallback0(d,m,s,unit,seam):
    # Common denominator S^n. Each direct edge term has one fewer local factor.
    V=[unit[t][s] for t in m]
    ordinary=math.prod(V)
    site=sum(math.prod(V[:i]+V[i+1:])*unit[t][s+2] for i,t in enumerate(m))
    links=0
    for j,direction in enumerate(d[1:-1]):
        step=m[j:j+2]
        if direction<2:step.reverse()
        links+=S*math.prod(V[:j]+V[j+2:])*seam[tuple(step)+(direction%2,)][s]
    return [ceiling(t,S**(len(m)-1)) for t in (ordinary,site+links)]
def check():
    file=F/'chain6.jsonl'
    assert f.sha(file)=='1f5fb93a08c9a7d33fcba3bea39e8231f3276fdb728afa5a4af55d6c49aed05d'
    e,rows,tab,base=initialize(file,6,'twirl')
    U={a[3]:a[-4:] for a in rows if a[0]=='GROUP' and a[2]==1}
    L={tuple(a[1:4]):a[6:8] for a in rows if a[0]=='PAIR'}
    a={tuple(row[0]):row[1:] for row in map(json.loads,file.read_text().splitlines())}
    used=set();ct=Counter()
    for k in range(3,7):
        for d in product(range(4),repeat=k+1):
            item=independently(d)
            q=int(''.join(str(z) for z in d),4)
            t=int(e['paths'][k][q])
            if item is None:
                assert t==0 and d not in a
                continue
            assert t>=588 and t not in used
            used.add(t)
            m,ok=item
            assert m==list(masks(d))
            ct[k]+=1
            for s in range(2):
                assert bool(ok[s])==profile(d,s)
                if ok[s]:
                    vals=[a[d][s],min(a[d][s+2],a[d][s+4])]
                else:
                    vals=fallback0(d,m,s,U,L)
                    ct['fallback']+=1
                for j,n in enumerate(vals):
                    log=int(tab[0][t,s+2*j])
                    assert dominates(n,log),(d,n,log)
                    assert not dominates(n,log-2)
                    assert -2**20<log<2**20
                    ct['upper']+=1
    assert len(a)==len(used)==1664 and used==set(range(588,2252))
    assert ct==Counter({3:54,4:142,5:398,6:1070,'fallback':408,'upper':6656})
    assert independently((0,1,2,3))[1]==[True,False]
    assert independently((0,2,0,2)) is None
    assert independently((0,0,0,0))[1]==[True,True]
    print('PASS lookup, masks, all eligibility flags, fallback charges, log upper bounds and reduced-log controls',ct)
if __name__=='__main__':check()
