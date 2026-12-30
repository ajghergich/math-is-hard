"""Select likely high-value direct calls on the fully measured J15 control only."""
from impact import *
from copy import deepcopy
import census as c
import close2 as comp
import numpy as np
import itertools
LEAD=(238,253,307,315,317,337,338,343)
SECOND=(473,474,475,476)
PILOT=(90,473,488)
def splice(reference,coarse,picks,flags):
    result=deepcopy(coarse)
    special=set(picks)
    def run(i,k):return (i in special and k in flags) or i in PILOT
    groups={r[1]:r for r in result if r[0]=='GROUP'}
    index={tuple(r[3:-4]):i for i,r in groups.items()}
    for a,b in zip(reference,result):
        if a[0]!='GROUP':continue
        i=a[1]
        if run(i,'O'):b[-4:-2]=a[-4:-2]
        if run(i,'D'):b[-2:]=a[-2:]
    for a,b in zip(reference,result):
        if a[0]!='PORT':continue
        _,i,x,d=a[:4]
        if run(i,'R'):b[6:8]=a[6:8]
        if run(i,'S'):b[8:]=a[8:]
        v=groups[i][3:-4]
        v[x]^=1<<d
        if tuple(v) in index:b[4:6]=groups[index[tuple(v)]][-4:-2]
    return result
def evaluate(rows,env,cases,base,paid,limit,label):
    c.witness(rows,env['fin_data']())
    tab=env['fin_prepare'](rows)
    small={}
    middle=defaultdict(lambda:[0,0,0])
    for n,M,tr in cases:
        x,y=env['fin_price'](M,tr,tab)
        if n<=11:
            for j,m in enumerate(M):
                key=c.tag(m,tr)
                assert key not in small
                small[key]=[n,int(x[j]),int(y[j])]
        else:
            t=middle[n]
            t[0]+=len(M)
            u,v=c.two_sums(x,y);t[1]+=u;t[2]+=v
    keys=sorted(small)
    assert len(keys)==513 and c.digest(keys)==c.SMALL
    if label=='direct':assert [small[k] for k in keys]==base['small']
    charges=[comp.loose(small[k][0],small[k]) for k in keys]
    pay=[list(z) for z in charges]
    for slot,p in paid.items():
        i=int(slot)
        pay[i]=[min(a,F(b)*10**6) for a,b in zip(pay[i],p)]
    assert comp.add(pay)==comp.direct(paid,charges)
    order=sorted(range(513),key=lambda i:pay[i][1],reverse=True)
    if label in ('coarse','pilot','direct'):
        print('remaining top 25',label,[(k,round(float(pay[k][1]),4)) for k in order[:25]])
    for n in range(12,limit+1):
        assert middle[n][0]==c.COUNTS[n-12]
    posts=comp.add(comp.loose(n,(n,*middle[n][1:])) for n in range(12,limit+1))
    print('hybrid',label,'8..11 after 125',micro(*comp.add(pay)),'12..%d'%limit,micro(*posts),'mark combined',round(float(comp.add(pay)[1]+posts[1]),6),flush=True)
    return pay
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--limit',type=int,choices=(12,13,14,15),default=13)
    p.add_argument('--folder',type=Path)
    a=p.parse_args()
    raw,coarse,_=inputs()
    env=c.environment()
    base=read(J/'fin1.json')
    paid=read(PUSH/'small/higher/j-pay125.json')
    cases=[(n,M,tr) for t in (11,a.limit) for w in range(2,(t-2)//2+1) for n,M in env['fin_graphs'](w,t) for tr in range(1+(w!=M.shape[1]))]
    top=LEAD+SECOND
    variants=[('coarse',coarse),('direct',raw)]
    options=[('pilot',(),''),('all_O_R',HARD,'OR'),('all_D',HARD,'D'),('all_S',HARD,'S'),('all_O_R_D',HARD,'ORD'),
             ('lead8',LEAD,'ORDS'),('lead12',top,'ORDS'),('lead12_O_R',top,'OR'),('lead12_all_O_R',top,'DS')]
    for name,subset,flags in options:
        data=splice(raw,coarse,subset,flags)
        if name=='lead12_all_O_R':data=splice(raw,data,HARD,'OR')
        variants.append((name,data))
    assert splice(raw,coarse,HARD,'ORDS')==raw
    if a.folder:
        assert a.folder.resolve().parent==HERE
        a.folder.mkdir()
    for label,data in variants:
        c.note('starting',label)
        pay=evaluate(data,env,cases,base,paid,a.limit,label)
        if a.folder:
            target=a.folder/(label+'.json')
            with target.open('x') as f:json.dump(data,f,separators=(',',':'))
            print('saved',target,digest(target))
