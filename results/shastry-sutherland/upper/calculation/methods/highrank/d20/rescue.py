"""Measure direct J15 hard-group savings on every small diagram. Local calibration only."""
from hybrid import *
from collections import Counter,defaultdict
from fractions import Fraction as Q
from pathlib import Path
import argparse
ANCHOR={k:1<<j for j,k in enumerate(sorted(HARD))}
def lights(ids):return sum(ANCHOR[i] for i in ids)
def orbits(rows):
    perm={1:[0],4:[1,2,3,0],5:[1,2,3,0,4],6:[5,4,3,2,1,0],7:[2,1,0,5,4,3]}
    ids={(r[2],tuple(r[3:-4])):r[1] for r in rows if r[0]=='GROUP'}
    mapping={}
    for (t,v),i in ids.items():
        m=[0]*len(v)
        for j,k in enumerate(perm[t]):m[k]=(v[j]>>3)|((v[j]&7)<<1)
        mapping[i]=ids[13-t if t>=6 else t,tuple(m)]
    allsets=set()
    for j in HARD:
        i=j;group=set()
        for _ in range(4):
            if i in ANCHOR:group.add(i)
            i=mapping[i]
        assert i==j
        allsets.add(tuple(sorted(group)))
    assert sum(map(len,allsets))==80
    return sorted(allsets)
def environment(a,b):
    e=c.environment()
    for data in (a,b):c.witness(data,e['fin_data']())
    ta=e['fin_prepare'](a)
    tb=e['fin_prepare'](b)
    assert np.array_equal(ta[0][:99],tb[0][:99])
    left=[r for r in a if r[0]=='PORT']
    right=[r for r in b if r[0]=='PORT']
    for x,y in zip(left,right):
        assert x[:4]==y[:4] and (x==y or x[1] in ANCHOR)
        assert x[4:6]==y[4:6]
    p=np.array([x[1]+99 for x in left])
    def exposed(t):return [(u[1]+99,u[2],u[3],u[4:]) for u in t]
    t=c.code[c.code.index('def fin_prepare('):c.code.index('def fin_price(')]
    t=t.replace('d,x) in enumerate(port):','d,x) in enumerate(LEFT):')
    t=t.replace('f,y) in enumerate(port):','f,y) in enumerate(RIGHT):')
    assert t.count('LEFT')==t.count('RIGHT')==1
    mixed=dict(e,LEFT=exposed(left),RIGHT=exposed(right))
    exec(t,mixed)
    ab=mixed['fin_prepare'](a)[-2]
    mixed['LEFT'],mixed['RIGHT']=mixed['RIGHT'],mixed['LEFT']
    ba=mixed['fin_prepare'](a)[-2]
    e.update(ALL=np.array([[ta[-2],ab],[ba,tb[-2]]]),OWNER=p,DIRECT=tb[0])
    body=c.code[c.code.index('def fin_price('):c.code.index('def fin_dag(')]
    only=body[:body.index('  Z=g[idx,:2]')]+'  return root//n,idx\n'
    exec(only.replace('def fin_price(','def access('),e)
    body=body.replace('  Z=g[idx,:2]','''  active=SWITCH[root//n,idx]
  gg=np.where(active[:,None],DIRECT[idx],g[idx])
  Z=gg[:,:2]
  def each(edge,x,y):
    owner=a[edge]//n
    return ALL[SWITCH[owner,OWNER[x]],SWITCH[owner,OWNER[y]],x,y]''')
    for source,target in [('g[idx,2:]','gg[:,2:]'),('bridge[plus,minus]','each(slice(None),plus,minus)'),
                          ('bridge[p,minus[l]]','each(l,p,minus[l])'),('bridge[plus[r],q]','each(r,plus[r],q)'),
                          ('bridge[p[j],q[o]]','each(l[j],p[j],q[o])')]:
        assert source in body,source
        body=body.replace(source,target)
    exec(body.replace('def fin_price(','def flexible('),e)
    return e,ta,tb
def classify(a,b):
    e,ta,tb=environment(a,b)
    cases={};counts=Counter();checked=0
    for w in range(2,5):
        for n,M in e['fin_graphs'](w,11):
            for tr in range(1+(w!=M.shape[1])):
                index,which=e['access'](M,tr,ta)
                current=defaultdict(set)
                for k,g in zip(index,which):
                    if int(g)-99 in ANCHOR:current[int(k)].add(int(g)-99)
                baseline=e['fin_price'](M,tr,ta)
                full=e['fin_price'](M,tr,tb)
                sets=[];where=[];slots=[]
                for i in range(len(M)):
                    support=sorted(current[i])
                    counts[len(support)]+=1
                    ids=[]
                    for r in range(len(support)+1):
                        for part in itertools.combinations(support,r):
                            ids.append((lights(part),len(sets)))
                            sets.append(tuple(j+99 for j in part))
                            where.append(i)
                    slots.append(ids)
                assert len(sets)<=8000
                choices=np.zeros((len(sets),588),np.int32)
                for k,setting in enumerate(sets):
                    if setting:choices[k,list(setting)]=1
                e['SWITCH']=choices
                x,y=e['flexible'](M[where],tr,ta)
                for i,ids in enumerate(slots):
                    key=c.tag(M[i],tr)
                    assert key not in cases
                    assert [int(z[ids[0][1]]) for z in (x,y)]==[int(z[i]) for z in baseline]
                    assert [int(z[ids[-1][1]]) for z in (x,y)]==[int(z[i]) for z in full]
                    cases[key]=n,current[i],{mask:int(y[j]) for mask,j in ids}
                    checked+=len(ids)
    keys=sorted(cases)
    assert len(keys)==513 and c.digest(keys)==c.SMALL
    print('support histogram',dict(counts),'local settings',checked,'all endpoints agree')
    return [cases[k] for k in keys]
def rank(table,paid,bundles,steps,label):
    entries=[]
    for i,(n,active,values) in enumerate(table):
        bills={m:c.price((n,0,y))[1]*10**6 for m,y in values.items()}
        if str(i) in paid:
            bound=10**6*Q(paid[str(i)][1])
            bills={m:min(cost,bound) for m,cost in bills.items()}
        entries.append((i,lights(active),bills))
        if i in (51,59,73,304) and not label.endswith('C4'):
            print('small ID',i,'all hard',sorted(active),'pilot',float(bills[lights(active)&lights(PILOT)]),'individual',[(j,float(bills[lights(active)&(lights(PILOT)|ANCHOR[j])])) for j in sorted(active)])
    start=lights(PILOT)
    pick=start
    def amount(mask):return sum(v[mask&s] for i,s,v in entries)
    print(label,'initial after pilot',float(amount(start)),'all direct',float(amount(lights(HARD))))
    print(label,'fixed lead8',float(amount(start|lights(LEAD))),'fixed lead12',float(amount(start|lights(LEAD+SECOND))))
    stats=[]
    for trial in range(steps):
        pos=[(lights(b),b) for b in bundles if lights(b)&~pick]
        if not pos:break
        def gain(mask):return sum(b[pick&s]-b[(pick|mask)&s] for i,s,b in entries if s&mask)
        val,mask,best=max((gain(m),m,b) for m,b in pos)
        if not trial:print('opening alternatives',sorted([(round(float(gain(m)),5),b) for m,b in pos],reverse=True)[:16])
        if val<=0:break
        pick|=mask
        stats.append((best,round(float(val),6),round(float(amount(pick)),6)))
    print(label,'greedy (IDs, gain, remaining)',stats)
    print(label,'unmeasured small calls',sorted([(round(float(v[s&pick]),6),i) for i,s,v in entries if str(i) not in paid],reverse=True)[:16])
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--oriented',action='store_true')
    p.add_argument('--paid',type=Path,default=PUSH/'small/higher/j-pay125.json')
    p.add_argument('--steps',type=int,default=16)
    opt=p.parse_args()
    raw,coarse,_=inputs()
    if opt.oriented:coarse=read(HERE/'oriented-j15/minimum-fit.json')
    paid=read(opt.paid)
    print('paid alternatives',len(paid),digest(opt.paid))
    for label,data in [('product',coarse),('with OR',splice(raw,coarse,HARD,'OR'))]:
        c.note('start',label)
        table=classify(data,raw)
        rank(table,paid,[(j,) for j in sorted(HARD)],opt.steps,label)
        rank(table,paid,orbits(raw),6,label+' C4')
    c.note('finished')
