"""Combine complete scalar insertion prices from both strip axes and four joint open rows."""
from pathlib import Path
from types import FunctionType
from fractions import Fraction as Q
import sys,inspect,copy,json
import numpy as np
import cuts20 as cuts
import strips20 as st
from verdict import allrows,IDS,WD,H,P,sha,direct,rejected
if not __debug__:raise RuntimeError('enable assertions')
assert sha(H/'cuts20.py')=='671e48a55b24bd2aa51afc7b27fb1120369fd9b7e91eb908cc9926f769e960d2'
assert sha(H/'verdict.py')=='35802bafb72bf78fc1f5938d2e8ba72ac72bf5c327a2122203fcc3b5da20fbd0'
OLD='25e02d3193697b6accb32da9a5b4863bb9d27729c715d47caf568b0f661a3c94'
BASE='1c9baa709c639fdbc375146e5ef2cf637de1128c4547454b177b62c97fa3e5cc'
JOINT='e270fd3f8a2c059f8aed85e9d46d818d4d3cf0f4e5b893094a62043c53412b89'
DIRECT='b8946c08ebb30889dcba33c56b958b091f095a32b2f2115b8606587dd81de5f6'
def overlay(prices,rows):
    out=copy.deepcopy(prices)
    values={u[1]:u for u in out if u[0]=='GROUP'}
    port={tuple(u[1:4]):u for u in out if u[0]=='PORT'}
    idx=set()
    for r in rows:
        i=r['index'];assert i not in idx;idx.add(i)
        q=values[i]
        assert (q[2],q[3:-4],q[-4:-2])==(r['kind'],r['masks'],r['ordinary'])
        assert len(r['ports'])==len(r['modified'])==len(r['raw'])==2
        # Prefer raw absolute caps. Preserve every ordinary, vacuum and response entry.
        assert all(0<x<y for x,y in zip(r['raw'],q[-2:]))
        q[-2:]=r['raw']
        for p,s,v,*charges in r['ports']:
            row=port[i,p,s]
            assert row[4:6]==values[v][-4:-2] and row[6:8]==charges[:2]
            assert len(charges)==10 and min(charges)>0
            x=list(q[3:-4]);x[p]^=1<<s
            assert x==values[v][3:-4] and values[v][2]==q[2]
            row[8:]=list(map(min,row[8:],charges[2:]))
    assert len(rows)==4 and idx==set(IDS.values())
    return out

def choose(prices):
    assert sha(WD/'patched/minimum-fit.json')==BASE and sha(WD/'joint.jsonl')==JOINT
    allrows()
    rows=list(map(json.loads,(WD/'joint.jsonl').read_text().splitlines()))
    out=overlay(prices,rows)
    broken=copy.deepcopy(rows);broken[0]['ordinary'][0]+=1;rejected(overlay,prices,broken)
    broken=copy.deepcopy(rows);broken[0]['ports'][0][2]=0;rejected(overlay,prices,broken)
    rejected(overlay,prices,rows[:-1])
    counts={k:sum(x!=y for x,y in zip(prices,out) if x[0]==k) for k in ['GROUP','PORT','PAIR','J','CENTER']}
    assert counts==dict(GROUP=4,PORT=8,PAIR=0,J=0,CENTER=0)
    print('PASS overlay',counts,'using raw derivative',JOINT)
    return out

def labels(idx,a,N,whole,P,h,w,tr,n):
    assert h<30 and w<30 and idx.min()>0 and idx.max()<1024
    # Unpadded physical coordinates shifted up by one.
    origin=np.concatenate([np.arange(N,dtype=np.int32),a]+[z[:,0] for z,_,_,_ in whole])
    x=P%(w+2);y=P//(w+2)%(h+2)
    if tr:x,y=y,x
    base=1024*(np.arange(N,dtype=np.int64)//n)+x+32*y
    return 1024*base[origin]+idx
def align(a,b):
    assert len(a)==len(b)
    k=np.argsort(a);p=np.argsort(b)
    assert np.array_equal(a[k],b[p])
    assert np.all(a[k[1:]]!=a[k[:-1]])
    r=np.empty_like(p);r[k]=p
    return r
def merge(other,data,N,E):
    base,ids,mark,link,center,cross,five=data
    ob,oid,om,ol,oc,ox,of=other
    take=align(ids,oid)
    u=take[N:N+E]-N
    assert u.min()>=0 and u.max()<E
    normal=np.minimum(base,ob)
    marks=np.minimum(mark,om[take])
    value=np.minimum(cross,ox[u])
    value=np.minimum(value,np.minimum(five,of[u]).sum(axis=1))
    fee=np.minimum(link,ol[u])
    fee=np.minimum(fee,value+np.minimum(center,oc[u]))
    assert np.all(fee<=np.minimum(link,center+np.minimum(cross,five.sum(axis=1))))
    assert np.all(fee<=np.minimum(ol,oc+np.minimum(ox,of.sum(axis=1)))[u])
    return normal,marks,fee

def engine(c):
    assert sha(Path(c.__file__))=='9b7777709968e6bfad3a7a58ea092f9859a6a1630d9008617f78d17b515f923b'
    assert not cuts.NOEXT and not cuts.NOSPLIT
    a=inspect.getsource(cuts.splitprice)
    assert a.count('return q.sum(axis=1)')==1
    env=dict(vars(cuts))
    exec(a.replace('return q.sum(axis=1)','return q'),env)
    source=inspect.getsource(cuts.enhance)
    stage="""    replace('def fin_price(M,tr,tab,extra_info=None):','def fin_price(M,tr,tab,other=None,extra_info=None):')
    replace('''  if not NOSPLIT:
    crossed=np.minimum(crossed,splitprice(portlogs,decode,plus,minus,dual,edge,outside,N,L))
  seam=np.minimum(seam,crossed+decode(normal[a//n]+C[d+2]))''','''  five=splitprice(portlogs,decode,plus,minus,dual,edge,outside,N,L)
  ids=labels(idx,a,N,whole,P,h,w,tr,n)
  box=base,ids,marked,seam,decode(normal[a//n]+C[d+2]),crossed,five
  if other is None:return box
  base,marked,seam=merge(other,box,N,E)''')
    out.update(merge=merge,labels=labels)
"""
    assert source.count('    out.update(channels=')==1
    source=source.replace('    out.update(channels=',stage+'    out.update(channels=')
    env.update(merge=merge,labels=labels)
    exec(source,env)
    return FunctionType(cuts.modified.__code__,env)(c)

def evaluate(env,M,tr,tab):
    step=512 if max(M.shape[1:])>=7 else 2048
    parts=[]
    for k in range(0,len(M),step):
        R=M[k:k+step]
        T=R.transpose(0,2,1)
        T=((T&5)<<1)|((T&10)>>1)
        data=env['fin_price'](T,1-tr,tab)
        x,y=env['fin_price'](R,tr,tab,data)
        parts.append((x,y))
    return tuple(np.concatenate(r) for r in zip(*parts))

def report(now,before,tab,initial,c):
    assert sha(H/'direct42.json')==DIRECT
    paid=direct((H/'direct42.json').read_text())
    def subtotal(items):
        return sum(min(c.price(f)[1],paid.get(i,[0,1])[1]) for i,f in enumerate(items))
    assert all(q[:2]==p[:2] and q[2]<=p[2] for p,q in zip(before,now,strict=True))
    prior=subtotal(before);final=subtotal(now)
    middle=lambda obj:sum(c.price([n,a,b])[1] for u in obj.values() for n,(_,a,b) in enumerate(u,12))
    diff=middle(initial)-middle(tab)
    print('small after direct before, after, gain µ',*(float(x*10**6) for x in (prior,final,prior-final)))
    print('medium gain µ',float(diff*10**6),'total gain µ',float((prior-final+diff)*10**6))

def execute():
    t=inspect.getsource(st.main)
    def put(old,new):
        nonlocal t
        assert t.count(old)==1,old
        t=t.replace(old,new)
    put("    tab=e['fin_prepare'](prices)","""    assert a.case=='g20' and a.folder=='patched' and a.baseline and not a.one and not a.compare
    assert sha(a.baseline)==OLD and info['prices']==BASE
    raw=d['fin_prepare'](prices)
    reduced=choose(prices)
    c.witness(reduced,e['fin_data']())
    tab=e['fin_prepare'](reduced)""")
    put("        assert 'replacement' not in old","        assert old['replacement']['limit']==17")
    block=t[t.index('    def costs('):t.index('    small={}')]
    put(block,"""    def costs(M,tr,verify):
        x,y=evaluate(e,M,tr,tab)
        if verify:
            p,q=d['fin_price'](M,tr,raw)
            assert np.all(x<=p) and np.all(y<=q)
        return x,y,(p,q) if verify else None
""")
    put("    if a.baseline:assert before==old['small']","""    assert before==read(P/'g20/fin1.json')['small']
    before=old['small']""")
    put("    if a.save:","""    report(now,before,table,previous,c)
    if a.save:
        assert a.save.startswith('cfinal')""")
    put('source=sha(Path(__file__))','source=sha(Path(__file__)),joint=JOINT,direct= DIRECT')
    scope=dict(vars(st),engine=engine,choose=choose,evaluate=evaluate,report=report,BASE=BASE,OLD=OLD,JOINT=JOINT,DIRECT=DIRECT,__file__=__file__)
    exec(t,scope)
    scope['main']()

if __name__=='__main__':
    assert np.array_equal(align(np.array([2,1]),np.array([1,2])),np.array([1,0]))
    rejected(align,np.array([2,1]),np.array([2,3]))
    rejected(align,np.array([2,2]),np.array([2,2]))
    execute()
