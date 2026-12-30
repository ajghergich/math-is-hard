"""A finite census with independent diagonal profiles on unbroken row strips."""
from pathlib import Path
from fractions import Fraction as Q
import json,hashlib,sys,re,argparse
import numpy as np
from closed import ROOT,P,read,ref,sha,stamps
if not __debug__:raise RuntimeError('enable assertions')
def brute(n,root,mask,Z,gaps,outer,normal):
    # Check the first diagram in a small batch by complete tilings and row signs.
    options=[[] for _ in range(n)]
    active=np.flatnonzero(root<n)
    for j in active:
        t=int(mask[j])
        assert t>0 and t&-t==1<<int(root[j])
        options[int(root[j])].append((int(j),t))
    labels=gaps[0].cumsum()
    m=1<<int(labels[-1])
    best=[[1<<26,1<<26] for _ in range(int(active[-1])+1)]
    win=1<<26
    def visit(used,tiles):
        nonlocal win
        if used==(1<<n)-1:
            for changes in range(2*m):
                prices=[]
                for j,t in tiles:
                    row=int(labels[(t&-t).bit_length()-1]); stop=int(labels[t.bit_length()-1])
                    sign=changes>>row&1
                    if any((changes>>r&1)!=sign for r in range(row+1,stop+1)):break
                    prices.append((j,sign,int(Z[j,sign])))
                else:
                    total=sum(z for _,_,z in prices)
                    win=min(win,total)
                    for j,sign,z in prices:best[j][sign]=min(best[j][sign],total-z)
            return
        pos=((used+1)&~used).bit_length()-1
        for j,t in options[pos]:
            if not t&used:visit(used|t,tiles+[(j,t)])
    visit(0,[])
    assert win==min(normal[0]) and all(best[j]==list(outer[j]) for j in active)
def engine(c):
    assert sha(c.source)=='8bc7f1c80bfcecf55df01d912b3cf7b36926af406b7e67de7a11ea925d8dcfd8'
    code=c.code
    t=code[code.index('def fin_price('):code.index('def fin_mark(')]
    def replace(old,new):
        nonlocal t
        assert t.count(old)==1,old
        t=t.replace(old,new)
    replace('outside,normal,layers=fin_dag(B,n,root,tiles,Z)','''assert extra_info is None
  rows=(P//(w+2)).reshape(B,n)
  gaps=np.zeros((B,n),bool)
  gaps[:,1:]=(rows[:,1:]!=rows[:,:-1])
  outside,normal,layers=fin_dag(B,n,root,tiles,Z,gaps)''')
    replace('def fin_dag(B,n,root,mask,Z):','def fin_dag(B,n,root,mask,Z,gaps):')
    replace('  for i in range(n):\n    take=', '''  changes=[]
  for i in range(n):
    free=np.flatnonzero((q&((1<<(n-i))-1))==0)
    k=free[gaps[q[free]>>(n-i),i]]
    if len(k):F[:,k]=F[:,k].min(axis=0)
    changes.append(k)
    take=''')
    replace('    R=S\n  assert np.array_equal(F,R)','''    k=changes.pop()
    if len(k):S[:,k]=S[:,k].min(axis=0)
    R=S
  assert not changes
  # Terminal vectors fix the final and initial profile, respectively.
  assert np.array_equal(F.min(0),R.min(0))''')
    replace('  return outside[:,:-1].T,F.T,layers','''  if n<=9:brute(n,root,mask,Z.T,gaps,outside.T,F.T)
  return outside[:,:-1].T,F.T,layers''')
    out=c.environment()
    out['brute']=brute
    assert 'fin_dag' in out and 'fin_price' in out
    exec(compile(t,'sprint#strips','exec'),out)
    return out
def main():
    p=argparse.ArgumentParser()
    p.add_argument('case',choices=('j15','g20'))
    p.add_argument('folder')
    p.add_argument('--limit',type=int,choices=range(12,18),default=14)
    p.add_argument('--baseline',type=Path)
    p.add_argument('--save')
    p.add_argument('--one',action='store_true')
    p.add_argument('--compare',action='store_true')
    p.add_argument('--static',action='store_true')
    a=p.parse_args()
    assert re.fullmatch(r'[A-Za-z0-9_-]+',a.folder) and (a.case!='j15' or a.folder=='checked')
    assert not a.save or (a.baseline and re.fullmatch(r'[A-Za-z0-9_-]+',a.save))
    sys.path.insert(0,str(P/a.case))
    import census as c
    assert Path(c.__file__).resolve()==P/a.case/'census.py'
    e=engine(c)
    if a.static:
        print('compiled both finite kernels')
        return
    d=c.environment()
    info=stamps(a.case,a.folder)
    assert c.BETA==Q(info['beta']) and c.G==Q(info['g'])
    prices=read(ref(a.case,a.folder))
    c.witness(prices,e['fin_data']())
    tab=e['fin_prepare'](prices)
    assert not e['forbidden'].any() and not d['omit'] and not e['omit']
    d['forbidden']=e['forbidden'].copy()
    assert all(max(row[-4:-2])<1<<60 for row in prices if row[0]=='GROUP' and row[2]==1)
    c.note('strips',info)
    if a.baseline:
        old=read(a.baseline)
        assert old['source_sha']==sha(c.source) and old['data_sha']==info['prices']
        assert c.BETA==Q(old['b']) and c.G==Q(old['g'])
        assert len(old['small'])==513 and old['keys_digest']==c.SMALL
        assert 'replacement' not in old
        c.verify(c.combine(old['parts']))
    def sums(n,x,y):
        u,v=c.two_sums(x,y)
        return [len(x),u,v]
    def alternate(env,T,tr):
        # A wider frontier can occur when the long axis is scanned first.
        step=512 if T.shape[2]>=7 else 2048
        if len(T)<=step:return env['fin_price'](T,tr,tab)
        prices=[env['fin_price'](T[j:j+step],tr,tab) for j in range(0,len(T),step)]
        return tuple(np.concatenate(a) for a in zip(*prices))
    def costs(M,tr,verify):
        x,y=e['fin_price'](M,tr,tab)
        if not a.one or verify:
            T=M.transpose(0,2,1)
            T=((T&5)<<1)|((T&10)>>1)
            u,v=alternate(e,T,1-tr)
        if verify:
            p,q=d['fin_price'](M,tr,tab)
            r,s=alternate(d,T,1-tr)
            assert np.array_equal(p,r) and np.array_equal(q,s)
            assert np.all(x<=p) and np.all(y<=q) and np.all(u<=p) and np.all(v<=q)
        if not a.one:x,y=np.minimum(x,u),np.minimum(y,v)
        return x,y,(p,q) if verify else None
    small={}
    for w in range(2,5):
        for n,M in e['fin_graphs'](w,11):
            for tr in range(1+(w!=M.shape[1])):
                x,y,(p,q)=costs(M,tr,True)
                for j,m in enumerate(M):
                    k=c.tag(m,tr);assert k not in small
                    small[k]=[n,int(x[j]),int(y[j])],[n,int(p[j]),int(q[j])]
    assert c.digest(sorted(small))==c.SMALL and len(small)==513
    now,before=map(list,zip(*(small[k] for k in sorted(small))))
    if a.baseline:assert before==old['small']
    def subtotal(rows):
        return c.micro(*[sum(z) for z in zip(*(c.price(row) for row in rows))])
    c.note('8..11 prior then strips',subtotal(before),subtotal(now))
    for i in [39,51,59,73,304]:print(i,subtotal([before[i]]),subtotal([now[i]]))
    table={};previous={}
    for w in range(2,8):
        acc=[[0,0,0] for _ in range(6)]
        check=[[0,0,0] for _ in range(6)]
        if w<=(a.limit-2)//2:
            for n,M in e['fin_graphs'](w,a.limit):
                for tr in range(1+(w!=M.shape[1])):
                    x,y,uv=costs(M,tr,a.compare or not a.baseline)
                    for j,v in enumerate(sums(n,x,y)):acc[n-12][j]+=v
                    if uv:
                        for j,v in enumerate(sums(n,*uv)):check[n-12][j]+=v
        if a.baseline:
            ref0=old['parts'][str(w)]
            if a.compare:assert check[:a.limit-11]==ref0[:a.limit-11]
            check=ref0
            acc[a.limit-11:]=check[a.limit-11:]
        for u,v in zip(acc,check):
            assert u[0]==v[0] and u[1]<=v[1] and u[2]<=v[2]
        table[str(w)]=acc;previous[str(w)]=check
        c.note('width',w,'after',c.micro(*c.evaluate(acc)))
    after=c.combine(table);orig=c.combine(previous)
    assert [r[0] for r in after[:a.limit-11]]==c.COUNTS[:a.limit-11]
    if a.baseline or a.limit==17:c.verify(after)
    gains=[(n,x-u,y-v) for n,((m,x,y),(k,u,v)) in enumerate(zip(orig,after),12)]
    c.note('gain 12..'+str(a.limit),subtotal(gains))
    if a.save:
        z=dict(old,parts=table,small=now,replacement=dict(old=sha(a.baseline),limit=a.limit,one=a.one,source=sha(Path(__file__))))
        file=ROOT/(a.save+'.json')
        with file.open('x') as f:json.dump(z,f,separators=(',',':'))
        assert read(file)==z
        print('saved',file,sha(file))
if __name__=='__main__':main()
