"""Evaluate the finite improvement over cfinal1. Retain all untested totals unchanged."""
import argparse,resource
from cap import *
def study(a,initialize=initialize):
    file=F/'chain6.jsonl'
    assert f.sha(file)=='1f5fb93a08c9a7d33fcba3bea39e8231f3276fdb728afa5a4af55d6c49aed05d'
    e,rows,tab,old=initialize(file,a.length,a.mode)
    table=old['parts']
    assert list(sorted(map(int,table)))==list(range(2,8))
    base=c.combine(table)
    c.verify(base)
    output={}
    if a.limit<=14:
        known=dict(np.load(F/'probe14.npz'))
        p=0
        gain=[]
    for w in range(2,8):
        acc=[[0]*3 for _ in range(6)]
        if w<=(a.limit-2)//2:
            for n,M in e['fin_graphs'](w,a.limit):
                for tr in range(1+(w!=M.shape[1])):
                    x,y=f.evaluate(e,M,tr,tab)
                    if a.limit<=14:
                        limit=p+len(x)
                        assert np.all(known['n'][p:limit]==n)
                        assert np.all(known['x'][p:limit]>=x)
                        assert np.all(known['y'][p:limit]>=y)
                        gain.extend((known['y'][p:limit]-y)*(500/499)**n*10**6/(1<<66))
                        p=limit
                    for j,v in enumerate([len(x),*c.two_sums(x,y)]):acc[n-12][j]+=v
                    assert resource.getrusage(resource.RUSAGE_SELF).ru_maxrss<1200000000
        prior=table[str(w)]
        acc[a.limit-11:]=prior[a.limit-11:]
        for u,v in zip(acc,prior):
            assert u[0]==v[0] and u[1]<=v[1] and u[2]<=v[2]
        output[str(w)]=acc
        c.note('width',w,'subtotal',c.micro(*c.evaluate(acc)))
    now=c.combine(output)
    c.verify(now)
    change=[[a,x-u,y-v] for (a,x,y),(b,u,v) in zip(base,now)]
    print('per size gains',[(n,c.micro(*c.price([n,x,y]))) for n,(k,x,y) in enumerate(change,12)])
    print('before',c.micro(*c.evaluate(base)),'after',c.micro(*c.evaluate(now)),'gain',c.micro(*c.evaluate(change)))
    if a.limit<=14:
        print('label count, improved, matched cfinal1',p,sum(x>0 for x in gain))
        for i in np.argsort(-np.array(gain))[:10]:print('saving',known['code'][i],float(gain[i]))
    if a.save:
        assert a.mode!='ideal'
        path=F/a.save
        assert path.parent==F
        new=dict(old,parts=output,replacement=dict(old=f.sha(H/'cfinal1.json'),limit=a.limit,length=a.length,mode=a.mode,chain=f.sha(file),source={x:f.sha(F/x) for x in ['probe.py','paths.py','price.py','cap.py','eval.py']}))
        with path.open('x') as fp:json.dump(new,fp,separators=(',',':'))
        assert f.st.read(path)==new
        print('saved',path,f.sha(path))
def parse():
    p=argparse.ArgumentParser()
    p.add_argument('--limit',type=int,choices=range(14,18),default=14)
    p.add_argument('--length',type=int,choices=range(2,7),default=6)
    p.add_argument('--mode',choices=['raw','twirl','ideal'],default='raw')
    p.add_argument('--save')
    return p.parse_args()
if __name__=='__main__':study(parse())
