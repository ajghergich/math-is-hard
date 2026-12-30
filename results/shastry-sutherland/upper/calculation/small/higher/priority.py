"""Rank binary tests by actual J15 savings. This is a scheduling heuristic."""
import pay
from pay import R,F,vr,chart,BASE,sha
m,k,t,ch,tar,b,p,dm=pay.context('j15')
group=vr.finite('j15',m['frozen'],R/'j15/fin1.json',k,b,R/'methods/highrank/d15/runs/d15/j15/checked/minimum-fit.json')
assert sha(BASE/'j125-checked.json')=='5343032dd20c1f181a105e10607b5764b52f510a731b4159c18bfbe00ae591d6'
out=chart.read(BASE/'j125-checked.json')
rows=[]
for i in range(513):
    if t[i]!='binary' or str(i) not in out:continue
    a=group[i][-1]
    fee=F(out[str(i)][1])
    rows.append((a-min(fee,a),i))
order=sorted(rows,reverse=True)
assert len(order)==123
prev=0
times={}
assert sha(BASE/'j-123.log')=='009c97e1e524a9a8d52ac26e3fa050839492f5debc9a758b4848c187cff1e5c8'
for row in pay.observed(BASE/'j-123.log'):
    if row['event']=='graph':times[row['i']]=row['seconds']-prev
    prev=row['seconds']
for i,j in [(0,12),(12,24),(24,40),(40,60),(60,90),(90,123)]:
    ids=sorted([x[1] for x in order[i:j]])
    fn=BASE/('transfer-%d-%d.ids'%(i,j))
    assert ids==list(map(int,fn.read_text().split()))
    print(fn.name,'seconds on J15',float(sum(times[x] for x in ids)),
          'savings on J15 in µ',vr.micros(sum(x[0] for x in order[i:j])))
