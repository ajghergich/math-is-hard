"""Run small matrix tests on the numerical code without the large witness."""
from pathlib import Path
from fractions import Fraction as F
import json
import os
import runpy
import sys

if not __debug__:
    raise SystemExit("Enable Python assertions.")
D = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(D), str(D / "controls")]
import replay

for name in replay.THREADS:
    os.environ[name] = "1"
import numpy as np
import local_occupation
import scaled_local
import site_local
import tight_local
import matching

p = runpy.run_path(str(D / "packet/run.py"))["certified_lower_bound"].__globals__


def local_tests():
    local_occupation.controls()
    scaled_local.check()
    site_local.controls(D / "packet")
    tight_local.controls(D / "packet")
    # The original test named "placement" fails at the earlier symmetry check.
    # This example reaches the final placement sum in the numerical code.
    args = json.loads((D / "local-args.json").read_text())
    sites = list(map(int, args[1].split(",")))
    w = list(map(int, args[2].split(",")))
    site_local.geometry(p, sites)
    matching.verify(p, w)
    for j in (0, 3, 6, 9):
        w[j] += 2
        w[j + 1] -= 1
        w[j + 2] -= 1
    assert sum(w) == 0
    try:
        matching.verify(p, w)
    except AssertionError as error:
        trace = error.__traceback__
        while trace.tb_next:
            trace = trace.tb_next
        path = Path(trace.tb_frame.f_code.co_filename)
        assert path.resolve() == (D / "controls/matching.py").resolve()
        statement = path.read_text().splitlines()[trace.tb_lineno - 1].strip()
        assert statement == "assert set(totals.values())=={0}"
        print("Rejected balanced, symmetric damage at the placement sum")
    else:
        raise ValueError("Accepted a nonzero placement sum")


rng=np.random.default_rng(97317)
base=F(1,1<<15)
def reject(fn,*a):
    try:fn(*a)
    except ValueError:return
    raise AssertionError('accepted broken input')
def exact(z):return F.from_float(float(z))
def test(m,n,step,batch,want=True):
    y=rng.integers(-14000,14000,size=(m,n),dtype=np.int64)
    if not want:y[-1,-1]=3*(1<<18)
    panels=p['lower_panels'](n,step)
    sq=np.zeros(n)
    store=F()
    count=0
    for i in range(0,m,batch):
        store+=p['subtract_gram'](panels,y[i:i+batch].astype(float)/(1<<18),sq,step)
        count+=1
    cap=F(1)
    cushion=base+store
    entry,t=p['panel_shift'](panels,sq,m,min(m,batch),count,F(1,1000),cap,cushion,step,store)
    if not want:
        reject(p['panel_reserve'],panels,n,entry,cushion,step,store,count)
        return
    target=-(y.T@y)
    def lower():
        a=[[F() for j in range(n)] for i in range(n)]
        for j,(top,tail) in enumerate(panels):
            first=j*step
            for r,row in enumerate(np.vstack((top,tail))):
                for h,x in enumerate(row[:r+1]):a[first+r][first+h]=exact(x)
        return a
    def square(a,product=False):
        err=F()
        for i in range(n):
            for j in range(i+1):
                true=F(int(target[i,j]),1<<36)+(t*t-cushion if i==j else 0)
                pred=sum(a[i][k]*a[j][k] for k in range(j+1)) if product else a[i][j]
                err+=(2-(i==j))*(true-pred)**2
        return err
    assert square(lower())<=(entry*n+(1+p['gamma'](count+1))*store)**2
    reserve=p['panel_reserve'](panels,n,entry,cushion,step,store,count)
    assert reserve>0 and square(lower(),True)<=(cushion-reserve)**2
    return store
def numeric():
    cost=F();trials=0
    for m,n in ((9,8),(11,11),(39,23),(47,36)):
        for b,h in ((1,3),(8,7),(15,11),(384,1536)):
            cost+=test(m,n,b,h)
            test(m,n,b,h,False)
            trials+=1
    assert cost>0
    print('paired direct rational Gram and factor checks',trials,'positive and',trials,'negative, aggregate cast budget',float(cost))
    for n in (385,773):
        panels=p['lower_panels'](n,384)
        for h,z in panels:np.fill_diagonal(h,1)
        panels[0][1][-1,0]=2.
        reject(p['panel_reserve'],panels,n,F(),base,384,F(),1)
    save=np.linalg.inv
    try:
        np.linalg.inv=lambda a:save(a)*.75
        reject(test,33,21,5,4)
    finally:np.linalg.inv=save
    print('two partial-panel indefinites and bad inverse rejected')
    for step in (False,0,-2,1025):reject(p['lower_panels'],10,step)
    for x in (np.nan,np.inf,-np.inf,2.**90):reject(p['defect_square'],np.array([x]))
    for x in (2.**-904,2.**-800,2.**-3,2.**89):
        v=np.full(13,x)
        assert p['defect_square'](v)>=13*exact(x)**2
    print('scaling grid endpoints, nonfinite and malformed panel controls passed')


if __name__ == "__main__":
    local_tests()
    with np.errstate(all="ignore"):
        numeric()
