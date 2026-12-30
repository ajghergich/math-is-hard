"""Small replay with frozen workers. Compare both pricing stages through size 14.
Run in the push directory with the project Python and one solver thread.
"""
from pathlib import Path
from hashlib import sha256
from collections import defaultdict,Counter
import sys,json,os
import numpy as np
R=Path.cwd()
H=R/'methods/highrank/d20'
D=H/'frontier'
def obj(p):return json.loads(p.read_bytes())
def sha(p):return sha256(p.read_bytes()).hexdigest()
# Check the release manifest before applying the original read-only import guard.
project=R.parent
allowed=set()
for line in (project/'SHA256SUMS').read_text().splitlines():
    h,name=line.split(maxsplit=1)
    path=(project/name).resolve()
    assert project in path.parents and sha(path)==h
    allowed.add(path)
def audit(event,args):
    if event!='open' or type(args[0]) not in (str,bytes):return
    path=Path(os.fsdecode(args[0])).absolute()
    if project not in path.parents:return
    if '__pycache__' in path.parts:return
    if path.resolve() not in allowed:raise RuntimeError('unlisted source requested')
    assert not (args[2] & (os.O_CREAT|os.O_WRONLY|os.O_RDWR|os.O_TRUNC))
sys.addaudithook(audit)
sys.path.insert(0,str(D))
import cap,checkcaps,recount
from cap import f,c
assert __debug__ and D==cap.F
checkcaps.check()
ordinary,rows,tab,ref=cap.init()
chain,other,stab,ref2=cap.initialize(D/'chain6.jsonl',6,'twirl')
assert ref==ref2 and rows==other
chain['finder']=recount.from_middle
small=obj(D/'short-paths.json')['items']
full=obj(D/'full17.json')
with np.load(D/'probe14.npz',allow_pickle=False) as archive:
    known={field:archive[field] for field in ('n','x','y')}
labels=defaultdict(list)
gain=Counter()
count=0
# Validate the physical keys from untransposed and transposed masks.
def edges(m,t):
    out=[]
    for iy,ix in zip(*np.nonzero(m)):
        for axis in (0,1):
            if int(m[iy,ix]) & (4<<axis):
                out.append((int(iy),int(ix),3-axis) if t else (int(ix),int(iy),2+axis))
    return tuple(sorted(out))
for limit in [11,14]:
    for w in range(2,5 if limit==11 else 7):
        sums=defaultdict(lambda:[0,0,0,0,0])
        for n,M in ordinary['fin_graphs'](w,limit):
            for t in range(1+(M.shape[1]!=w)):
                # Change the batch order in one of the evaluations.
                b=f.evaluate(ordinary,M,t,tab)
                a=f.evaluate(chain,M[::-1],t,stab)
                for j,m in enumerate(M):
                    old=[int(r[j]) for r in b]
                    new=[int(r[-1-j]) for r in a]
                    assert all(0<u<=v for u,v in zip(new,old))
                    if limit==11:
                        key=edges(m,t)
                        assert key not in labels
                        labels[key]=([n]+old,[n]+new)
                    else:
                        sums[n]=[x+y for x,y in zip(sums[n],[1]+old+new)]
                        assert int(known['n'][count])==n
                        assert [int(known[k][count]) for k in ('x','y')]==old
                        count+=1
                    gain[n]+=new[1]<old[1]
        print('verified strip width',w,'through',limit,'cumulative counts',len(labels),count)
        if limit==14:
            for n in (12,13,14):
                old=ref['parts'][str(w)][n-12]
                new=full['parts'][str(w)][n-12]
                assert sums[n]==old+new[1:] and old[0]==new[0]
assert len(labels)==513 and c.digest(sorted(labels))==c.SMALL
assert [labels[k][0] for k in sorted(labels)]==ref['small']
assert [labels[k][1] for k in sorted(labels)]==small
assert count==len(known['n'])==37485
print('PASS re-evaluated both finite prices for all 513 small keys and',count,'medium keys')
print('strict raw marked improvements by size',sorted(gain.items()))
