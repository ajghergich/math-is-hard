"""Guard the two grid measurements without changing the binary closure code."""
import sys,math,argparse,hashlib
from pathlib import Path
BASE=Path(__file__).resolve().parent
SMALL=BASE.parent
sys.path[:0]=[str(SMALL/'variants'),str(SMALL)]
sys.modules.setdefault('guard',sys.modules[__name__])
import chart,worker,graph
from chart import sha,adapt
from worker import emit
STAT={}
CEILINGS={'input':100,'proposal':10**6,'factor':2**30,'difference':3*10**14,
          'rows':5671,'columns':55}

def test(name,q):
    value=float(q)
    assert 0<=value<CEILINGS[name],(name,value)
    top,count=STAT.get(name,(0.,0))
    STAT[name]=(max(value,top),count+1)

def patch(source):
    def edit(a,b):
        nonlocal source
        source=adapt.fix(source,a,b)
    edit('        Y,y,h=side(j+1,u)\n','''        Y,y,h=side(j+1,u)
        guard_test('input',x+y+r+h)
''')
    edit('          P,R=mat0(L),mat0(M)\n','''          P,R=mat0(L),mat0(M)
          guard_test('rows',max(len(P),len(R)))
          guard_test('columns',max(P.shape[1],R.shape[1]))
''')
    edit('3e-10*np.trace(G)*np.trace(D)','3e-10*np.trace(G)*np.trace(D)+1e-180')
    edit('          T/=bal\n','''          T/=bal
          guard_test('proposal',norm(T)+norm(W))
''')
    edit('          V=R@T\n','''          V=R@T
          for t0 in (P,R,U,V,W,T):guard_test('factor',norm(t0))
''')
    edit('          dif=P-U@T.T\n','''          dif=P-U@T.T
          guard_test('difference',norm(dif))
''')
    edit('        e0=x*h+r*y+r*h\n','''        e0=x*h+r*y+r*h+1e-100
''')
    source='from guard import test as guard_test\n'+source
    compile(source,'<guarded-grid>','exec')
    return source

def code(m):return patch(chart.code(m))

def identity(label):
    m=chart.meta(label)
    assert m['worker']=='2c64f7a2305235897f83adae53690c292723ff1f171916fe2e603c102ea6bdd8'
    assert m['chart']=='08c3cfd14e2db97846df0438a667cd8ebaf5c738cc3b640769cbb954f954f663'
    return dict(base=m,guard=sha(Path(__file__)),guarded=hashlib.sha256(code(m['frozen']).encode()).hexdigest())

def check_stat(s):
    assert set(s)==set(CEILINGS)
    for name,(x,n) in s.items():
        assert math.isfinite(x) and 0<=x<CEILINGS[name] and type(n)==int and n>0
    assert s['factor'][1]==6*s['proposal'][1] and 1<=s['input'][1]<=s['proposal'][1]
    assert all(s[name][1]==s['proposal'][1] for name in ('rows','columns','difference'))
    assert s['proposal'][1]<=5*s['input'][1]

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('label',choices=('control','a12'))
    p.add_argument('--show',action='store_true')
    a=p.parse_args()
    root,ch,m=chart.bind(a.label)
    if a.show:print(code(m));return
    keys=graph.keys()
    emit('request',meta=identity(a.label),ids=[3,39],ranks=None)
    worker.code=code
    group=worker.model(root,ch,m,None)
    for name,key in chart.fixtures():
        row=worker.measure(group,key,False)
        assert row['method']=='binary' and not STAT
        emit('fixture',name=name,**row)
    log=[]
    for i in (3,39):
        STAT.clear()
        row=worker.measure(group,keys[i],True)
        assert row['method']=='grid'
        check_stat(STAT)
        log.append([i,*[row[s] for s in ('n','k','key','method','dyadic')]])
        emit('graph',i=i,guards=STAT,**row)
    emit('result',count=2,mask=hex((1<<3)+(1<<39)),digest=graph.digest(log))
if __name__=='__main__':main()
