"""Check the positive branching charges and bound the two wide dimer tails."""
from outer import *
import argparse
def check_finite(y,b):
    assert y['mode']=='finite'
    rows={(r,n):(k,v) for r,n,k,v in y['items']}
    assert len(rows)==len(y['items'])==22
    for r in (2,3):
        for n in range(2+2*r,18):
            assert min(rows[r,n])>0
    assert [rows[2,n][0] for n in (6,7,8)]==[2,2,20]
    assert sum(rows[3,n][0] for n in range(8,12))==513
    assert [rows[3,n][0] for n in range(12,18)]==[1927,6616,28942,100716,406185,1441676]
    t=sum(F(v,2**66)*b**n for r,n,k,v in y['items'])
    assert t==F(y['cell'])
    return t
def check_narrow(y):
    assert y['mode']=='narrow'
    k,j=y['end'],y['join']
    assert k in (10,11,12) and j in (10,11)
    tags={f'width{w}-{n}' for w in (5,6) for n in range(18,2*k+2)}
    tags.update(['width13-15-end8-stop0','width11-12-end9-stop0','width10-10-end9-stop0'])
    tags.update(f'width{w}-{w}-end{u}-stop{v}' for w in range(7,10) for u,v in ((9,2*j),(j,0)))
    total=F(0)
    for tag,x,v in y['items']:
        assert tag in tags and min(F(x),F(v))>0
        tags.remove(tag)
        total+=F(v)/10**6
    assert not tags and total==F(y['cell'])
    return total
def fail(fn,*x):
    try:fn(*x)
    except (KeyError,AssertionError,ValueError):return
    raise ArithmeticError('broken control accepted')
def go(o):
    name=o.name
    case=R/name
    sys.path.insert(0,str(case))
    import close2 as h
    assert Path(h.__file__).resolve()==case/'close2.py'
    if o.table is None:
        d=20 if name=='g20' else 15
        o.table=R/f'methods/highrank/d{d}/runs/d{d}/{name}'/('patched' if d==20 else 'checked')/'minimum-fit.json'
    meta=o.table.with_name(o.table.name.replace('-fit','-meta'))
    rows,z,sp,data=record(name,o.table,o.local)
    assert h.S==data['state'] and h.g==F(z['manifest']['g'])
    b=h.b
    assert b==1/(1-F(z['down']))
    tab,special,K=adapt(rows,z,sp)
    row,wide=caps(tab,z,special)
    assert 0<row and 0<wide
    print('caps',row,wide)
    cost={'base':F(z['base'],z['scale'])}
    bandfile=o.band or case/'band1.json'
    band=load(bandfile)
    assert band['width']==22 and band['data_sha']==data['table'] and band['special_sha']==sha(meta)
    assert F(band['b'])==b and F(band['raw'])>0
    n,peak=h.product_peak(b,F(band['tilt']),33)
    cost['band']=row*peak*F(band['raw'])
    print('band',sha(bandfile),'peak',n,'cell',float(cost['band']))
    widefile=o.wide or case/'wide1.log'
    log=widefile.read_text()
    tilt=F(h.line(log,'stage table ').split(' tilt ')[1].split()[0])
    assert tilt>b
    v=h.sweep(log,data['table'],tilt,wide,23,True)
    cost['wide']=v[1]/10**6
    assert cost['wide']>0
    print('wide',sha(widefile),'tilt',tilt,'cell',float(cost['wide']))
    if o.tails:return
    extra=dict(b=str(b),base=str(cost['base']),K=K,script=sha(A/'branching.py'),builder=sha(A/'dimer.py'),
               source=sha(R.parent/'sprint6785-20261229/candidate/run.py'))
    for kind in ('finite','narrow'):
        f=getattr(o,kind) or A/(name+kind+'.json')
        y=load(f)
        assert all(y[k]==v for k,v in {**data,**extra}.items())
        bad=deepcopy(y)
        bad['items'].pop()
        if kind=='finite':
            cost[kind]=check_finite(y,b)
            fail(check_finite,bad,b)
        else:
            cost[kind]=check_narrow(y)
            fail(check_narrow,bad)
        print(kind,sha(f),'cell',float(cost[kind]),'missing class rejected')
    D=sum(cost.values())/4
    cap=F(ceil(10**7*D),10**7)
    assert D<=cap<D+F(1,10**7)
    print('dimer per spin upper',float(D),'outward',cap,'conditional on ordinary deletion and local bounds')
    print('exact costs per cell',json.dumps({k:str(v) for k,v in cost.items()}))
if __name__=='__main__':
    assert __debug__
    p=argparse.ArgumentParser()
    p.add_argument('name',choices=['g20','j15'])
    for k in ('table','local','band','wide','finite','narrow'):p.add_argument('--'+k,type=Path)
    p.add_argument('--tails',action='store_true')
    go(p.parse_args())
