"""Build the bounded pieces of a signed ordinary table from one frozen manifest."""
import argparse,json,hashlib
from contact20 import *
import four20 as f
PHASES=('low','plus','minus','side0','side1')
PART={'plus':1,'minus':-1}
def code():
    files=[g.HERE/name for name in ('angles.py','gauge20.py','exact20.py','freeze20.py','action20.py',
            'angular20.py','block20.py','contact20.py','four20.py','worker20.py')]
    files.extend(g.HERE.parent/'d17'/name for name in ('contacts17.py','sites17.py','four17.py','gauge17.py','radial17.py'))
    return hashlib.sha256(''.join(g.sha(path) for path in files).encode()).hexdigest()
def idkey(k):return str(k) if type(k)==int else '.'.join(map(str,k))
def keys(phase,t):
    order=g.ORD[t]
    if phase.startswith('side'):return {key for key,p,m in d.cases(order,int(phase[-1]))}
    if phase=='low':
        return {k for k in c.expected() if (k!=15 if type(k)==int else d.category(k,order) in ('small','cross'))}
    assert phase in PART
    return {15}|{k for k in c.expected() if type(k)==tuple and d.category(k,order) in ('balanced','root')}

def tag(k,label):return 'bend_%s_%d_%d'%(idkey(k),label[0],label[1])
def bends(t):return {k for k in c.expected() if type(k)==tuple and d.category(k,g.ORD[t])=='bend'}
def payload(B,m,phase,t,values,gram=None,factors=None):
    assert set(values)==keys(phase,t) and all(.0001<x<1 for x in values.values())
    header=dict(code=code(),manifest=m,phase=phase,sweep=t,prices={idkey(k):float(x).hex() for k,x in values.items()})
    arrays={}
    if phase in PART:
        assert set(gram)==bends(t)
        for key,Y in gram.items():
            assert set(Y)==set(B.labels)
            for x,Z in Y.items():
                assert Z.shape==(B.dim[x],)*2
                arrays[tag(key,x)]=Z
        shifts,F=factors
        sec=B.sector[PART[phase]]
        assert set(shifts)=={j for j,n in sec.size.items() if n}
        assert all(0<v<.02 for v in shifts.values())
        arrays['shifts']=np.array([shifts.get(j,0.) for j in B.b.J])
        header['ranks']=list(f.RANKS)
        for side,Y in enumerate(F):
            assert set(Y)==set(range(len(f.RANKS)))
            for j,k in enumerate(f.RANKS):
                assert Y[j].shape==(sec.size[j],k)
                arrays['factor_%d_%d'%(side,j)]=Y[j]
    for A in arrays.values():assert A.dtype==np.float64 and np.isfinite(A).all()
    arrays['header']=np.array(json.dumps(header,sort_keys=True))
    return arrays

def file(root,phase,t):return root/('%s-%d.npz'%(phase,t))
def verify(path,values):
    with np.load(path,allow_pickle=False) as rec:
        assert len(rec.files)==len(values) and set(rec.files)==set(values)
        for k,v in values.items():
            A=rec[k]
            assert A.dtype==v.dtype and np.array_equal(A,v),k
def save(root,B,m,phase,t,values,gram=None,factors=None):
    path=file(root,phase,t)
    arrays=payload(B,m,phase,t,values,gram,factors)
    if not path.exists():
        with path.open('xb') as out:np.savez(out,**arrays)
    verify(path,arrays)
    bad=values.copy()
    k=next(iter(values))
    bad[k]*=.9995
    c.wrong(lambda:verify(path,payload(B,m,phase,t,bad,gram,factors)))
    del bad[k]
    c.wrong(lambda:payload(B,m,phase,t,bad,gram,factors))
    for key in sorted(values,key=str):g.note('price',phase,t,idkey(key),values[key])
    g.note('PASS piece',phase,t,len(values),'rejected reduced and missing',path.name,g.sha(path))

def run(a):
    root=frozen.folder(a.label)
    phase=a.phase
    g.note('worker source',code(),phase,a.sweep)
    B,T,V,K,m=setup(a.label)
    for t in ([0,1] if a.sweep is None else [a.sweep]):
        order=g.ORD[t]
        if phase=='low':
            values=lowcases(B,T,V,t)
            save(root,B,m,phase,t,values)
        elif phase in PART:
            s=PART[phase]
            H=B.high(K,order,s,float(g.ALPHA),a.block,True)
            values,gram=gates(B,H,V,t,s)
            factors=f.factors(B,H,t,s)
            save(root,B,m,phase,t,values,gram,factors)
        else:
            side=int(phase[-1])
            front=order[2*side:2*side+2]
            P=sidegrams(B,K,order,side,a.block)
            g.note('paired both signs',t,side)
            values={}
            for key,p,h in d.cases(order,side):
                D=dense(B,P,front,p,V,h)
                v=take_max(D)
                values[key]=sqrt(v+1.8e-8)+6.1*MASS
                g.note('dense bound',t,side,key,values[key])
                del D
            del P
            save(root,B,m,phase,t,values)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('label')
    p.add_argument('phase',choices=PHASES)
    p.add_argument('--sweep',type=int,choices=(0,1))
    p.add_argument('--block',type=int,default=6)
    a=p.parse_args()
    assert a.phase=='low' or a.sweep is not None
    run(a)
