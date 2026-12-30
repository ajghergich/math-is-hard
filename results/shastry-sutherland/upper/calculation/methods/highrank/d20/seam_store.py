"""Store one running Gram in exact charge blocks. No pickle or lossy conversion."""
from pathlib import Path
from itertools import product
import numpy as np
import hashlib,json,os,re

def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for r in iter(lambda:f.read(1<<20),b''):h.update(r)
    return h.hexdigest()
def size(q):return sum(p.stat().st_size for p in q.iterdir() if p.is_file())

def channels(Y,c):return [k for k in Y.keys if not c or k not in (-3,-4)]
def slots(dev,Y,c):
    return {k:np.array([0]) if k in (-3,-4) else dev.idx[c] for k in channels(Y,c)}

def pack(dev,Y):
    out={}
    for c in dev.idx:
        index=slots(dev,Y,c)
        out['z%d'%c]=np.block([[Y.Z[a,b][np.ix_(i,j)] for b,j in index.items()] for a,i in index.items()])
    for s in (0,1):
        for (c,v),g in Y.traces[s].items():
            if (c,v)<(0,0):continue
            k=channels(Y,c)
            assert set(g)==set(product(k,repeat=2))
            out['t%d_%d_%d'%(s,c,v)]=np.block([[g[a,b] for b in k] for a in k])
    for name,x in Y.masses.items():out['m%d'%name]=x
    assert all(x.dtype==np.float64 and np.isfinite(x).all() for x in out.values())
    assert sum(x.nbytes for x in out.values())<=44410000
    return out

def unpack(dev,Y,data):
    def split(c,a):
        ids=slots(dev,Y,c)
        bounds=np.cumsum([0]+[len(i) for i in ids.values()])
        parts={name:slice(h,k) for name,h,k in zip(ids,bounds,bounds[1:])}
        assert a.dtype==np.float64 and a.shape==(bounds[-1],bounds[-1]) and np.isfinite(a).all()
        return {(i,j):a[x,y].copy() for i,x in parts.items() for j,y in parts.items()}
    found=set()
    for name in data.files:
        if name=='meta':continue
        x=data[name]
        if name[0]=='z':
            c=int(name[1:])
            found.add(c)
            ids=slots(dev,Y,c)
            for (i,j),u in split(c,x).items():Y.Z[i,j][np.ix_(ids[i],ids[j])]=u
        elif name[0]=='t':
            s,c,v=map(int,name[1:].split('_'))
            assert s in (0,1) and (c,v)>=(0,0)
            part=Y.traces[s][c,v]=split(c,x)
            if (c,v)!=(0,0):
                inv=np.searchsorted(dev.idx[c],Y.rev[dev.idx[-c]])
                assert np.array_equal(dev.idx[c][inv],Y.rev[dev.idx[-c]])
                rev={i:([0] if i in (-3,-4) else inv) for i in channels(Y,c)}
                Y.traces[s][-c,-v]={(i,j):t[np.ix_(rev[i],rev[j])] for (i,j),t in part.items()}
        else:
            assert name[0]=='m' and x.shape==(2,17) and x.dtype==np.float64 and np.isfinite(x).all()
            Y.masses[int(name[1:])]=x
    assert found==set(dev.idx)
    return Y

def equal(A,B):
    assert A.j==B.j and A.keys==B.keys
    def same(x,y):
        assert set(x)==set(y)
        assert all(np.array_equal(x[i],y[i]) for i in x)
    same(A.Z,B.Z);same(A.masses,B.masses)
    for s in (0,1):
        assert set(A.traces[s])==set(B.traces[s])
        for key in A.traces[s]:same(A.traces[s][key],B.traces[s][key])
def entry(folder,j):return folder/('port%d.json'%j)
def getfile(folder,j):
    f=entry(folder,j)
    if not f.exists():return None
    item=json.loads(f.read_text())
    assert set(item)=={'file','sha256'}
    assert re.fullmatch('port%d-[0-9]+.npz'%j,item['file']) and '/' not in item['file']
    path=folder/item['file']
    assert sha(path)==item['sha256']
    return path
def load(path,dev,Y,stamp):
    with np.load(path,allow_pickle=False) as data:
        meta=json.loads(str(data['meta']))
        assert set(meta)=={'stamp','port','step'} and meta['stamp']==stamp and meta['port']==Y.j
        assert type(meta['step'])==int and 1<=meta['step']<=245
        unpack(dev,Y,data)
    return meta['step']
def save(folder,dev,Y,stamp,step):
    j=Y.j
    prev=getfile(folder,j)
    fname='port%d-%d.npz'%(j,step)
    path=folder/fname
    meta=dict(stamp=stamp,port=j,step=step)
    tmp=folder/('port%d.part'%j)
    with tmp.open('xb') as f:
        np.savez(f,meta=json.dumps(meta,sort_keys=True),**pack(dev,Y))
        f.flush();os.fsync(f.fileno())
    assert tmp.stat().st_size<=44500000 and size(folder)<=225000000
    check=type(Y)(dev,j)
    assert load(tmp,dev,check,stamp)==step
    equal(Y,check)
    key=sha(tmp)
    assert not path.exists()
    tmp.rename(path)
    receipt=entry(folder,j)
    notice=folder/('port%d.json.new'%j)
    with notice.open('x') as f:
        json.dump(dict(file=fname,sha256=key),f)
        f.flush();os.fsync(f.fileno())
    os.replace(notice,receipt)
    assert getfile(folder,j)==path
    if prev:prev.unlink()
    return key,path.stat().st_size
def recover(folder):
    # Only the named single-writer job owns disposable, interrupted snapshots.
    for j in range(4):
        valid=getfile(folder,j)
        for p in folder.iterdir():
            if p==valid:continue
            if p.name in ('port%d.json.new'%j,'port%d.part'%j) or re.fullmatch(r'port%d-[0-9]+\.npz'%j,p.name):
                p.unlink()
