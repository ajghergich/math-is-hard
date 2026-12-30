"""Print descriptive ratios from saved floating-point price arrays, without NumPy."""
import sys,ast,struct,zipfile,hashlib,math
from pathlib import Path
from itertools import product
def read(src):
    print('input',src,hashlib.sha256(src.read_bytes()).hexdigest())
    out={}
    with zipfile.ZipFile(src) as z:
        for i,k in enumerate(('one','horizontal','vertical')):
            a=z.read(k+'.npy')
            assert a[:8]==b'\x93NUMPY\x01\0'
            n=int.from_bytes(a[8:10],'little')
            h=ast.literal_eval(a[10:10+n].decode())
            dims=(2,16) if not i else (2,16,16)
            assert h=={'descr':'<f8','fortran_order':False,'shape':dims}
            x=struct.unpack('<%dd'%math.prod(dims),a[10+n:])
            for ix,v in zip(product(*(range(m) for m in dims)),x):
                if math.isfinite(v):
                    out[(ix[0],*ix[1:]) if not i else (ix[0],i-1,*ix[1:])]=v
    return out
def show(a,b):
    z={}
    for k in a:
        if k[0]:continue
        met=k[1:]
        name='site'+str(bin(met[0]).count('1')) if len(met)==1 else ''.join(sorted(str(bin(m).count('1')) for m in met[1:]))
        def value(X,t):
            if len(met)==1:return X[(t,)+met]
            return min(X[(t,)+met],X[t,met[1]]*X[t,met[2]])
        ratio=math.sqrt(value(a,0)*value(a,1)/value(b,0)/value(b,1))
        z.setdefault(name,[]).append((ratio,met))
    for name,v in sorted(z.items()):print(name,'count',len(v),'minimum',min(v),'maximum',max(v))
if __name__=='__main__':show(*[read(Path(p)) for p in sys.argv[1:]])
