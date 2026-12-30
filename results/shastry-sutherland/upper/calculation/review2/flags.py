"""Compare exactly representable products across both installed NumPy builds."""
import numpy as np
import sys,warnings
from collections import Counter
from hashlib import sha256
assert __debug__
print(sys.version.split()[0],'numpy',np.__version__,'BLAS',np.__config__.CONFIG['Build Dependencies']['blas']['name'])
shapes=[(49,49,49),(116,116,116),(400,116,244),(512,49,128),(2048,40,64),(2300,116,12)]
H=sha256()
rec=Counter()
def check(A,B,C):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter('always')
        Y=A@B
    rec.update(str(q.message) for q in w)
    assert np.isfinite(Y).all() and np.array_equal(Y,C)
    assert not np.array_equal(Y,np.nextafter(C,np.inf))
    H.update(np.asarray(Y+0.,'<f8',order='C').tobytes())
for m,n,k in shapes:
    rng=np.random.default_rng(13017*m+12*n+k)
    a=rng.integers(-100,101,size=(m,n),dtype=np.int64)
    b=rng.integers(-100,101,size=(n,k),dtype=np.int64)
    assert n*10000<2**53
    c=(a@b).astype(np.float64)/2**21
    x=a.astype(np.float64)/2**10
    y=b.astype(np.float64)/2**11
    check(x,y,c)
    check(y.T,x.T,c.T)
    check(x[::-1],y,c[::-1])
    check(x[:,::-1],y[::-1],c)
    check(np.zeros_like(x),y,np.zeros_like(c))
    print(m,n,k,'all five exact products pass',dict(rec))
print('verified 30 results, rejected 30 altered results',H.hexdigest())
if '--clean' in sys.argv:assert not rec

