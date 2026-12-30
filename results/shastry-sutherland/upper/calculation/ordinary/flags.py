"""Test reported floating-point flags on exactly representable products."""
import numpy as np
import warnings
from collections import Counter
print('numpy',np.__version__)
for n in (27,54,144,512):
    I=np.eye(n,dtype=np.float64)
    J=np.ones((n,n),dtype=np.float64)
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter('always')
        for a,b,x in [(I,I,I),(J,J,n*J),(I,J,J),(I[::-1],I,I[::-1])]:
            y=a@b
            assert np.isfinite(y).all() and np.array_equal(y,x)
    print(n,'exact products passed',dict(Counter(str(r.message) for r in rec)))
