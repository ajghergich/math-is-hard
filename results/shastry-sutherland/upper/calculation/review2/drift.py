"""Compare the 218 delivered caps. Unused slots must have the same sentinels."""
import numpy as np
from fractions import Fraction as Q
from math import ceil
from replay20 import D,digest
def prices(p):
    with np.load(p,allow_pickle=False) as t:
        keys=set(t.files)
        assert len(keys)==len(t.files)
        table={}
        for k in ('one','horizontal','vertical'):
            keys.remove(k)
            keys.remove(k+'_i')
            x,y=t[k],t[k+'_i']
            assert x.dtype==np.float64 and y.dtype==np.int64
            assert x.shape==y.shape==((2,16) if k=='one' else (2,16,16))
            for i in np.ndindex(x.shape):
                if np.isnan(x[i]):
                    assert y[i]==0
                    continue
                a=Q(float(x[i]))
                assert 0<a<1 and ceil(a*2**60)==int(y[i])
                table[k,i]=a,int(y[i])
        assert len(table)==218
        tags={k:(str(t[k].dtype),t[k].shape,t[k].tobytes()) for k in keys}
        return table,tags
def main():
    f,g=[D/q/'caps44.npz' for q in ('g20','proofcopy3')]
    a,at=prices(f)
    b,bt=prices(g)
    assert a.keys()==b.keys() and at==bt
    for k in ('one','horizontal','vertical','all'):
        t=[(x,b[j][0],r,b[j][1]) for j,(x,r) in a.items() if j[0]==k or k=='all']
        print(k,len(t),'changed',sum(x!=y for x,y,_,_ in t),'new higher',sum(x<y for x,y,_,_ in t),
              'max abs',float(max(abs(x-y) for x,y,_,_ in t)),'max relative',float(max(abs(y/x-1) for x,y,_,_ in t)),
              'units 2^-60',max(abs(u-v) for _,_,u,v in t))
    print('tables',digest(f),digest(g))
    assert max(abs(y/x-1) for x,y,_,_ in t)<Q(1,10**11)
    print('PASS relative agreement, unused entries, labels, integer prices and metadata. Different tables. Use original G20.')
if __name__=='__main__':
    assert __debug__
    main()

