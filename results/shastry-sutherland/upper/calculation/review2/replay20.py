"""Prepare a separate G20 run and compare the final ordinary arrays."""
from pathlib import Path
import hashlib,json,argparse
import numpy as np
import re
D=Path(__file__).resolve().parents[1]/'ordinary/d20'
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
src=D/'g20'
def setup(tag):
    dest=D/tag
    dest.mkdir()
    for name in ('manifest.json','W.npy','state.json','coeff.npz','input.npy'):
        p=dest/name
        with p.open('xb') as f:f.write((src/name).read_bytes())
        assert digest(p)==digest(src/name)
        print(name,digest(p))
def compare(tag,ends):
    dest=D/tag
    fixed=json.loads((dest/'manifest.json').read_bytes())
    assert fixed==json.loads((src/'manifest.json').read_bytes())
    for name in ('W.npy','state.json','coeff.npz','input.npy'):
        assert digest(src/name)==digest(dest/name)
    for f in ends or ['low-0','low-1',*[q+'-'+str(t) for q in ('plus','minus','side0','side1') for t in [0,1]],'caps44']:
        assert re.fullmatch(r'caps44|(?:low|plus|minus|side0|side1)-[01]',f)
        name=f+'.npz'
        exact=0
        with np.load(src/name,allow_pickle=False) as a,np.load(dest/name,allow_pickle=False) as b:
            assert set(a.files)==set(b.files)
            for k in a.files:
                x,y=a[k],b[k]
                assert x.shape==y.shape and x.dtype==y.dtype
                if x.tobytes()==y.tobytes():exact+=1
                elif x.dtype.kind in ('f','i','u'):
                    assert np.isfinite(x).all() and np.isfinite(y).all()
                    d=x.astype(np.longdouble)-y
                    print('differ',f,k,'count',np.count_nonzero(d),'worst',np.max(abs(d)))
                else:
                    print('different metadata',f,k)
            print(name,'same bytes for',exact,'of',len(a.files),'arrays',digest(dest/name))
            if f=='caps44':
                assert exact==len(a.files)
                print('PASS identical final ordinary table')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('action',choices=('setup','compare'))
    p.add_argument('label')
    p.add_argument('pieces',nargs='*')
    a=p.parse_args()
    assert __debug__ and re.fullmatch(r'proofcopy[A-Za-z0-9]+',a.label)
    if a.action=='setup':setup(a.label)
    else:compare(a.label,a.pieces)
