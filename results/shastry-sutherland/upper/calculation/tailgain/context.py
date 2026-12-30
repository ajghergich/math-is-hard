"""Pin the G20 state, specialized sources, path primitives and reference prices."""
import hashlib, json, sys, resource
from fractions import Fraction as F
from pathlib import Path
assert __debug__
T=Path(__file__).resolve().parent
root=T.parent
lead=root/'lead'
sys.path.insert(0,str(lead))
from g20more import mods,install,R,A
mods[R/'theta_generic.py'].append(('np.repeat(za[:1],9,axis=0)','np.repeat(za[:1],len(ii),axis=0)'))
install(mods)
import supplement as supp
from check import load,digest,report,dump
import numpy as np
d=A/'first-g20'
dest=d/'rank2'
assert digest(dest/'compact6.json')=='5b97053698777cc3495e56bc0fd40d8039f336aac2abdc04f6c2d94c39f18969'
ref=json.loads((dest/'compact6.json').read_text())
assert digest(lead/'g20-partial.json')=='a7861f5910f72e058eefefee91c550eb393beeeedcb413d1ef91b3575aec09a5'
for name, h in json.loads((lead/'g20-partial.json').read_text()).items():
    assert digest(dest/name)==h
assert digest(d/'state.json')=='aa48b84958cea57276b31443d10aa819694889582d3aeef69527a74961cab790'
state=json.loads((d/'state.json').read_text())
g=F(3389,5000)
b=F(500,499)
assert state['state_sha256']==ref['state_sha256']=='25834bfce345d71c7a6c66c3a3c1cc96cf4e5531ac3529728ae43051ef89e780'
assert F(state['g'])==F(ref['g'])==g and 1/(1-F(state['down']))==F(ref['b'])==b
src=d/'input.npy'
assert digest(src)==state['source_sha256']=='e557128a2d258e5954b8eb6843a72dd862df1aa20f910a7ee04f8cc019212fbc'
ex=load(g)[0]
ex.LP3_HASH,ex.LP3_STATE=digest(src),d/'state.json'
sys.path.insert(0,str(R))
import common as c, certify_paths as cp, certify_sparse as cs
c.SOURCE,c.DIGEST,c.STATE,c.A=src,ex.LP3_HASH,state['state_sha256'],b
from ball import Ball,positive_add as pa,positive_mul as pm,upper_sum
def memory(stage):
    report(stage)
    assert resource.getrusage(resource.RUSAGE_SELF).ru_maxrss<1_790_000_000

def tables():
    assert digest(T/'blocks.npz')==(T/'blocks.sha256').read_text().strip()
    with np.load(T/'blocks.npz',allow_pickle=False) as data:
        assert str(data['state'])==c.STATE
        a={k:data[k] for k in data.files}
    table=tuple(a[k] for k in ('u','d','cross'))
    c.LAMBDA,c.COEFF,c.MARK,c.CROSS=supp.row_caps(cp,table,b)
    c.read_paths=lambda:table
    return a
