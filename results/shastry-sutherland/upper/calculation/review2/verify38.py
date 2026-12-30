"""Repeat the geometric and dyadic check for 13 further binary cases."""
from pathlib import Path
from copy import deepcopy
from fractions import Fraction as Q
import sys
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'small/higher/g20'))
import check25 as c
def verify():
    keys=c.census()
    ctx=c.inputs()
    z=c.packet(c.V/'more1.log','c08e4d6b08ff70476c4f5204465fb17bc1d20cdf71e37cb94963705513fa3dbd')
    more=[80,128,129,162,216,292,315,338,358,359,364,369,398]
    assert more==list(map(int,(c.V/'selected60/batch1.ids').read_text().split()))
    previous=c.BINARY
    try:
        c.BINARY=more
        add=c.receipt(z,keys,ctx,False)
        r=deepcopy(z)
        r[5]['dyadic'][2]=float(2).hex()
        assert c.broken(lambda:c.receipt(r,keys,ctx,False))=='raw payload'
    finally:c.BINARY=previous
    p=c.C/'g38.json'
    f=c.read(p.read_text())
    original=c.read((c.C/'g25.json').read_text())
    assert len(f)==38 and len(original)==25 and not set(original)&set(add)
    assert all(f[k]==v for k,v in original.items())
    c.verify(add,{k:f[k] for k in add})
    print('PASS 13 further charges added to the 25 prior entries',c.sha(p))
    v=c.read((c.C/'direct42.json').read_text())
    assert {int(k) for k in set(v)-set(f)}=={51,59,73,304} and len(v)==42
    assert all(v[k]==f[k] for k in f)
    assert c.sha(c.C/'direct42.json')==c.sha(root/'methods/highrank/d20/direct42.json')
    sys.path.insert(0,str(root/'methods/highrank/d20'))
    import joint_check as jc
    fixed=jc.inputs()
    js=jc.rows(jc.WD/'joint-signed.jsonl')
    gs=jc.rows(jc.WD/'joint.jsonl')
    assert len(js)==len(gs)==4
    assert {str(j['case']) for j in js}==set(v)-set(f)
    for j,r in zip(js,gs):
        assert v[str(j['case'])]==list(map(str,jc.inspect(j,r,fixed)))
    print('PASS disjoint merge with four unsigned junction charges',c.sha(c.C/'direct42.json'))
    f['80'][1]=str(add['80'][1]-Q(1,10**15))
    assert c.broken(lambda:c.verify(add,{k:f[k] for k in add}))=="('price', '80')"
    print('PASS rejected underpricing and altered scalar')
if __name__=='__main__':
    assert __debug__
    verify()

