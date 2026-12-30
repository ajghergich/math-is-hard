"""Test the fused reader on an in-memory format fixture only."""
from copy import deepcopy
from unittest.mock import patch
import combine,readfused,readall
from pay20 import pay,sha
from pathlib import Path
def controls():
    p=Path(__file__).parent/'a-fast.log'
    assert sha(p)=='414e8377179b02943ca5b1a9114c84573d2661121851cdfbd760916bc306c4f8'
    ctx=readfused.context('a12',True,None)
    rows=pay.observed(p)
    verify,test=readall.reader()
    try:verify(rows,ctx)
    except AssertionError as e:assert str(e)=='metadata'
    else:raise AssertionError('earlier worker accepted')
    fake=deepcopy(rows)
    fake[0]['meta']=ctx[0]
    test(fake,ctx)
    def get(path):
        assert path==p
        return fake
    with patch.object(pay,'observed',get):
        _,out=combine.env['accepted']('a12',[p])
        assert set(out)=={39,40}
    print('PASS in-memory fixture only. Reject earlier worker, bad metadata, geometry, counts and prices.')
if __name__=='__main__':controls()
