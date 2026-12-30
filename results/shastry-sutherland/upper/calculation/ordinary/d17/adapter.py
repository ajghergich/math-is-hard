"""Expose a frozen 0111020 candidate to the companion marked calculator."""
from pathlib import Path
from fractions import Fraction
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import freeze17 as freeze

class Bound:
    def __init__(self,label):
        self.HERE=self.A=freeze.folder(label)
        self._Z,self._s,self._W,m=freeze.load(self.A)
        self.SOURCE=m['input_sha256']
        self.STATE=m['state_sha256']
        self.G=Fraction(m['g'])
        self._digest=freeze.g.sha(self.A/'manifest.json')
    def _check(self):
        assert freeze.g.sha(self.A/'manifest.json')==self._digest
        assert freeze.read(self.A/'manifest.json')==freeze.manifest(self.A)
    def state(self):
        self._check()
        return self._Z.copy(),self._s.copy()
    def load(self):
        self._check()
        return self._W.copy()
    def __getattr__(self,name):
        if name in ('basis','ALPHA','JS','MASKS','WEIGHT','M','D','q','B','ORD','legs',
                    'note','norm','sha','space','openket','move','checked','trans','R'):
            return getattr(freeze.g,name)
        raise AttributeError(name)
def bind(label):return Bound(label)
if __name__=='__main__':
    v=bind(sys.argv[1])
    Z,s=v.state()
    assert Z.shape==(16,17,17,17,17) and len(s)==17 and v.load().shape==(4,289,289)
    assert len(v.basis())==25 and len(v.MASKS)==11 and len(v.M)==289 and len(v.WEIGHT)==17
    print('PASS portable marked adapter',v.SOURCE,v.STATE,v.G,v.ALPHA,v.JS)
