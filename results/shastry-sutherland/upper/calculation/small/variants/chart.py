"""Read a frozen 011100 chart and specialize the direct K12 kernel."""
import hashlib
import json
from fractions import Fraction as F
from pathlib import Path
import re
import sys

if not __debug__:raise RuntimeError('enable assertions')
HERE=Path(__file__).resolve().parent
SMALL=HERE.parent
R=SMALL.parent
sys.path.insert(0,str(SMALL))
import graph,adapt

ALPHA=F(16777215,16777216)
JS=(0,1,1,1,0,0)
MANIFESTS={
    'a12':'ef9f5efd6fec1add3718cd3b66ada55fafff7d2828259e944315aa739206c94e',
    'control':'f2467624e398d7cd057d4efac06f21547c1ede5ca04210ae1be3afdc360b146b'}
PARENT={
    'adapt.py':'649d8f113002dda0cbe63bc7c87fa45dc19e11974bf5f004f8dc0b2d4b00ed37',
    'graph.py':'496309430116f36c46911b0b4e152f9f9acbfe6e8c956492888399fcc1e5b1be'}
PAY='4f9bb87d7e48dbf59e0a44eb4ef341deb8b4c77edd952a8a9e8fe026e045a0ce'

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def unique(items):
    out=dict(items)
    assert len(out)==len(items),'duplicate key'
    return out

def read(path):
    return json.loads(path.read_text(),object_pairs_hook=unique)

def label_args(p):
    p.add_argument('label',help='portable chart label')
    p.add_argument('--manifest',help='SHA-256 for a newly frozen portable manifest')

def bind(label,pin=None):
    assert re.fullmatch('[A-Za-z0-9][A-Za-z0-9_-]*',label)
    expected=MANIFESTS.get(label,pin)
    if pin:assert pin==expected
    assert expected and re.fullmatch('[0-9a-f]{64}',expected),'specify --manifest SHA256'
    assert all(sha(SMALL/f)==d for f,d in PARENT.items())
    path=R/'ordinary/portable'/label
    assert sha(path/'manifest.json')==expected,'manifest mismatch'
    m=read(path/'manifest.json')
    ch=read(path/'state.json')
    assert m['js']==ch.get('js','011100')=='011100' and ch.get('bits',59)==59
    assert len(ch['s'])==12 and min(map(F,ch['s']))>F(7,1000)
    assert F(ch['a'])==ALPHA and m['g']==str(F(ch['g'])) and 0<F(m['g'])<1
    assert sha(path/'input.npy')==ch['source_sha256']==m['input_sha256']
    assert ch['state_sha256']==m['state_sha256'] and sha(path/'state.json')==m['chart_sha256']
    assert sha(path/'W.npy')==m['gauge_sha256'] and sha(path/'coeff.npz')==m['coeff_sha256']
    if label=='a12':
        assert sha(R/'dressing/active12-047.npy')==m['input_sha256']
        assert sha(R/'dressing/active12-047-W.npy')=='e3dd657d448ae6f04d3222a0e7ada7f6e6cfd6eb3277c1de28a5aec8e621f65d'
        assert m['state_sha256']=='c640cc314430d061fdb89d775e2c450f80f5a904d556425ab672f15ef5c1fd91' and m['g']=='339/500'
    return path,ch,m

def code(m):
    source=adapt.source()
    assert hashlib.sha256(source.encode()).hexdigest()=='738bc02b71e670f51fd88143424e21730845b74d590b70a4d26815d5abb250a0'
    g=F(m['g'])
    source=adapt.fix(source,'g=Q(13563,20000)',f'g=Q({g.numerator},{g.denominator})')
    compile(source,'<direct-variant>','exec')
    return source

def meta(label,pin=None):
    root,_,m=bind(label,pin)
    return dict(label=label,manifest=sha(root/'manifest.json'),frozen=m,
                worker=sha(HERE/'worker.py'),chart=sha(HERE/'chart.py'),keys=graph.KEYID,
                kernel=hashlib.sha256(code(m).encode()).hexdigest())

def fixtures():
    sq=graph.rectangle(2,2)
    def bow(j):
        p=sq+tuple((x+1,y+j,k) for x,y,k in sq)
        return tuple(sorted((x,y-min(0,j),k) for x,y,k in p))
    return [('square',sq),('theta0',graph.rectangle(2,3)),('theta1',graph.rectangle(3,2)),
            ('bowtie0',bow(1)),('bowtie1',bow(-1))]

def fixed_ids():
    p=SMALL/'pay120.json'
    assert sha(p)==PAY
    ids=sorted(map(int,read(p)))
    assert len(set(ids))==len(ids)==125 and ids[0]>=0 and ids[-1]<513
    return ids
