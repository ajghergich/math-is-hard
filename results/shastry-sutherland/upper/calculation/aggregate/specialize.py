"""Prepare a separate cost ledger for a different state. Preserve all sources."""
import argparse
import hashlib
import json
import re
from pathlib import Path
from fractions import Fraction as Q
A=Path(__file__).resolve().parent
R=A.parent
files='subtotal census shortside band rowprice wide corrections close2 sharpen'.split()
def digest(x):return hashlib.sha256(x).hexdigest()
def sub(x):return f'Q({x.numerator},{x.denominator})'
def specialize(o):
    label=o.label
    ident=o.name or label
    assert __debug__ and re.fullmatch('[a-z0-9][a-z0-9_-]*',ident)
    assert re.fullmatch('[a-z0-9][a-z0-9_-]*',label)
    case=R/ident
    assert case!=A
    d='portable' if o.d==12 else 'd14'
    folder=R/'ordinary'/d/label
    m=json.loads((folder/'manifest.json').read_bytes())
    for name,k in [('input.npy','input'),('coeff.npz','coeff'),('state.json','chart')]:
        assert digest((folder/name).read_bytes())==m[k+'_sha256']
    js={12:'011100',14:'011101'}[o.d]
    assert m['js']==js
    base=o.base or 'first-'+label
    assert re.fullmatch('[a-z0-9][a-z0-9_-]*',base)
    p,beta,g=o.up,1/(1-o.down),Q(m['g'])
    assert 0<o.down<p<Q(1,20) and Q(65,100)<g<Q(7,10)
    a=(R/'allow'/base)
    if (a/'allowance.json').exists():
        raw=json.loads((a/'allowance.json').read_bytes())
        assert Q(raw['g'])==g and Q(raw['q_up'])==p and Q(raw['q_down'])==o.down
        assert raw['state_sha256']==m['state_sha256'] and raw['source_sha256']==m['input_sha256']
    k0='991eca0684aed0988361145425dbf69f6a9afae6f5f729f17a77a6bfc1bd35c4'
    y0='a9dff0c7210e1b044686d2364b6091904f40e0198b8db43d7cc9b2d0f2458f5e'
    patches=[
        (k0,m['state_sha256'],1),(y0,m['input_sha256'],1),
        ("L/'k12.npy'","R/'ordinary'/%r/%r/'input.npy'"%(d,label),2),
        ("R/'ordinary'/'coeff.npz'","R/'ordinary'/%r/%r/'coeff.npz'"%(d,label),2),
        ("'first-k12'",repr(base),4),
        ('Q(625,624)',sub(beta),3),
        ('b=625/624','b='+str(beta),1),
        ('Q(13563,20000)',sub(g),2),
        ('Q(33,5000)',sub(p),2),
        ('Q(1,625)',sub(o.down),1)]
    src={name:(A/(name+'.py')).read_text() for name in files}
    raw={k:digest(v.encode()) for k,v in src.items()}
    for x,y,n in patches:
        count=sum(v.count(x) for v in src.values())
        assert count==n,(x,count,n)
        for k in files:src[k]=src[k].replace(x,y)
    summary=dict(label=label,definition=m,folder=base,down=str(o.down),up=str(p),b=str(beta),patches=patches,originals=raw,adapted={k:digest(v.encode()) for k,v in src.items()})
    for n,s in src.items():compile(s,n+'.py','exec')
    if o.check:
        # Compare the fixed geometry and the two adverse deletion parameters.
        assert src['census'].count('BETA='+sub(beta))==1
        assert src['shortside'].count("'b="+str(beta)+"'")==1
        assert src['wide'].count('step,b='+sub(beta))==1
        assert src['sharpen'].count('p0='+sub(p)+';m0='+sub(o.down))==1
        assert src['subtotal'].count('g='+sub(g))==1
    case.mkdir(exist_ok=True)
    for n,s in [*[(k+'.py',v) for k,v in src.items()],('origins.json',json.dumps(summary,indent=2)+'\n')]:
        f=case/n
        if not f.exists():f.write_text(s)
        assert f.read_text()==s
    print('compiled and checked',len(src),'files,',len(patches),'substitutions',case)
    print('state',m['state_sha256'],'g',g,'beta',beta,'positive',p,'source',digest((case/'origins.json').read_bytes()))
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('label')
    a.add_argument('--d',choices=[12,14],default=12,type=int)
    a.add_argument('--name')
    a.add_argument('--base')
    a.add_argument('--up',type=Q,required=True)
    a.add_argument('--down',type=Q,required=True)
    a.add_argument('--check',action='store_true')
    specialize(a.parse_args())
