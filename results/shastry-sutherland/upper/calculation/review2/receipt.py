"""Cross-check the state identities, geometric counts and analytic branches."""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
from hashlib import sha256
import argparse,json
from itertools import product
import sys
R=Path(__file__).resolve().parents[1]
def digest(path):
    return sha256(path.read_bytes()).hexdigest()
def unique(rows):
    obj=dict(rows)
    assert len(obj)==len(rows)
    return obj
def data(path):
    return json.loads(path.read_text(),object_pairs_hook=unique)
def rows(path):
    lines=path.read_text().splitlines()
    assert lines[-1].startswith('Completed '),path
    return [json.loads(v,object_pairs_hook=unique) for v in lines if v.startswith('{')]
def select(obs,stage):
    return [x for x in obs if x.get('stage')==stage]
def one(obs,stage):
    v,=select(obs,stage)
    return v
SETTINGS={
'j15':('0111010','339/500','1/400','2/125','b153dd7d372a26780d7d03d8328a493a382c1f43078f09a8bb518dab15396b03','j15a'),
'g20':('01110210','3389/5000','1/500','3/250','25834bfce345d71c7a6c66c3a3c1cc96cf4e5531ac3529728ae43051ef89e780','g20b')}
def verify(label,base_only):
    js,g,down,up,state,sample=SETTINGS[label]
    spins=tuple(map(int,js))
    dim=sum(2*j+1 for j in spins)
    counts=[sum(abs(i-j)<=k<=i+j for i,j in product(spins,repeat=2)) for k in range(1+2*max(spins))]
    assert dim==int(label[1:]) and sum((2*k+1)*a for k,a in enumerate(counts))==dim*dim
    mag=Counter(m for j in spins for m in range(-j,j+1))
    zero=sum(m*m for m in mag.values())
    assert zero==sum(counts)
    ordinary=R/'ordinary'/('d'+str(dim))/label
    bill=R/'allow'/('first-'+label)
    manifest=data(ordinary/'manifest.json')
    app=data(R/label/'origins.json')
    assert app['definition']==manifest
    assert app['down']==down and app['up']==up and F(app['b'])==1/(1-F(down))
    for key,d in app['adapted'].items():
        assert digest(R/label/(key+'.py'))==d,key
    for file,key in [('state.json','chart'),('input.npy','input'),('coeff.npz','coeff'),('W.npy','gauge')]:
        assert digest(ordinary/file)==manifest[key+'_sha256'],(file,key)
    assert (ordinary/'input.npy').read_bytes()==(bill/'input.npy').read_bytes()==(R/'dressing'/(sample+'.npy')).read_bytes()
    assert (ordinary/'state.json').read_bytes()==(R/'lead'/('exact-'+label+'.json')).read_bytes()
    exact=data(ordinary/'state.json')
    d=data(bill/'state.json')
    a=data(bill/'allowance.json')
    assert manifest['state_sha256']==state==exact['state_sha256']==d['state_sha256']==a['state_sha256']
    assert manifest['js']==exact['js']==js and exact['bits']==59
    assert manifest['input_sha256']==exact['source_sha256']==d['source_sha256']==a['source_sha256']
    assert manifest['g']==g==exact['g']==d['g']==a['g']
    assert down==d['down']==a['q_down'] and up==d['up']==a['q_up']
    assert exact['s']==d['s'] and len(d['s'])==dim
    assert sum(F(x)**2 for x in d['s'])==1 and all(F(x)>0 for x in d['s'])
    assert exact['a']==d['a']==a['a']=='16777215/16777216'
    assert F(exact['tau'])==1-F(exact['a'])*F(exact['norm'])>0
    assert F(d['onsite_exact'])==F(g)*F(exact['a'])*F(exact['H0'])
    assert F(exact['tree_plus_three_halves'])==F(3,2)+F(exact['tree_dimer'])+F(g)*F(exact['tree_square'])
    def read(name):
        obs=rows(bill/(name+'.log'))
        c=one(obs,'coverage configuration')
        assert (c['state_sha256'],c['source_sha256'],c['coupling'],c['a'])==(state,d['source_sha256'],g,d['a'])
        for k in ['q_up','q_down']:
            if k in c:assert c[k]==a[k]
        base=one(obs,'exact positive local state')
        for k in ['source_sha256','a','onsite_exact']:assert base[k]==d[k]
        return obs
    grams=one(rows(bill/'grams.log'),'exact positive marginal blocks')
    assert grams['source_sha256']==d['source_sha256'] and grams['a']==d['a']
    assert min(grams['relative_gershgorin_lower'])>0
    ref=one(read('local'),'verified local reference and responses')
    l,h=map(F,ref['tree_energy_plus_3_over_2'])
    assert l<=F(exact['tree_plus_three_halves'])<=h
    cycles=select(read('cycles-explicit16')+read('cycles-explicit18'),'certified explicit simple cycles')
    assert [(x['perimeter'],x['count']) for x in cycles]==list(zip(range(4,19,2),[1,2,7,28,124,588,2938,15268]))
    tail=select(read('cycles-tail'),'certified quadratic map and simple tail')
    def complete(t):
        assert [(x['spin'],x['dimension'],x['first_perimeter'],x['finite_limit']) for x in t]==[(k,n,20,54) for k,n in enumerate(counts)]
    complete(tail)
    for k in range(len(tail)):
        try:complete(tail[:k]+tail[k+1:])
        except AssertionError:pass
        else:raise AssertionError('a sector loss passed')
    branches=[]
    for start in range(0,24,6):
        part=read('branch-'+str(start))
        first=one(part,'coverage configuration')
        assert (first['first_index'],first['stop_index'],first['total_classes'])==(start,start+6,24)
        if label=='g20':
            assert first['local_source']==digest(bill/'local.log')
            assert first['charged_source']==digest(R/'methods/highrank/d20/runs/d20/g20/branches.jsonl')
        branches+=select(part,'certified short branch')
    assert [x['index'] for x in branches]==list(range(24))
    assert sorted(Counter(x['kind'] for x in branches).values())==[2,8,14]
    one(read('bridges'),'certified square bridges excluding length one')
    assert F(a['energy_per_cell']['rational'])==-sum(F(v['rational']) for v in a['component_costs'].values())
    print(label,state,g,'spins',counts,'m=0',zero,'zero-weight dimension',4*zero,'full field dimension',4*dim*dim,'square to perimeter 18, tail, 24 short branches and bridges. Rejected',len(tail),'sector deletions.')
    if base_only:return
    pair=data(bill/'rank2/compact6.json')
    assert set(pair['components'])==set('bowtie10 bowtie12 bowtieShort4 bowtieShort6 bowtieShort8 bowtieLong dumbbell thetaGeneric theta4 theta6 theta8'.split())
    assert (pair['state_sha256'],pair['g'],F(pair['b']))==(state,g,F(app['b']))
    for j in ['012','013','023','123']:
        end=(bill/'rank2'/('junction'+j+'.log')).read_text().splitlines()[-1]
        assert end=='Completed junction '+state+' '+g
    print(label,'rank two',len(pair['components']),'charge in millionths per cell',float(10**6*sum(F(x['marked']) for x in pair['components'].values())))
if __name__=='__main__':
    assert __debug__
    p=argparse.ArgumentParser()
    p.add_argument('label',choices=SETTINGS)
    p.add_argument('--base-only',action='store_true')
    args=p.parse_args()
    verify(args.label,args.base_only)
