"""Check the identities, coverage and rational arithmetic in K12 direct logs.

This reader trusts the conditional enclosures in the named worker. It verifies
the arithmetic after those enclosures. It does not run any contractions.
"""
import argparse
from collections import Counter
from copy import deepcopy
from fractions import Fraction as F
import hashlib
import json
import math
from pathlib import Path
import sys

import adapt
import graph

HERE=Path(__file__).resolve().parent
A=HERE.parent/'allow/first-k12'
SOURCE='a9dff0c7210e1b044686d2364b6091904f40e0198b8db43d7cc9b2d0f2458f5e'
STATE='991eca0684aed0988361145425dbf69f6a9afae6f5f729f17a77a6bfc1bd35c4'
G='13563/20000'
B=F(625,624)
C=F(5000,5033)
BASES=['positive_rooted','negative_rooted','energy_per_cell']
if not __debug__:raise RuntimeError("enable assertions")

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def room():
    base=A/'allowance.json'
    higher=A/'rank2/higher.json'
    assert sha(base)=='8bd3ab07237edd1c6bf4cbb7a576d26a40e2781eb04246300d3ec3ef25ef1b74'
    assert sha(higher)=='59b387558ce27e63bdec842206e96c9e597b9a964ab51f2e3cf363dd5001a4ef'
    local=A/'local.log'
    assert sha(local)=='a2085dd8b470d3e084289d1ab58a11b27b9fe8674ff4f232c4b18cea9dfdc791'
    assert sha(A/'branch-0.log')=='5755887aaf98292ee57eb4a4412ccbbe0463e30f5b18886b3d725b19f5786b77'
    local_rows=[json.loads(t) for t in local.read_text().splitlines() if t.startswith('{')]
    config,=[r for r in local_rows if r['stage']=='coverage configuration']
    assert config['state_sha256']==STATE and config['coupling']==G
    bound,=[r for r in local_rows if r['stage']=='boundary operator bounds']
    vals=bound['artificial_bounds_W_S_E_N']
    assert len(vals)==4 and all(0<=F(x)<F(71,10) for x in vals)
    a,h=map(lambda p:json.loads(p.read_text()),(base,higher))
    assert a['source_sha256']==SOURCE and a['state_sha256']==h['state_sha256']==STATE
    assert a['g']==h['g']==G and a['a']=='16777215/16777216'
    assert F(h['b'])==B and F(a['q_down'])==1-1/B and F(a['q_up'])==1/C-1
    assert set(h['components'])=={'bowtie10','bowtie12','bowtieShort4','bowtieShort6',
        'bowtieShort8','bowtieLong','dumbbell','thetaGeneric','theta4','theta6','theta8'}
    fixed=[]
    for field in ['ordinary','marked']:
        vals=[F(v[field]) for v in h['components'].values()]
        assert min(vals)>=0
        fixed.append(sum(vals))
    assert fixed==[F(h['ordinary_both']),F(h['marked'])]
    before=[F(a[k]['rational'])-fixed[int(k=='energy_per_cell')] for k in BASES]
    assert before==[F(h['remaining'][k]) for k in BASES]
    return before

def fee(n,box):
    lo,hi,dl,dh=box
    assert 8<=n<=11 and lo<=hi and dl<=dh
    root=F(n)*B**(n-1)
    gross=max(-dl,dh)*B**n
    return [root*max(hi,0),root*max(-lo,0),dh*(C if dh<0 else B)**n,
            gross,(dh-dl)*B**n/2]

def get_interval(data):
    assert type(data)==list and len(data)==4
    floats=[float.fromhex(x) for x in data]
    assert all(math.isfinite(x) for x in floats)
    assert [x.hex() for x in floats]==data
    x,r,d,h=map(F,floats)
    assert r>=0 and h>=0
    return (x-r,x+r,d-h,d+h)

def combine(a,b):
    x=tuple((min if j%2 else max)(u,v) for j,(u,v) in enumerate(zip(a,b)))
    assert x[0]<=x[1] and x[2]<=x[3], 'disjoint duplicate certificates'
    return x

def check_micro(row,actual):
    assert len(row['micro'])==5 and all(f==float(t*10**6) for f,t in zip(row['micro'],actual)), 'bad micro conversion'

def parse(path):
    lines=path.read_text().splitlines()
    codes=[x.strip() for x in lines if x.startswith('exit ')]
    assert codes==['exit 0'], 'missing successful worker exit'
    assert not any('Traceback' in x for x in lines)
    return [json.loads(x) for x in lines if x.startswith('{"event":')]

def read(rows,keys):
    req,=[r for r in rows if r['event']=='request']
    state,=[r for r in rows if r['event']=='state']
    res,=[r for r in rows if r['event']=='result']
    assert res is rows[-1] and req['keys']==graph.KEYID
    assert req['ranks'] is None or (len(req['ranks'])==3 and all(type(x)==int and 1<=x<=18 for x in req['ranks']))
    assert req['hashes']=={k:sha(HERE/k) for k in ('adapt.py','run.py','graph.py')}
    assert req['kernel']==hashlib.sha256(adapt.source().encode()).hexdigest()
    assert state['source']==SOURCE and state['state']==STATE and state['spin']=='011100', 'wrong candidate'
    assert state['g']==G and F(state['b'])==B and F(state['inverse_upper'])==C
    for proof in rows:
        if proof['event']=='independent census':
            assert proof['count']==513 and proof['digest']==graph.KEYID
    controls=[r for r in rows if r['event']=='control']
    if controls:
        assert Counter(r['name'] for r in controls)=={'square and changed energy sign':1,
                 'theta':2,'bowtie':2}
        assert sorted(r['index'] for r in controls if 'index' in r)==[0,1,2,3]
        assert [r['count'] for r in rows if r['event']=='controls passed']==[5]
    wanted=int(req['requested'],16)
    assert 0<wanted<=graph.ALL and wanted.bit_count()==req['count']
    seen=used=0
    fees=[F(0)]*5
    found={}
    for row in rows:
        if row['event'] not in ('graph','no plan'):continue
        i=row['i']
        assert type(i)==int and 0<=i<513 and not (seen>>i&1), 'bad or repeated index'
        key=keys[i]
        n=len(graph.vertices(key))
        assert row['n']==n and row['k']==len(key)+1-n and row['key']==graph.digest(key), 'graph mismatch'
        seen|=1<<i
        if row['event']=='no plan':continue
        assert row['method'] in ('binary','grid')
        box=get_interval(row['dyadic'])
        values=fee(n,box)
        check_micro(row,values)
        fees=[x+y for x,y in zip(fees,values)]
        found[i]=(box,row['method'])
        used|=1<<i
    assert seen==wanted, 'missing diagram'
    assert len(found)==res['count'] and used==int(res['mask'],16)
    assert int(res['missing'],16)==(wanted^used)
    assert fees==list(map(F,res['costs'])), 'bad rational total'
    check_micro(res,fees)
    return found

def tests(rows,keys):
    good=read(rows,keys)
    assert good
    for reason in ('missing diagram','bad or repeated index','wrong candidate','graph mismatch',
                   'bad micro conversion','bad rational total'):
        bad=deepcopy(rows)
        i=next(k for k,x in enumerate(bad) if x['event']=='graph')
        if reason=='missing diagram':bad.pop(i)
        if reason=='bad or repeated index':bad.insert(i,bad[i])
        if reason=='wrong candidate':next(r for r in bad if r['event']=='state')['state']='0'*64
        if reason=='graph mismatch':bad[i]['key']='0'*64
        if reason=='bad micro conversion':bad[i]['dyadic'][2]=(-float.fromhex(bad[i]['dyadic'][2])+1e-11).hex()
        if reason=='bad rational total':bad[-1]['costs'][0]=str(F(bad[-1]['costs'][0])+F(1,10**13))
        try:read(bad,keys)
        except AssertionError as e:assert str(e)==reason,(str(e),reason)
        else:raise AssertionError('accepted '+reason)
    print('PASS missing, duplicate, state, graph, signed center, and wrong total')

def micro(v,up=True):
    # Report 1e-9 millionths, in the conservative direction.
    scale=10**15
    z=-((-v*scale)//1) if up else (v*scale)//1
    return ('-' if z<0 else '')+str(abs(z)//10**9)+'.'+str(abs(z)%10**9).zfill(9)

def summarize(keys,found,partial,top):
    mask=sum(1<<i for i in found)
    assert found and (partial or mask==graph.ALL), 'incomplete coverage, require --partial'
    fees={i:fee(len(graph.vertices(keys[i])),b) for i,(b,method) in found.items()}
    before=room()
    print('state',STATE,'g',G,'b',B,'upper cap',1/C,'key digest',graph.KEYID)
    print('verified',len(found),'of 513','methods',Counter(method for b,method in found.values()))
    print('accepted mask',hex(mask))
    print('unpaid mask',hex(graph.ALL^mask))
    print('unpaid ids',','.join(str(i) for i in range(513) if not (mask>>i&1)) if (graph.ALL^mask).bit_count()<=120 else 'see mask')
    print('millionths per four-spin cell, columns positive rooted, negative rooted, signed upper, absolute, marked radius')
    for group,indices in [('binary',[i for i,(_,t) in found.items() if t=='binary']),
                          ('grid',[i for i,(_,t) in found.items() if t=='grid']),
                          ('legacy 104',[i for i in found if graph.MASK104>>i&1]),
                          ('legacy 409',[i for i in found if not graph.MASK104>>i&1]),
                          ('direct total',list(found))]:
        total=[sum((fees[i][j] for i in indices),F(0)) for j in range(5)]
        print(group,len(indices),*map(micro,total))
    print('allowance after rank two',*[micro(x,False) for x in before])
    print('after measured direct terms',*[micro(x-y,False) for x,y in zip(before,total)])
    print('before uncovered graphs, larger ranks and sizes, and boundary')
    side=sum((len(graph.vertices(keys[i]))+4)*2*f[3] for i,f in fees.items())
    print('direct marked boundary overcharge per side in millionths',micro(side))
    if top:
        for i in sorted(found,key=lambda i:-fees[i][4])[:top]:
            print('largest radius',i,found[i][1],*map(micro,fees[i]))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('logs',type=Path,nargs='+')
    p.add_argument('--partial',action='store_true')
    p.add_argument('--intersect',action='store_true')
    p.add_argument('--check',action='store_true')
    p.add_argument('--top',type=int,default=4)
    args=p.parse_args()
    keys=graph.keys()
    found={}
    for file in args.logs:
        rows=parse(file)
        if args.check and not found:tests(rows,keys)
        new=read(rows,keys)
        for i,(box,mode) in new.items():
            if i in found:
                assert args.intersect and mode==found[i][1], 'duplicate between jobs'
                box=combine(found[i][0],box)
            found[i]=box,mode
        print('accepted log',file.name,sha(file),len(new))
    summarize(keys,found,args.partial,args.top)

if __name__=='__main__':main()
