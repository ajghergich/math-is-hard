"""Verify chart-specific direct intervals and assign exact deletion prices."""
import argparse
from copy import deepcopy
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
import re

from chart import ALPHA,HERE,R,SMALL,bind,fixtures,graph,label_args,meta,read,sha,unique

def dyadic(token):
    if token in ('0x0.0p+0','-0x0.0p+0'):return F(0)
    m=re.fullmatch(r'(-?)0x([01])\.([0-9a-f]{13})p([+-][0-9]+)',token)
    assert m and -1022<=int(m[4])<=1023 and (m[2]=='1' or int(m[4])==-1022),'hex format'
    return F(-1 if m[1] else 1)*int(m[2]+m[3],16)*F(2)**(int(m[4])-52)

def box(row,key,expected):
    n=len(graph.vertices(key))
    assert row['key']==graph.digest(key) and row['n']==n and row['k']==len(key)-n+1,'geometry'
    assert row['method']==expected,'method'
    x,r,d,h=map(dyadic,row['dyadic'])
    assert r>=0 and h>=0,'negative radius'
    return x-r,x+r,d-h,d+h

def combine(x,y):
    result=tuple((max if j%2==0 else min)(a,b) for j,(a,b) in enumerate(zip(x,y,strict=True)))
    assert result[0]<=result[1] and result[2]<=result[3],'disjoint intervals'
    return result

def read_allow(folder,m,ch):
    assert sha(folder/'input.npy')==m['input_sha256']
    manifest=read(folder/'state.json')
    for k in ('a','s','g','source_sha256','state_sha256'):assert ch[k]==manifest[k],k
    assert F(manifest['a'])==ALPHA
    if 'H0' in ch:assert F(manifest['onsite_exact'])==F(ch['H0'])*ALPHA*F(ch['g'])
    down,up=F(manifest['down']),F(manifest['up'])
    assert 0<=down<1 and up>=0
    def reference(name):
        lines=(folder/(name+'.log')).read_text().splitlines()
        assert lines[-1].startswith('Completed '+name+' '),'unfinished '+name
        records=[json.loads(t,object_pairs_hook=unique) for t in lines if t.startswith('{')]
        cfg,=[e for e in records if e['stage']=='coverage configuration']
        assert cfg['source_sha256']==m['input_sha256'] and cfg['state_sha256']==m['state_sha256']
        assert cfg['coupling']==m['g'] and F(cfg['a'])==ALPHA
        if name=='branch-0':
            assert F(cfg['q_down'])==down and F(cfg['q_up'])==up
        return records
    loc=reference('local')
    fields,=[e['artificial_bounds_W_S_E_N'] for e in loc if e['stage']=='boundary operator bounds']
    assert len(fields)==4 and all(0<=F(z)<F(71,10) for z in fields)
    square,=[e for e in loc if e['stage']=='validated projected square']
    targets=[tuple(map(F,square['ordinary']+square['derivative']))]
    branch=reference('branch-0')
    for i in range(4):
        rec,=[e for e in branch if e['stage']=='certified short branch' and e['index']==i]
        assert rec['kind']==('theta' if i<2 else 'bowtie')
        targets.append(tuple(map(F,rec['w']+rec['d'])))
    return targets,1/(1-down),up

def parse(path):
    lines=path.read_text().splitlines()
    assert [s for s in lines if s.startswith('exit ')]==['exit 0'],'missing successful exit'
    assert not any('Traceback' in s for s in lines)
    return [json.loads(s,object_pairs_hook=unique) for s in lines if s.startswith('{"event":')]

def check(rows,expected,ch,keys,kinds,targets):
    req,state,*items,tail=rows
    assert req['event']=='request' and req['meta']==expected,'metadata'
    m=expected['frozen']
    assert state['event']=='state' and state['g']==m['g'] and state['spin']=='011100'
    assert state['state']==m['state_sha256'] and state['source']==m['input_sha256'],'state'
    assert 0<F(state['repair'])<F(1,10**7)
    if 'tau' in ch:assert state['repair']==ch['tau']
    if 'tree_plus_three_halves' in ch:assert F(state['tree'])+F(3,2)==F(ch['tree_plus_three_halves'])
    ranks=req['ranks']
    assert ranks is None or (len(ranks)==3 and all(type(i)==int and 1<=i<=18 for i in ranks))
    ids=req['ids']
    assert ids and all(type(i)==int and 0<=i<513 for i in ids) and ids==sorted(set(ids)),'IDs'
    assert tail['event']=='result' and len(items)==len(ids)+5,'count'
    for row,(name,key),ref in zip(items[:5],fixtures(),targets,strict=True):
        assert row['event']=='fixture' and row['name']==name
        vals=box(row,key,'binary')
        combine(vals,ref)
        if name=='square':
            assert max(-vals[3],ref[2])>min(-vals[2],ref[3]),'reversed square not detected'
    found={}
    records=[]
    for row,i in zip(items[5:],ids,strict=True):
        assert row['event']=='graph' and type(row['i'])==int and row['i']==i,'ID order'
        found[i]=box(row,keys[i],kinds[i])
        records.append([i,row['n'],row['k'],row['key'],row['method'],row['dyadic']])
    assert tail['count']==len(ids) and tail['mask']==hex(sum(1<<i for i in ids)),'mask'
    assert tail['digest']==graph.digest(records),'raw rows'
    return found

def fee(n,z,b,up,signed=False):
    lo,hi,dl,dh=z
    assert 8<=n<=11 and lo<=hi and dl<=dh and b>=1 and up>=0
    root=n*b**(n-1)
    if signed:
        return (max(hi,0)*root,max(-lo,0)*root,max(b**n*dh,dh/(1+up)**n))
    cap=max(abs(lo),abs(hi))*root
    return (cap,cap,max(abs(dl),abs(dh))*b**n)

def finite(label,m,path,keys,b,table):
    data=read(path)
    assert data['keys_digest']==graph.KEYID and data['g']==m['g'] and F(data['b'])==b
    assert data['source_sha']=='8bc7f1c80bfcecf55df01d912b3cf7b36926af406b7e67de7a11ea925d8dcfd8'
    assert data['data_sha']==sha(table)
    detail=read(table.with_name('minimum-meta.json'))
    assert detail['state']==m['state_sha256'] and detail['coeff']==m['coeff_sha256'] and detail['g']==m['g']
    if label!='control':
        assert read(table.parent.parent/'ordinary-manifest.json')==m
    assert len(data['small'])==len(keys)==513
    result={}
    for i,(n,x,y) in enumerate(data['small']):
        assert n==len(graph.vertices(keys[i])) and all(type(v)==int for v in (n,x,y))
        assert min(x,y)>0 and max(x,y)<2**63
        u=n*b**(n-1)*x/2**66
        result[i]=(u,u,b**n*y/2**66)
    return result

def micros(x):
    v=-((-x*10**15)//1)
    return ('-' if v<0 else '')+str(abs(v)//10**9)+'.'+str(abs(v)%10**9).zfill(9)

def summary(direct,group,signed):
    pay=dict(group)
    masks=[0]*3
    for i,r in direct.items():
        if i not in group:
            pay[i]=r
            for k in range(3):masks[k]|=1<<i
        else:
            pay[i]=tuple(map(min,group[i],r))
            for k in range(3):
                if r[k]<group[i][k]:masks[k]|=1<<i
    print('signed' if signed else 'sign-free','paid',len(pay),'of 513','direct counts',*[v.bit_count() for v in masks])
    print('positive, negative rooted and marked per cell, millionths',*(micros(sum(z,F(0))) for z in zip(*pay.values())))
    print('masks positive, negative, marked',*map(hex,masks))

def encode(direct):
    assert all(p==m and p>=0 and h>=0 for p,m,h in direct.values())
    return {str(i):[str(p),str(h)] for i,(p,m,h) in sorted(direct.items())}

def check_prices(pay,found,keys,b):
    assert set(pay)==set(map(str,found)),'export IDs'
    for i,(lo,hi,dl,dh) in found.items():
        n=graph.make(keys[i])[0]
        want=[n*max(hi,-lo)*b**(n-1),max(-dl,dh)*b**n]
        assert pay[str(i)]==list(map(str,want)),'export price'

def controls(rows,expected,ch,keys,kinds,targets,b):
    found=check(rows,expected,ch,keys,kinds,targets)
    for reason in ['metadata','state','geometry','ID order','count','raw rows','mask','disjoint intervals','export price']:
        alt=deepcopy(rows)
        if reason=='metadata':alt[0]['meta']['frozen']['g']='1/2'
        if reason=='state':alt[1]['state']='0'*64
        if reason=='geometry':alt[7]['k']+=1
        if reason=='ID order':alt[7]['i']=(alt[7]['i']+1)%513
        if reason=='count':alt.pop(7)
        if reason=='raw rows':alt[7]['dyadic'][2]=float(1).hex()
        if reason=='mask':alt[-1]['mask']='0x0'
        if reason=='disjoint intervals':alt[2]['dyadic'][2]=float(1).hex()
        try:
            if reason=='export price':
                payload=encode({i:fee(len(graph.vertices(keys[i])),z,b,F(0)) for i,z in found.items()})
                pair=payload[str(next(iter(found)))]
                pair[1]=str(F(pair[1])-F(1,10**15))
                check_prices(payload,found,keys,b)
            else:check(alt,expected,ch,keys,kinds,targets)
        except AssertionError as err:assert str(err)==reason,(reason,str(err))
        else:raise ValueError('accepted '+reason)
    print('PASS changed metadata, state, geometry, order, count, dyadic, mask, square, understated price')

def pricefiles(label,folder,table):
    name='k12' if label=='control' else label
    root=R/'methods/highrank'
    default=root/'checked2' if label=='control' else root/'flex/runs/d12'/label/'checked'
    return (folder or R/'allow'/('first-'+name),table or default/'minimum-fit.json')

def main():
    a=argparse.ArgumentParser(description=__doc__)
    label_args(a)
    a.add_argument('logs',type=Path,nargs='+')
    a.add_argument('--allow',type=Path)
    a.add_argument('--b',type=F)
    a.add_argument('--up',type=F,help='upper excess p, not 1+p')
    a.add_argument('--finite',type=Path)
    a.add_argument('--table',type=Path)
    a.add_argument('--ids',type=int,nargs='+')
    a.add_argument('--signed',action='store_true')
    a.add_argument('--check',action='store_true')
    a.add_argument('--intersect',action='store_true')
    a.add_argument('--save',type=Path)
    args=a.parse_args()
    expected=meta(args.label,args.manifest)
    _,ch,m=bind(args.label,args.manifest)
    folder,table=pricefiles(args.label,args.allow,args.table)
    targets,b0,p0=read_allow(folder,m,ch)
    b=b0 if args.b is None else args.b
    p=p0 if args.up is None else args.up
    assert b>=1 and p>=0
    print('input',json.dumps(expected,sort_keys=True))
    print('reference hashes',*(sha(folder/k) for k in ('state.json','local.log','branch-0.log')))
    print('b',b,'upper excess',p,'outside allowance caps',(b,p)!=(b0,p0))
    keys=graph.keys()
    assert sha(SMALL/'prices.py')=='c47cf6b7ecee64c234c860c38bbf5ab4773e0dbf979bed21deae3150a5153904'
    from prices import geometry
    kinds=list(map(geometry,keys))
    found={}
    for path in args.logs:
        rows=parse(path)
        if args.check and not found:controls(rows,expected,ch,keys,kinds,targets,b)
        new=check(rows,expected,ch,keys,kinds,targets)
        for i,z in new.items():
            if i in found:
                assert args.intersect,'duplicate charts'
                z=combine(found[i],z)
            found[i]=z
        print('accepted',path.name,len(new),sha(path))
    if args.ids:
        assert len(args.ids)==len(set(args.ids)) and set(args.ids)<=found.keys()
        found={i:found[i] for i in args.ids}
    group={}
    if args.finite:
        group=finite(args.label,m,args.finite,keys,b,table)
        print('grouped',sha(args.finite),sha(table))
    for signed in range(2 if args.signed else 1):
        direct={i:fee(len(graph.vertices(keys[i])),z,b,p,signed) for i,z in found.items()}
        summary(direct,group,signed)
        if not signed:payload=encode(direct)
    check_prices(payload,found,keys,b)
    if args.save:
        with args.save.open('x') as f:json.dump(payload,f,separators=(',',':'))
        check_prices(read(args.save),found,keys,b)
        print('saved unscaled direct pairs',args.save,sha(args.save))
    if not group:print('No grouped fallback supplied. Unlisted IDs are unpaid.')
    print('Conditional on numerical enclosures and the separate deletion and coverage proofs.')

if __name__=='__main__':main()
