"""Read only G20 file headers, receipts and source digests. No numerical imports."""
import ast
from collections import Counter
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path
import re
from zipfile import ZipFile

if not __debug__:raise RuntimeError('Enable assertions')
F=Path(__file__).resolve().parent
R=F.parents[1]
G=F/'g20'
O=F.parent
STATE='25834bfce345d71c7a6c66c3a3c1cc96cf4e5531ac3529728ae43051ef89e780'
CAPS='cb8bdd2a8790eab292333ad8438110ad1a6a9ac943d49173158e16ebf3d431b7'
MANIFEST='6b698e3a0f817a22ea1fce402ce4ccd46af07bcd19b7ee7bbf0b1de8ceacb13a'
WORKER='22c54d535b7091a051e825d045c4ac45bb0bfe20729c606a5b4b4194ec51f2e0'
def digest(path):
    assert path.is_file() and not path.is_symlink()
    return hashlib.sha256(path.read_bytes()).hexdigest()
def unique(rows):
    values=dict(rows)
    assert len(values)==len(rows)
    return values
def decode(text):return json.loads(text,object_pairs_hook=unique)
def read(p):return decode(p.read_text())
def scalar(z,k):
    raw=z.read(k+'.npy')
    assert raw[:8]==b'\x93NUMPY\x01\x00'
    end=10+int.from_bytes(raw[8:10],'little')
    h=ast.literal_eval(raw[10:end].decode('ascii'))
    assert h['shape']==() and h['fortran_order']==False and h['descr'].startswith('<U')
    assert len(raw)-end==4*int(h['descr'][2:])
    return raw[end:].decode('utf-32-le')
def link(m):
    assert digest(G/'manifest.json')==MANIFEST
    assert m['state_sha256']==STATE and m['js']=='01110210' and m['g']=='3389/5000'
    for name,key in (('W.npy','gauge'),('coeff.npz','coeff'),('state.json','chart'),('input.npy','input')):
        assert digest(G/name)==m[key+'_sha256']
    assert digest(R/'lead/exact-g20.json')==m['chart_sha256']
    assert digest(R/'dressing/g20b.npy')==m['input_sha256']
    assert digest(R/'dressing/g20b-W.npy')=='69f5f31f34fe3eb1a6c312823da754e03602b7bbce281ba670123ceff8ea6cff'
    assert digest(R/'methods/highrank/d20/runs/d20/g20/ordinary-manifest.json')==MANIFEST
    A=R/'allow/first-g20'
    assert digest(A/'input.npy')==m['input_sha256']
    a=read(G/'state.json')
    b=read(A/'state.json')
    c=read(A/'allowance.json')
    assert a['s']==b['s'] and len(a['s'])==20
    for w in (a,b,c):
        assert w['g']==m['g'] and w['a']=='16777215/16777216'
        assert w['source_sha256']==m['input_sha256'] and w['state_sha256']==STATE
    assert Q(b['onsite_exact'])==Q(a['H0'])*Q(a['a'])*Q(a['g'])
    assert Q(b['down'])==Q(c['q_down'])==Q(1,500)
    assert Q(b['up'])==Q(c['q_up'])==Q(3,250)
    print('PASS ordinary, marked and allowance identities',MANIFEST,STATE)
    print('different JSON schemas, identical 20 chart entries',digest(G/'state.json'),digest(A/'state.json'))
    print('allowance',digest(A/'allowance.json'))
def receipt(phase):
    p=F/(phase+'.log')
    s=p.read_text()
    assert s.count('\nexit 0\n')==1 and 'Traceback' not in s and s.count('\nworker ')==1
    times=re.findall(r'^ +([.0-9]+) real +([.0-9]+) user +([.0-9]+) sys$',s,re.M)
    peak=re.findall(r'^ +(\d+)  peak memory footprint$',s,re.M)
    assert len(times)==len(peak)==1
    print('receipt',phase,*times[0],peak[0],s.count('RuntimeWarning:'))
    return s
def run():
    m=read(G/'manifest.json')
    link(m)
    for x in ('control','sign-check','stream-plus','check','angular','freeze-g20','adapter-g20'):
        receipt(x)
    paths=[F/(n+'.py') for n in ('angles','gauge20','exact20','freeze20','action20','angular20','block20','contact20','four20','worker20')]
    paths+=[O/'d17'/(n+'.py') for n in ('contacts17','sites17','four17','gauge17','radial17')]
    assert digest(F/'angles.py')==digest(O/'d17/angles.py')
    assert hashlib.sha256(''.join(digest(p) for p in paths).encode()).hexdigest()==WORKER
    print('PASS worker source',WORKER)
    join=receipt('join-g20-both')
    assert ' aggregator '+digest(F/'join20.py')+' '+WORKER+'\n' in join
    logs=[join]
    for phase in ('low','side0','side1','plus','minus'):
        for t in (0,1):
            tag='both' if phase=='low' else str(t)
            if phase!='low' or not t:
                text=receipt(phase+'-g20-'+tag)
                logs.append(text)
                assert ' worker source '+WORKER+' '+phase+' '+('None' if phase=='low' else tag)+'\n' in text
                assert 'worker20.py g20 '+phase+' ' in text
            path=G/(phase+'-'+str(t)+'.npz')
            key=digest(path)
            with ZipFile(path) as z:
                assert len(z.namelist())==len(set(z.namelist()))
                h=decode(scalar(z,'header'))
            assert h['manifest']==m and h['code']==WORKER and h['phase']==phase and h['sweep']==t
            n={'low':82,'side0':4,'side1':4,'plus':13,'minus':13}[phase]
            assert len(h['prices'])==n
            assert text.count(' PASS piece %s %d %d rejected reduced and missing %s %s\n'%(phase,t,n,path.name,key))==1
            assert join.count(' selected piece %s %d %s\n'%(phase,t,key))==1
    assert len(logs)==10
    warnings=Counter()
    for s in logs:
        assert s.count(' checked state '+STATE+' coupling '+m['g']+' ')==1
        assert s.count(' checked gauge '+m['coeff_sha256']+' '+m['gauge_sha256']+'\n')==1
        assert s.count(' exact center errors in 1e-18 units [2517, 2452, 6430, 6551] operator limit 250 /100\n')==1
        assert not any(v in s for v in ('ESTIMATES ONLY','g20b.npz','check-j15.npz','/d17/f17/','/d15/j15/'))
        warnings.update(re.findall('RuntimeWarning: (.*)',s))
    assert digest(G/'caps44.npz')==CAPS
    with ZipFile(G/'caps44.npz') as z:
        assert {k:scalar(z,k) for k in m}==m
        assert len(z.namelist())==len(set(z.namelist()))==14 and 'heuristic.npy' not in z.namelist()
    assert ' verified caps44.npz '+CAPS+' ' in join
    assert 'PASS rational allowance inequalities' in receipt('radii')
    assert 'all eight exact symmetric bend Gram inequalities '+CAPS in receipt('audit-g20')
    print('PASS ten stage records, ten NPZ headers, exact manifest and output receipt',CAPS)
    print('matmul warnings in nine workers and join',dict(warnings))
if __name__=='__main__':run()
