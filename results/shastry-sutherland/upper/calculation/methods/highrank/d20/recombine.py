"""Allow a subset of measured local rows. Supply other composite rows by directed products."""
from pathlib import Path
import inspect
from mix import *
import mix
def generalized():
    s=inspect.getsource(mix.group)
    def sub(a,b):
        nonlocal s
        assert s.count(a)==1
        s=s.replace(a,b)
    sub('def group(idx,records,links,O,stamp):','def group(idx,records,links,O,stamp,closed=None):')
    sub('assert kind in (4,6,7)','''assert kind in (4,5,6,7)
    if closed is not None:
        assert kind in (4,6,7)
        ms=tuple(closed)''')
    sub('assert len(ext) in (2,3)','''assert len(ext) in (1,2,3) if closed is None else not ext''')
    sub('v=[0,0] if lower[a].bit_count()==1 else INDEX[tuple(lower)]','''if lower[a].bit_count()==1:v=[0,0]
        elif tuple(lower) in INDEX:v=INDEX[tuple(lower)]
        else:
            assert len(ext)==1 and kind in (4,6,7)
            v=group(idx,records,links,O,stamp,lower)''')
    sub('        for mode in (\'raw\',\'modified\'):', '''        if closed is not None:continue
        for mode in ('raw','modified'):''')
    sub("    result['ports']=list(ports.values())","""    if closed is not None:return result['ordinary']
    result['ports']=list(ports.values())""")
    env=dict(vars(mix))
    exec(compile(s,'mix#all','exec'),env)
    return env['group']
def assemble_all(path,meta,O,measured,contacts):
    stamp=dict(state=meta['state_sha256'],coeff=meta['coeff_sha256'],g=meta['g'])
    records={};links={}
    for name in measured+contacts:
        f=path/name
        print('input',f,sha(f))
        for line in f.read_text().splitlines():
            row=parse(line)
            assert all(row[k]==v for k,v in stamp.items())
            if row['name']=='group':
                i=row['index'];_,t,ms=SCHEMA[i]
                assert list(ms)==row['masks'] and t==row['kind']
                if i in records:assert row==records[i]
                records[i]=row
            else:
                assert name in contacts and row['name']=='pair'
                k=tuple(row['pair'])
                assert k not in links
                links[k]=row
    assert set(links)==pairs
    assert {i for i,t,ms in SCHEMA if t==1}<=set(records)
    direct=set(records)
    op=generalized()
    for i,t,ms in sorted(SCHEMA,key=lambda x:len(x[2])):
        if i not in records:records[i]=op(i,records,links,O,stamp)
    assert len(records)==489 and sum(len(r['ports']) for r in records.values())==1088
    # The mask 15 singleton stays in the high pair file.
    out=[r for i,r in sorted(records.items()) if r['masks']!=[15]]
    assert len(out)==488
    print('direct',len(direct),'compositional',len(records)-len(direct))
    return out

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('d',type=int,choices=(12,15,17,20))
    a.add_argument('label')
    a.add_argument('--measured',nargs='+',default=['controls.jsonl'])
    a.add_argument('--pairs',nargs='+',default=['low.jsonl','high.jsonl'])
    a.add_argument('--caps',default='caps44.npz')
    a.add_argument('--out',default='filled.jsonl')
    x=a.parse_args()
    assert all(re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*',v) for v in (x.label,*x.measured,*x.pairs,x.caps,x.out))
    work=ROOT if x.d==20 else ROOT.parent/('flex' if x.d==12 else 'd15')
    path=work/'runs'/('d%d'%x.d)/x.label
    state=ROOT.parents[2]/'ordinary'/('portable' if x.d==12 else 'd%d'%x.d)/x.label
    info,O=ordinary(state,path/'ordinary-manifest.json',state/x.caps)
    rows=assemble_all(path,info,O,x.measured,x.pairs)
    emit((path if x.d==20 else ROOT)/x.out,rows)
