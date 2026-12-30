"""Exercise the hybrid merge on the direct J15 table, with broken-data tests."""
from pathlib import Path
import tempfile,sys,json,hashlib
from copy import deepcopy
from patch_rows import ROOT,HARD,ordinary,combine,parse,sha
from check_patch import verify
from partial import LEAD,PILOT
def write(path,rows):
    with path.open('x') as f:
        for r in rows:print(json.dumps(r,separators=(',',':')),file=f)
def setup(work):
    home=ROOT.parent/'d15/runs/d15/j15'
    gauge=ROOT.parents[2]/'ordinary/d15/j15'
    md,O=ordinary(gauge,home/'ordinary-manifest.json',gauge/'caps44.npz')
    assert sha(home/'groups.jsonl')=='639be62886a9200f2b44de6923e4d970ec6c0e6f31a261bcd7e70ba75109fc8e'
    assert sha(home/'pairs.jsonl')=='583469b13bf9f87440dbb061343e3247eb5efe14e912676fe7bf69514449e278'
    raw={p['index']:p for p in map(parse,(home/'groups.jsonl').read_text().splitlines())}
    fit=json.loads((home/'checked/minimum-fit.json').read_text())
    direct=(set(raw)-set(HARD))|set(LEAD)|set(PILOT)
    partial=[]
    for i in HARD:
        if i in PILOT:continue
        x=deepcopy(raw[i]);del x['raw'],x['modified']
        x['name']='ordinary_response'
        x['ports']=[a[:5] for a in x['ports']]
        partial.append(x)
    write(work/'partial.jsonl',partial)
    write(work/'measured.jsonl',[raw[i] for i in sorted(direct)])
    write(work/'pairs.jsonl',map(parse,(home/'pairs.jsonl').read_text().splitlines()))
    hybrid=combine(work,md,O,['measured.jsonl'],['pairs.jsonl'],['partial.jsonl'])
    assert all(v==raw[v['index']] for v in hybrid if v['index'] in direct)
    h={r['index']:r for r in hybrid}
    pairs={}
    for r in map(parse,(work/'pairs.jsonl').read_text().splitlines()):
        if r['name']=='group':h[r['index']]=r
        else:pairs[tuple(r['pair'])]=r
    assert len(h)==489 and len(pairs)==98
    prod=work/'checked';prod.mkdir()
    for mode in ('minimum','modified','plain'):
        def mark(r):
            if mode=='minimum':return list(map(min,r['modified'],r['raw']))
            return r['raw' if mode=='plain' else 'modified']
        data=deepcopy(fit)
        for r in data:
            if r[0]=='PAIR':
                r[-4:]=mark(pairs[tuple(r[1:4])])
            elif r[0]=='GROUP':
                g=h[r[1]]
                if r[2]!=1:r[-4:-2]=g['ordinary']
                r[-2:]=mark(g)
        val={r[1]:r[-4:-2] for r in data if r[0]=='GROUP'}
        for r in data:
            if r[0]!='PORT':continue
            g=h[r[1]]
            v,=[p[2:] for p in g['ports'] if p[:2]==r[2:4]]
            r[4:]=(v[0] if type(v[0])==list else val[v[0]])+v[1:]
        out=prod/(mode+'-fit.json')
        out.write_text(json.dumps(data,separators=(',',':')))
        (prod/(mode+'-meta.json')).write_bytes((home/'checked'/(mode+'-meta.json')).read_bytes())
    verify(work,'checked',['measured.jsonl'],['partial.jsonl'])
    print('PASS hybrid J15 test with ordinary and response on 77 groups and full lead8')
if __name__=='__main__':
    with tempfile.TemporaryDirectory(dir=ROOT) as td:setup(Path(td).resolve())
