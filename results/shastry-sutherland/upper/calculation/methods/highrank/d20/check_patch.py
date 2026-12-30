"""Verify the hybrid costs through a separate implementation of legal schedules."""
from pathlib import Path
import argparse,inspect,sys,re,json
import audit
from audit import ROOT,load,digest
from light import HARD
def extend():
    src=inspect.getsource(audit.Audit)
    def change(a,b):
        nonlocal src
        assert src.count(a)==1,a
        src=src.replace(a,b)
    change('        assert self.group[i][s]*unit>=best,', '''        if i in self.partial:
            best=min(best,self.partial[i]['ordinary'][s]*unit)
        assert self.group[i][s]*unit>=best,''')
    change('            for h in range(s,10,2):\n                if (slot,h) not in ports:', '''            if i in self.partial:
                match,=[x for x in self.partial[i]['ports'] if tuple(x[:2])==slot]
                registered=match[2]
                assert v[:2]==(self.group[registered][:2] if type(registered)==int else registered)
                ports[slot,s]=min(ports[slot,s],match[3+s]*unit)
            for h in range(s,10,2):
                if (slot,h) not in ports:''')
    env=dict(vars(audit))
    exec(compile(src,'audit#ordinary_response','exec'),env)
    return env['Audit']
def records(work,names,md,kind):
    out={}
    for name in names:
        path=work/name
        print('audit file',name,digest(path))
        for r in map(json.loads,path.read_text().splitlines()):
            assert all(md[k]==r[k] for k in ('state','coeff','g'))
            assert r['name']==kind
            i=r['index']
            if i in out:assert r==out[i]
            out[i]=r
    return out
def verify(label,folder,measured,partial):
    cls=extend()
    base=ROOT/'runs/d20'/label
    for mode in ('plain','modified','minimum'):
        path=base/folder/(mode+'-fit.json')
        md=load(base/folder/(mode+'-meta.json'))
        print('audit',mode,digest(path))
        direct=records(base,measured,md,'group')
        half=records(base,partial,md,'ordinary_response')
        assert set(half)<=set(HARD)
        z=cls(load(path))
        z.partial={i:r for i,r in half.items() if i not in direct}
        for i,r in direct.items():
            assert z.sig[i]==(r['kind'],tuple(r['masks']))
            mark=(list(map(min,r['raw'],r['modified'])) if mode=='minimum' else r['raw' if mode=='plain' else 'modified'])
            assert z.group[i][2:]==mark
            if r['kind']!=1:assert z.group[i][:2]==r['ordinary']
            assert len(z.port[i])==len(r['ports'])
            for p,d,v,*cost in r['ports']:
                assert z.port[i][p,d]==(v if isinstance(v,list) else z.group[v][:2])+cost
        for i,r in z.partial.items():
            assert z.sig[i]==(r['kind'],tuple(r['masks']))
            assert len(z.port[i])==len(r['ports'])
            assert len(r['ordinary'])==2 and min(r['ordinary'])>0
            assert all(len(v)==5 and all(type(n)==int and n>0 for n in v[3:]) for v in r['ports'])
        z.run(direct)
        if z.partial:
            i=next(iter(z.partial))
            k=next(iter(z.port[i]))
            keep=z.port[i][k][2]
            z.port[i][k][2]=0
            try:z.verify(i,0)
            except AssertionError as e:assert e.args[0][0]=='port'
            else:raise AssertionError('accepted zero hybrid response')
            z.port[i][k][2]=keep
            print('rejected corrupted response',i,k)
if __name__=='__main__':
    if sys.argv[1:]==['--static']:
        extend()
        print('compiled independent audit extension')
        raise SystemExit
    p=argparse.ArgumentParser()
    p.add_argument('label')
    p.add_argument('--folder',default='patched')
    p.add_argument('--measured',nargs='+',default=['controls.jsonl','light.jsonl'])
    p.add_argument('--partial',nargs='*',default=['or.jsonl'])
    x=p.parse_args()
    assert all(re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*',v) for v in (x.label,x.folder,*x.measured,*x.partial))
    verify(x.label,x.folder,x.measured,x.partial)
