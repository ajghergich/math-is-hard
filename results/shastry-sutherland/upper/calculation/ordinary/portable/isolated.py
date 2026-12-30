"""Run or join an independently initialized side of the portable dense check."""
import argparse,gc,json,sys
import check as ch
from freeze import g,HERE,folder,load
from itertools import product

def side(root,m,idx,Z,s,W):
    t,h=divmod(idx,2)
    front=g.ORD[t][2*h:2*h+2]
    T=g.low(Z,s,W)
    assert max(map(g.norm,T.values()))<1.2
    H=ch.side(Z,s,W,front)
    rec=[]
    for k,p,mask in ch.d.cases(t,front):
        assert k[1:].count(15)==1
        Y=ch.d.gram34(H,front,p,T[mask],mask)
        v,n=ch.d.cap(Y)
        del Y
        rec.append([t,*k,v,n])
        g.note('direct34',t,k,v,n)
    assert len(rec)==4
    obj=dict(metadata=m,index=idx,records=rec)
    path=root/('side-%d.json'%idx)
    if not path.exists():
        with path.open('x') as f:print(json.dumps(obj,indent=1,allow_nan=False),file=f)
    assert json.loads(path.read_text())==obj
    g.note('checked dense side',idx,path.name,g.sha(path))
def join(root,m,reference):
    sw=[0,1]
    tab=ch.copy_prices(root/'base.npz',m,sw)
    seen=set()
    for idx in range(4):
        t,h=divmod(idx,2)
        path=root/('side-%d.json'%idx)
        obj=json.loads(path.read_text())
        g.note('read dense side',idx,path.name,g.sha(path))
        assert obj['metadata']==m and obj['index']==idx and len(obj['records'])==4
        front=g.ORD[t][2*h:2*h+2]
        for row,(k,_,_) in zip(obj['records'],ch.d.cases(t,front)):
            assert row[:4]==[t,*k] and len(row)==6 and (t,k) not in seen
            v=row[4]
            assert type(v)==float and 0<v<1 and row[5] in (16,48,128,320,768,1024)
            name,ix=ch.c.loc(k)
            tab[name][(t,)+ix]=min(v,ch.c.val(tab,k,t))
            seen.add((t,k))
    assert len(seen)==16
    ch.check_output(tab,m,sw,root/'caps.npz')
    if reference:
        ref=ch.copy_prices(reference,m,sw)
        ch.c.check_claim(tab,ref,sw)
        ch.c.check_claim(ref,tab,sw)
        g.note('identical prices to',reference,'hash',g.sha(reference))
    g.note('PASS 22 sites, 196 contacts, rejected missing and decreased caps dense')
def main(a):
    root=folder(a.label)
    g.note('source hashes',g.sha(HERE/'freeze.py'),g.sha(HERE/'check.py'),g.sha(root/'manifest.json'))
    g.note('isolated worker hashes',g.sha(HERE/'isolated.py'),g.sha(HERE/'isolated.sh'))
    Z,s,W,m=load(root)
    if a.part=='join':join(root,m,a.reference)
    else:
        assert a.reference is None
        side(root,m,int(a.part),Z,s,W)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('label')
    p.add_argument('part',choices=('0','1','2','3','join'))
    p.add_argument('--reference',type=g.Path)
    main(p.parse_args())
