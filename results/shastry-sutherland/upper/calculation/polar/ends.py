"""Use physical prices on opposite ends. Keep the endpoint geometry and all guards."""
from base import *
import numpy as np
def once(code,x,y):
    assert code.count(x)==1,x
    return code.replace(x,y)
def orient(code,control):
    # Use the same physical table for port inequalities on the two sides.
    # Both endpoints use the same terminal label and opposite physical port.
    if not control:
        code=once(code,'  prices=(g,link,bridge)','  prices=(g,link,bridge)\n  physical=tuple(t.copy() for t in prices)')
        code=once(code,'  z=[prices]','  z=[physical]')
        code=once(code,'    t[:]=np.maximum.reduce([z[i][j] for i in subset])',
                  '    t[:]=z[AXIS][j]')
        code=once(code,'  assert all(np.array_equal(u,v) for u,v in zip(prices,quarter(quarter(prices))))',
                  '''  opposite=quarter(quarter(prices))
  assert all(np.array_equal(u,v) for u,v in zip(opposite,z[AXIS+2]))
  assert all(np.array_equal(u,v) for u,v in zip(prices,quarter(quarter(opposite))))''')
        code=once(code,'    b=(b+b[pj[pj]]+1)//2',
                  '''    assert np.max(np.abs(b)) < 1<<26
    assert len(tests)==2''')
        code=once(code,'    port.append(nucost(b))',
                  '''    if FAR:b=b[pj[pj]]
    port.append(nucost(b))
  if FAR:
    for x,y in zip(prices,opposite):x[:]=y''')
    code=once(code,'  if callback:return callback(cap,st,go,kind,zero,compat)',
              '''  if callback:return callback(cap,st,go,kind,zero,compat)
  assert set(OTHER)==set(cap)
  for ident in cap:
    assert all(np.array_equal(cap[ident][j],OTHER[ident][j]) for j in (0,1,2,3,5,6))
    if CONTROL:assert np.array_equal(cap[ident][4],OTHER[ident][4])''')
    code=once(code,'group(n,data[n-t],True)','group(n,OTHER[n-t],True)')
    code=once(code,'  S=D+(y[2:]**2).sum(0)/(2*A)\n  del cap,data',
              '''  S=D+(y[2:]**2).sum(0)/(2*A)
  yo=np.array([np.bincount(inv,x) for x in OTHER[K][4][:,0,:].T])
  AO,DO=yo[:2]
  SO=DO+(yo[2:]**2).sum(0)/(2*AO)
  if CONTROL:assert np.array_equal(A,AO) and np.array_equal(S,SO)
  assert (min(A)>0 and min(AO)>0 and min(S)>0 and min(SO)>0)
  del cap,data''')
    code=once(code,'enumerate([A,S])','enumerate([AO,SO])')
    if not control:
        # Only the fixed flag and aligned price expressions change.
        assert '    b=(b+b[pj[pj]]+1)//2' not in code
    return code
def main(o):
    a,h=inputs(o.axis)
    rows,g=h.baseline(a.table)
    meta=h.read(a.special)
    x=h.code
    code=orient(x,o.control)
    print('opposite ends',sha(Path(__file__)),sha256(code.encode()).hexdigest(),o.axis,o.control)
    assert g==F(3389,5000)
    h.code=code
    e=h.make(rows,meta['special'])
    bank0={}
    bank1={}
    out=dict(g=str(g),b=str(h.BETA),K=12,axis=o.axis,control=o.control,
              state=meta['state'],data_sha=sha(Path(a.table)),special_sha=sha(Path(a.special)),items=[])
    def getcap(cap,*_):
        return cap
    for w in o.width:
        e.update(FAR=True,CONTROL=o.control)
        caps=e['narrow'](rows,4,w,12,18,callback=getcap,bank=bank1)
        e.update(FAR=False,OTHER=caps)
        z=e['narrow'](rows,4,w,12,18,bank=bank0)
        assert len(z)==8
        for i,(n,u,v) in enumerate(z):
            assert n==i+18 and min(u,v)>0
            tag='width%d-'%w+(str(n) if n<25 else 'tail')
            out['items'].append([tag,n,str(u),str(v)])
        e.pop('OTHER')
        del caps
    old=h.read(R/'shift'/('g20-end1-%d.json'%o.axis))
    before={k:[n,u,v] for k,n,u,v in old['items']}
    for k,n,u,v in out['items']:
        assert n==before[k][0]
        if o.control:assert [n,u,v]==before[k]
        print(k,n,'marked old/new',float(F(before[k][-1])),float(F(v)))
    print('marked savings',float(sum(F(before[k][-1])-F(v) for k,n,u,v in out['items'])))
    with o.save.open('x') as f:json.dump(out,f,indent=2)
    assert h.read(o.save)==out
    print('saved',sha(o.save))
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('axis',type=int)
    ap.add_argument('width',nargs='+',type=int)
    ap.add_argument('--control',action='store_true')
    ap.add_argument('--save',type=Path,required=True)
    o=ap.parse_args()
    assert o.width in ([6,5],[6],[5]) and o.save.parent.resolve()==P and not o.save.exists()
    main(o)

