"""Use opposite physical end prices in the projected gap join."""
from base import *
from ends import orient,once,np
# The second number in each range is the physical scan width. Each group covers
# one complete size partition of its range in both runs.
parts={
    'seven':[(7,7,9,24),(7,7,12,0)],
    'eight':[(8,8,9,24),(8,8,12,0)],
    'nine':[(9,9,9,22),(9,9,11,0)],
    'ten':[(10,10,11,0)],
    'twelve':[(11,12,10,0)],
    'fifteen':[(13,15,9,0)],
    'control':[(7,7,9,22),(7,7,11,0)]}
def program(h,ctrl):
    code=orient(h.code,ctrl)
    # The only top data used by gap are the ordinary and marked
    # terminal sums and five shape keys. The keys are compared outside.
    code=once(code,'  x,m,s,f,h,A,D=data','''  x,m,s,f,h,A,D=data
  assert scalar==0
  assert AO.min()>1.e-40 and DO.min()>1.e-80
  assert np.isfinite(AO).all() and np.isfinite(DO).all()''')
    code=once(code,'enumerate([A] if scalar else [A,D])','enumerate([AO,DO])')
    return code
def main(o):
    ctrl=o.targets==['control']
    assert ctrl or 'control' not in o.targets
    assert len(set(o.targets))==len(o.targets)
    a,h=inputs(o.axis)
    rows,g=h.baseline(a.table)
    meta=h.read(a.special)
    code=program(h,ctrl)
    h.code=code
    print('gap code',sha(Path(__file__)),sha(P/'ends.py'),sha256(code.encode()).hexdigest(),o.axis,ctrl)
    e=h.make(rows,meta['special'])
    assert g==F(3389,5000) and e['AXIS']==o.axis
    out=dict(g=str(g),b=str(h.BETA),axis=o.axis,targets=o.targets,
             state=meta['state'],data_sha=sha(Path(a.table)),special_sha=sha(Path(a.special)),items=[])
    old=h.read(R/'shift'/('g20-end1-%d.json'%o.axis))
    earlier={k:[n,u,v] for k,n,u,v in old['items']}
    work=[p for key in o.targets for p in parts[key]]
    for k in sorted({p[2] for p in work}):
        banks=({}, {})
        for lower,w,n,stop in sorted((q for q in work if q[2]==k),reverse=True):
            assert k==n and 7<=lower<=w<=15
            e.update(FAR=True)
            top,_=e['narrow'](rows,4,w,k,18,callback=lower,bank=banks[1])
            e.update(FAR=False)
            bot,cost=e['narrow'](rows,4,w,k,18,callback=lower,bank=banks[0])
            assert len(top)==len(bot)==7 and all(np.array_equal(top[j],bot[j]) for j in range(5))
            if ctrl:assert all(np.array_equal(x,y) for x,y in zip(top,bot))
            e.update(AO=top[-2],DO=top[-1])
            if not stop and lower>=10:assert 2*k<=2*lower+2
            z=e['gap'](w,k,lower,bot,cost,0,stop)
            if stop:z=z.sum(0)
            assert np.isfinite(z).all() and z.min()>0
            x,y=[F(h.up(F(float(v))*100001),100000) for v in z]
            tag='width%d-%d-end%d-stop%d'%(lower,w,k,stop)
            floor=max(18,2*k,2*lower+2)
            if ctrl:assert [floor,str(x),str(y)]==earlier[tag]
            out['items'].append([tag,floor,str(x),str(y)])
            print('record',tag,floor,x,y,float(x),float(y))
            e.pop('AO');e.pop('DO')
            del top,bot,cost
        del banks
    with o.save.open('x') as f:json.dump(out,f,indent=2)
    assert h.read(o.save)==out
    print('saved',sha(o.save))
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('axis',type=int)
    ap.add_argument('targets',nargs='+',choices=tuple(parts))
    ap.add_argument('--save',type=Path,required=True)
    o=ap.parse_args()
    assert o.save.parent.resolve()==P and not o.save.exists()
    main(o)

