"""Recalculate the short-side classes on a replacement price table.

The finite width-five and width-six pieces require rank >= 3. The two
unbounded remainders and the wider-strip estimates include extra terms.
The constants for a bridge come from the actual invariant prices.
"""
from census import *
import math
def baseline(name):
    e=environment()
    if name=='sprint':
        return e['fin_data'](),Q(1357,2000)
    rows=read(name)
    witness(rows,e['fin_data']())
    return rows,G
def make(rows,sp):
    e=environment()
    a,d,c=[float(x)*1.00001+1.e-12 for x in sp[:3]]
    assert 0<a<1 and d>0 and c>0
    # Exponent table for a whole singleton. Verify the direction by integers.
    i=math.ceil(math.log2(a)*8192+1.e-8)
    assert i<0 and Q(2)**i>=Q(a)**8192
    for row in rows:
        if row[0]=='CENTER':assert Q(row[-1],S)<Q(c)
    s=code[code.index('def fin_price('):code.index('def fin_graphs(')]
    # The old constant .1 on a port is half the old center charge .2.
    changes=[('Z[:N][special]=-27212','Z[:N][special]=SP_LOG',1),
             ('gm(outside[:N][special])*.114','gm(outside[:N][special])*SP_D',1),
             ('r0+.2*A[a//n]','r0+CENTER*A[a//n]',1),
             ('pay+.1*A*np.bincount','pay+(CENTER/2)*A*np.bincount',1),
             ('5*q[-1]<(1<<60)','q[-1]<CENTER*(1<<60)',1),
             ('elif sp:a,d=.1,.114','elif sp:a,d=SP_A,SP_D',1),
             ('r0**2/(2*a)+.1*a','r0**2/(2*a)+(CENTER/2)*a',1),
             ('y.min()>.01 and d.min()>.01','y.min()>1.e-6 and d.min()>1.e-6',1),
             ('r in (2,4) and 2**27212<10**8192','r in (2,4) and SP_LOG<0',1),
             ('b=1000/999','b=500/499',2)]
    for x,y,n in changes:
        assert s.count(x)==n,x
        s=s.replace(x,y)
    e.update(SP_LOG=i,SP_A=a,SP_D=d,CENTER=c)
    exec(s,e)
    note('replaced constants',a,d,c,'dyadic log',i,'source',hashlib.sha256(s.encode()).hexdigest())
    return e
def run(o):
    rows,g=baseline(o.table)
    meta=None
    if o.table=='sprint':
        sp=[.1,.114,.2]
    else:
        meta=read(o.special)
        sp=meta['special']
        assert len(sp)>=3
        note('table',o.table,hashfile(Path(o.table)),hashfile(Path(o.special)))
    e=make(rows,sp)
    out=dict(data_sha=hashfile(source if o.table=='sprint' else Path(o.table)),g=str(g),b=str(BETA),
             special_sha=hashfile(Path(o.special)) if o.special else None,
             K=o.end,items=[])
    bank={}
    def add(tag,start,x,y):
        assert x>0 and y>0
        note('charge',tag,'n >=',start,'root, mark in millionths',float(x),float(y))
        out['items'].append([tag,start,str(x),str(y)])
    for w in [6,5]:
        if str(w) not in o.spans:continue
        z=e['narrow'](rows,4,w,o.end,18,bank=bank)
        assert len(z)==2*o.end+2-18
        for j,(n,x,y) in enumerate(z):
            assert n==j+18
            add('width%d-'%w+('tail' if j+1==len(z) else str(n)),n,x,y)
    bank.clear()
    def part(w,k,a,stop):
        masks,f=e['narrow'](rows,4,w,k,18,callback=a,bank=bank)
        z=e['gap'](w,k,a,masks,f,0,stop)
        if stop:z=z.sum(0)
        assert np.isfinite(z).all() and z.min()>0
        # The same reserve as the archived comparison, with an upward
        # conversion at the final decimal grid.
        x,y=[Q(up(Q(float(v))*100001),100000) for v in z]
        add('width%d-%d-end%d-stop%d'%(a,w,k,stop),max(18,2*k,2*a+2),x,y)
    if '15' in o.spans:
        part(15,8,13,0)
        bank.clear()
    if '12' in o.spans:part(12,9,11,0)
    if '10' in o.spans:part(10,9,10,0)
    for j in [9,8,7]:
        if str(j) in o.spans:part(j,9,j,o.join*2)
    bank.clear()
    for j in [9,8,7]:
        if str(j) in o.spans:part(j,o.join,j,0)
    assert out['items']
    note('total by spans',o.spans,[float(sum(Q(t[i]) for t in out['items'])) for i in (2,3)])
    if o.save:
        assert not o.save.exists()
        o.save.write_text(json.dumps(out,indent=2)+'\n')
        assert read(o.save)==out
        note('saved',o.save,hashfile(o.save))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('table')
    p.add_argument('special',nargs='?')
    p.add_argument('--end',type=int,default=12,choices=[10,11,12])
    p.add_argument('--join',type=int,default=11,choices=[10,11,12])
    p.add_argument('--spans',nargs='+',default=['5','6','7','8','9','10','12','15'])
    p.add_argument('--save',type=Path)
    run(p.parse_args())
