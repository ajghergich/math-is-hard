"""Numerical enclosure of the remaining rows from width 16 to at most 22.

Build a new row norm bound using the supplied prices. Round the scalar bridge
price up after the tilt. The result is a positive sum that still needs a
mark factor, a size factor and the normalization adjustment.
"""
from shortside import *
def program(tilt,special,width,quick):
    assert 16<=width<=22
    sc=Q(up(tilt*special*10**8),10**8)
    assert 0<sc<1
    text=code[code.index('def bands('):code.index('"""Check the physical bond coefficients')]
    check="""    note('fourth trace and radius',tot,rad,'absolute',big)
    assert 0<tot+rad and big<100
    LAM=(math.ceil(100000*(tot+rad+1.e-8)**.25)+1)/100000
    assert LAM**4>tot+rad+1.e-8 and LAM<.999
    return LAM
  LAM=tr4(w)
  note('enclosed row norm',LAM)
  if QUICK:return None"""
    reps=[('w=22','w=WIDTH',1),('len(b)==w==22','len(b)==w==WIDTH',1),
          ('tilt=F(51,50)','tilt=TILT',1),
          ('.102','float(SPECIAL)',2),
          ('factors[f]=max(factors.get(f,0),q/100000)','factors[f]=min(1.,max(factors.get(f,0),q/100000))',1),
          ('max(factors.values())<1','max(factors.values())<=1',1),
          ('    assert 0<tot+rad<.748**4-1.e-8 and big<100\n  tr4(w)',check,1),
          ('newerr=.748*err+2*e','newerr=LAM*err+2*e',1),
          ('+.748*(p+err)**2/.252','+LAM*(p+err)**2/(1-LAM)',1),
          ('assert 0<total<54.e-9\n  return 54',
           'assert 0<total<.01\n  return F(math.ceil(1.e14*total)+1,10**14)',1)]
    for x,y,n in reps:
        assert text.count(x)==n,x
        text=text.replace(x,y)
    h=dict(note=note,QUICK=quick,WIDTH=width,SPECIAL=sc,TILT=tilt)
    exec(text,h)
    note('source',hashlib.sha256(text.encode()).hexdigest(),'t',tilt,'s',sc,'width',width)
    return h['bands']
def run(a):
    rows,g=baseline(a.table)
    if a.table=='sprint':special=Q(1,10)
    else:
        assert a.special
        special=Q(str(read(a.special)['special'][0]))*Q(100001,100000)+Q(1,10**12)
    tab=hashfile(source if a.table=='sprint' else Path(a.table))
    for t in a.tilt:
        assert BETA<t<Q(11,10)
        q=program(t,special,a.width,a.quick)(rows)
        if q is None:continue
        n=1+BETA//(t-BETA)
        n=max(n,34)
        charge=q*n*(BETA/t)**n
        # Every covered class has n>=34 by rank, width and height.
        assert (n+1)*BETA<=n*t
        note('peak n',n,'ordinary per million',float(10**6*charge/BETA),
             'mark per million at K',a.mark,float(10**6*charge*a.mark))
        if a.save:
            assert len(a.tilt)==1 and not a.save.exists()
            a.save.write_text(json.dumps(dict(data_sha=tab,special_sha=hashfile(Path(a.special)) if a.special else None,
                raw=str(q),peak=n,b=str(BETA),tilt=str(t),width=a.width,charge=str(charge)))+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('table')
    p.add_argument('special',nargs='?')
    p.add_argument('--width',type=int,default=22)
    p.add_argument('--tilt',type=Q,nargs='+',default=[Q(51,50)])
    p.add_argument('--mark',type=Q,default=Q(20))
    p.add_argument('--quick',action='store_true')
    p.add_argument('--save',type=Path)
    run(p.parse_args())
