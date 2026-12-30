"""Use all invariant copies, including the direction of the vacuum."""
from groups import *

def compress(dev,record,L,V):
    X,f,r,wires=record
    assert len(L)==2 and len(wires)==2 and len(set(wires))==2
    V=V[dev.idx[0]]
    A=dev.apply(X,L)[0,0]
    H=V.T@A@V
    u=norm(H)
    assert 1.e-5<u<2
    m=H/u
    return float((sqrt(rayleigh(m@m.T)+2.e-10)+1.e-9)*u*1.000001+math.prod(dev.wn[i] for i in L)*r*1.00001+f*2.e-8+1.e-17)

def capture(dev):
    V=og.basis()[0,0]
    assert V.shape==(144,18)
    out=[]
    for m in og.MASKS:
        if m.bit_count()!=2:continue
        L=legs(m)
        r=[compress(dev,(*dev.leaf(m,0,a),L),L,V) for a in (None,-1)]
        out.append([m,*r])
    links=[]
    for m,n,a,*_ in [v[1:] for v in data if v[0]=='PAIR']:
        if m.bit_count()+n.bit_count()!=4:continue
        net=network(((0,0),near((0,0),a+2)),(m,n))
        ext={q:k for _,L,d in net for q,k in d.items()}
        run=dev.group([list(x) for _,x,d in net],(m,n),True)
        y=run(-2)
        links.append([m,n,a,compress(dev,y,[ext[q] for q in y[3]],V)])
    assert len(out)==6 and len(links)==18
    maxes=[max(x[k] for x in out) for k in (1,2)]+[max(abs(dev.ib))+1.e-10,max(x[-1] for x in links)]
    note('all scalar bridge O,D,C,link',maxes)
    b=summary(dev,'invariant',dict(singles=out,links=links,special=maxes,centers=prices(abs(dev.ib)+1.01e-10)))
    return b

if __name__=='__main__':
    path=HERE/sys.argv[1]
    assert path.parent==HERE and path.suffix=='.json'
    with path.open('x') as f:json.dump(capture(Runtime(4)),f,allow_nan=False,indent=2)
    note('special',state.digest(path))
