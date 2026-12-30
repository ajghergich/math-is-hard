"""Collect the ordinary and redistributed mark tables in a single pass."""
from groups import *
import groups as gr,pairwise as pw,special as sp,pack as pk
import inspect,runpy
from functools import wraps

def add(X,Y,c):
    A,f,r,L=X
    B,g,s,M=Y
    assert tuple(L)==tuple(M)
    Z={k:B.get(k,0.)+c*A.get(k,0.) for k in set(B)|set(A)}
    t=1.00001*(s+abs(c)*r+1.e-9*(g+abs(c)*f)+1.e-17)
    return Z,1.000001*norms(Z),t,L

def shift(dev,D):
    return -.5*sum(dev.ib[k] for k in D)

def also(dev,X,Y,c,D):
    A,f,r,_=add(X,Y,c)
    raw,adj=dev.caps(A,f,r,D,mark=True,both=True)
    return prices(raw),prices(adj)

def altered(fn,pairs,extra={}):
    src=inspect.getsource(fn)
    for a,b in pairs:
        assert src.count(a)==1,(fn.__name__,a)
        src=src.replace(a,b)
    e=fn.__globals__.copy()
    e.update(add=add,shift=shift,also=also)
    e.update(extra)
    exec(compile(src,fn.__name__+'#plus','exec'),e)
    return e[fn.__name__]

def install_group():
    gr.occurrence=altered(gr.occurrence,[
        ('    del Y','''    sr,sm=also(dev,(X,f,r,L),(Y,g,b,M),shift(dev,D),D)
    del Y'''),
        ('ordinary=prices(plain),','ordinary=prices(plain),shift_raw=sr,shift_modified=sm,')])

def extra_four(dev,a):
    c=shift(dev,range(4))
    values=[]
    for k,G in enumerate(a):
        H=G.Z[-2,-2]+c*(G.Z[-1,-2]+G.Z[-2,-1])+c*c*G.Z[-1,-1]
        d=float(np.sum((dev.W[k].T@dev.W[k])*H))
        f=G.f[-2]+abs(c)*G.f[-1]
        values.append(math.sqrt(max(d,0.)+3.e-7*f*f)+7.e-5)
    assert max(values)-min(values)<1.e-5
    note('four-leg shifted derivative controls',values)
    return prices([min(values)]*2)

def install_pair():
    pw.short=altered(pw.short,[
        ('    def cap(h):','''    O=run(None)
    sr,sm=[],[]
    def cap(h):'''),
        ('        return dev.caps(X,f,r,D,mark=True,both=True)','''        c=dev.ib[a+2] if h==-2 else shift(dev,D)
        u,v=also(dev,O,(X,f,r,L),c,D)
        sr.extend(u)
        sm.extend(v)
        return dev.caps(X,f,r,D,mark=True,both=True)'''),
        ('modified=prices(modified))','modified=prices(modified),shift_raw=sr,shift_modified=sm)')])
    alt=altered(pw.direct_mark,[
        ('def direct_mark(dev,A,B,d):','def direct_mark(dev,A,B,d,m,n):'),
        ('    return [price(t)]*2+[price(t+[(-2,-1,1),(-1,-2,1)])]*2','''    D=[j for j in legs(m) if j!=d+2]+[j for j in legs(n) if j!=d]
    z=t[1:]
    a=shift(dev,D)-dev.ib[k]
    return [price(z)]*2+[price(z+[(-1,-1,a),(-2,-1,1),(-1,-2,1)])]*2''')])
    pw.four=altered(pw.four,[
        ('    return dict(index=ID[(15,)],','    q=extra_four(dev,a)\n    return dict(shift_raw=q,shift_modified=q,index=ID[(15,)],')],dict(extra_four=extra_four))
    pw.main=altered(pw.main,[
        ('''                write('pair',z)''','''                p=prices(extra_price(dev,get(m,a+2),get(n,a),a,m,n))
                if 'shift_raw' in z:
                    assert all(x<=y for x,y in zip(z['shift_raw'],p)),(m,n,a,z,p)
                else:z.update(shift_raw=p,shift_modified=p)
                write('pair',z)''')],dict(extra_price=alt))

def install_special():
    sp.capture=altered(sp.capture,[
        ('    out=[]','    out=[]\n    sh1=[]\n    sh2=[]'),
        ('        out.append([m,*r])','''        out.append([m,*r])
        x,y=[(*dev.leaf(m,0,a),L) for a in (None,-1)]
        sh1.append([m,r[0],compress(dev,add(x,y,shift(dev,L)),L,V)])'''),
        ('        y=run(-2)','''        y=run(-2)
        y2=add(run(None),y,dev.ib[a+2])
        sh2.append([m,n,a,compress(dev,y2,[ext[q] for q in y[3]],V)])'''),
        ('    return b','''    u=[maxes[0],max(x[-1] for x in sh1),2.**-20,max(x[-1] for x in sh2)]
    note('shifted scalar bridge O,D,C,link',u)
    b.update(shift_singles=sh1,shift_links=sh2,shift_special=u,shift_centers=[1<<40]*4)
    return b''')])

def install_pack():
    # Require the shifted entries, including the supplementary bridge charges.
    pk.main=altered(pk.main,[
        ("            if z['name']=='group':","""            z.update(raw=z['shift_raw'],modified=z['shift_modified'])
            if z['name']=='group':"""),
        ("    ins=columns0(args.ordinary,args.native)","""    sp.update(special=sp['shift_special'],centers=sp['shift_centers'])
    ins=columns0(args.ordinary,args.native)"""),
        ('name=k,special=',"name=k,shifted=True,special=")])

def check():
    for f in (install_group,install_pair,install_special,install_pack):f()
    note('installed optional mark tables')

def main():
    target=sys.argv.pop(1)
    if target=='syntax':
        check()
        return
    module,setup=dict(groups=(gr,install_group),pairwise=(pw,install_pair),special=(sp,install_special),pack=(pk,install_pack))[target]
    setup()
    text=inspect.getsource(module)
    script=text[text.index("if __name__=='__main__':"):]
    e=vars(module).copy()
    e['__name__']='__main__'
    exec(compile(script,target+'-plus','exec'),e)
if __name__=='__main__':main()
