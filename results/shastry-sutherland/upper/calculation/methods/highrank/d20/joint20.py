"""Retain raw endpoint matrices for a signed closure during four direct group calls."""
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter,defaultdict
import sys,re,math,json,hashlib,gc,time,argparse
from build20 import ROOT,generate
from stream_groups import streamed
if not __debug__:raise RuntimeError('enable assertions')
TARGET={196:304,89:73,14:51,164:59}
S=(( -1,0),(0,-1),(1,0),(0,1))
def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def near(pt,d):
    x,y=pt;u,v=S[d];return (x+u,y+v)
def wire(p,d):return (p,d) if d>=2 else (near(p,d),d^2)
def dirs(m):return [d for d in range(4) if m>>d&1]
def key(pts,ms):
    x=min(u for u,v in pts);y=min(v for u,v in pts)
    e=Counter(wire(p,d) for p,m in zip(pts,ms) for d in dirs(m))
    assert len(set(pts))==len(pts)==len(ms) and set(e.values())=={2}
    return tuple(sorted((i-x,j-y,d) for (i,j),d in e))
def frame(G,i):
    _,t,m=G.SCHEMA[i]
    c=tuple(G.geometry(t,m))
    ports=sorted((p,d) for p,u in zip(c,m) for d in dirs(u) if near(p,d) not in c)
    assert len(ports)==2 and ports[0][1]==ports[1][1]
    ends=[near(p,d) for p,d in ports]
    x,y=ends[0];dx,dy=ends[-1]
    n=1+abs(x-dx)+abs(y-dy)
    assert n in (2,3)
    v=[(x+j*((dx-x)//(n-1)),y+j*((dy-y)//(n-1))) for j in range(n)]
    a=[sum(1<<d for d in range(4) if near(p,d) in v or (p in ends and d==ports[0][1]^2)) for p in v]
    assert all(z.bit_count()==2 for z in a)
    return c,m,ports,v,a,key(c+tuple(v),tuple(m)+tuple(a))
def layouts():
    path=ROOT.parents[3]/'test6785/lead/near-edges.json'
    assert digest(path)=='30331524b0374ad6400cc7d5e0efc2749836e4027ceecc113d4ac5ea3b140aaa'
    keys=[]
    for item in json.loads(path.read_text()):
        u=set(v for x,y,d in item for v in ((x,y),near((x,y),d)))
        if len(item)>=len(u)+2:keys.append(tuple(sorted(map(tuple,item))))
    keys.sort()
    assert hashlib.sha256(json.dumps(keys,separators=(',',':')).encode()).hexdigest()=='a6f93c204c3e6feb4c5888fb3d7428f0e13e89485fa9f04678a936230aef9bfc'
    return keys
def controls(G):
    ids=[]
    for i,t,m in G.SCHEMA:
        if t!=4:continue
        c=G.geometry(t,m)
        ports=[d for p,u in zip(c,m) for d in dirs(u) if near(p,d) not in c]
        if len(ports)==2 and ports[0]==ports[1] and all(z.bit_count()<4 for z in m):ids.append(i)
    assert len(ids)==4
    return ids
def static():
    from types import SimpleNamespace
    import closed
    rows=closed.read(closed.ref('g20','patched'))
    G=SimpleNamespace(SCHEMA=[(v[0],v[1],tuple(v[2:-4])) for tag,*v in rows if tag=='GROUP'],geometry=closed.shape)
    keys=layouts()
    for i in controls(G)+list(TARGET):
        c,m,ports,v,a,k=frame(G,i)
        print('frame',i,'endpoints',ports,'tail',v,a,'small id',keys.index(k) if i in TARGET else 'theta6')
        if i in TARGET:assert keys.index(k)==TARGET[i]
def dot(x,y):
    X,f,r,L=x;Y,g,s,M=y
    assert len(L)==len(M)==2 and set(L)==set(M)
    assert 0<=f<10 and 0<=g<10 and 0<r<.01 and 0<s<.01
    values=[]
    perm=[M.index(k) for k in L]
    used=0
    for a,u in X.items():
        b=tuple(-a[L.index(q)] for q in M)
        if b not in Y:continue
        v=Y[b].transpose(perm)
        assert u.shape==v.shape and u.size<=116**2
        values.append(float(np.vdot(u,v)))
        used+=u.size
    assert used<=400**2 and len(values)<=9
    value=math.fsum(values)
    radius=1.00001*(f*s+g*r+r*s+f*g*2e-10)+1e-20
    return value,radius
def capture(G,dev,i):
    c,m,ports,v,a,k=frame(G,i)
    orig=dev.group;packet={};selected=[]
    def track(inc,ms,ext):
        run=orig(inc,ms,ext)
        if tuple(ms)!=tuple(m):return run
        assert not selected and ext
        selected.append(run)
        def cache(tag):
            item=run(tag)
            assert tag not in packet and len(item[3])==2
            packet[tag]=item
            return item
        return cache
    dev.group=track
    try:row=G.occurrence(dev,i)
    finally:dev.group=orig
    expected={None,-1}|{(wire(p,d),l) for p,d in ports for l,r,q in dev.contact(d)}
    assert set(packet)==expected and len(packet)==6
    return row,packet
def evaluate(G,dev,i,A):
    c,m,ports,v,a,k=frame(G,i)
    def run(c,m):
        return dev.group([list(U) for _,U,_ in G.network(c,m)],tuple(m),True)
    arc=run(v,a)
    B={None:arc(None),-1:arc(-1)}
    w=dot(A[None],B[None])
    terms=[]
    def add(tag,z,coeff=1.,uncertainty=0.):
        x,r=z
        terms.append([tag,x,r,float(coeff),uncertainty])
    add('base',dot(A[-1],B[None]))
    add('tail',dot(A[None],B[-1]))
    for n,(p,d) in enumerate(ports):
        q=wire(p,d)
        assert q in A[None][3] and q in B[None][3]
        short=list(m);short[c.index(p)]^=1<<d
        assert short[c.index(p)].bit_count()==2
        # The vacuum port of the base deletes one side. The other wire stays.
        X,f,r,L=run(c,short)(None)
        assert len(L)==1 and set(L+[q])==set(A[None][3])
        dummy={(0,)+h:np.expand_dims(u,0) for h,u in X.items()}
        P=dummy,f,r,[q]+L
        add('center'+str(n),w,-float(dev.ib[d]),1e-9)
        add('vacuum'+str(n),dot(P,arc((q,-4))),-1.)
        # At a two-legged endpoint of the tail the other vacuum is exactly zero.
        for l,j,t in dev.contact(d):
            if (q,j) not in B:B[q,j]=arc((q,j))
            add('spin%d.%d.%d'%(n,l,j),dot(A[q,l],B[q,j]),float(t),1e-14)
    assert len(terms)==12
    def dyadic(t):return Q.from_float(float(t))
    center=sum(dyadic(x)*dyadic(t) for _,x,r,t,e in terms)
    radius=sum(dyadic(r)*(abs(dyadic(t))+dyadic(e))+abs(dyadic(x))*dyadic(e) for _,x,r,t,e in terms)
    return dict(index=i,shape=k,ordinary=list(map(str,map(dyadic,w))),derivative=[str(center),str(radius)],terms=terms)
def compare(G,dev):
    src=G.HERE/'branches.jsonl'
    head,*records=map(json.loads,src.read_text().splitlines())
    assert head['state_sha256']==G.og.STATE and head['g']==str(G.og.G)
    prior={}
    for z in records:
        if z['vertices']==6:prior[key(list(map(tuple,z['sites'])),z['masks'])]=z
    assert len(prior)==2
    for i in controls(G):
        row,A=capture(G,dev,i)
        x=evaluate(G,dev,i,A)
        old=prior[x['shape']]
        for field,j in [('ordinary',0),('derivative',2)]:
            v,r=map(Q,x[field]);y,s=map(Q,old['raw'][j:j+2])
            assert abs(v-y)<=r+s and abs(v-y)<Q(1,10**12) and abs(v+y)>r+s
        G.note('theta closure',i,old['index'],'signed controls passed')
        dev.clear()
def main(a):
    generate()
    import binding
    sys.path.insert(0,str(ROOT))
    import kernel
    assert Path(kernel.__file__).resolve()==ROOT/'kernel.py'
    exec(compile(streamed(kernel.source()),'kernel#row_tiles','exec'),vars(kernel))
    import groups as G
    assert Path(G.__file__).resolve()==ROOT/'groups.py' and G.kernel is kernel and G.og is binding.og
    path=G.HERE/(a.prefix+'.jsonl');closure=G.HERE/(a.prefix+'-signed.jsonl')
    assert not path.exists() and not closure.exists() and re.fullmatch('[A-Za-z0-9_-]+',a.prefix)
    dev=G.Runtime(16)
    dev.upgrade=True;dev.tests=defaultdict(list);dev.xpeak=0.;dev.basis=G.og.basis()
    G.crosscheck(dev)
    compare(G,dev)
    if a.controls:return
    keys=layouts()
    ids=list(map(int,a.ids.split(',')))
    assert len(ids)==len(set(ids)) and set(ids)<=set(TARGET)
    with path.open('x') as f,closure.open('x') as o:
        for step,i in enumerate(ids):
            if step and time.monotonic()-T0>=a.seconds:break
            start=time.monotonic()
            row,A=capture(G,dev,i)
            plain=G.summary(dev,'group',row)
            print(json.dumps(plain,separators=(',',':'),allow_nan=False),file=f,flush=True)
            G.note('extra',i,'time',round(time.monotonic()-start,2))
            z=evaluate(G,dev,i,A)
            assert keys[TARGET[i]]==z['shape']
            z.update(case=TARGET[i],state=G.og.STATE,g=str(G.og.G),coeff=plain['coeff'])
            print(json.dumps(z,separators=(',',':'),allow_nan=False),file=o,flush=True)
            w,r=map(Q,z['ordinary']);e,b=map(Q,z['derivative'])
            G.note('signed K4',i,TARGET[i],'time',round(time.monotonic()-start,2),'micro',*(float(v*10**6) for v in (w,r,e,b)))
            del A
            dev.clear();gc.collect()
    G.note('verified delivered prefix',digest(path),digest(closure))
if __name__=='__main__':
    T0=time.monotonic()
    if sys.argv[1:]==['--static']:static();raise SystemExit
    import numpy as np
    parser=argparse.ArgumentParser()
    parser.add_argument('d',type=int,choices=[20])
    parser.add_argument('label',choices=['g20'])
    parser.add_argument('prefix')
    parser.add_argument('--controls',action='store_true')
    parser.add_argument('--seconds',type=int,default=840)
    parser.add_argument('--ids',default='196,89,14,164')
    main(parser.parse_args())
