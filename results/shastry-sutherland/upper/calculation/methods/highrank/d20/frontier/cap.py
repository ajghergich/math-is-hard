"""Add admissible path prices to the two strip recurrences."""
from probe import *
from paths import *
import math,inspect
from fractions import Fraction as Q
def fallback(d,rows):
    scale=1<<60
    unit={x[3]:[Q(u,scale) for u in x[-4:]] for x in rows if x[0]=='GROUP' and x[2]==1}
    link={tuple(x[1:4]):[Q(u,scale) for u in x[6:8]] for x in rows if x[0]=='PAIR'}
    out=[0]*4
    ms=masks(d)
    for s in range(2):
        O=[unit[m][s] for m in ms]
        a=math.prod(O)
        b=sum(a*unit[m][s+2]/o for m,o in zip(ms,O))
        for j,k in enumerate(d[1:-1]):
            i,m=ms[j:j+2]
            seam=link[i,m,k-2] if k>=2 else link[m,i,k]
            b+=a*seam[s]/(O[j]*O[j+1])
        out[s]=math.ceil(a*scale)
        out[s+2]=math.ceil(b*scale)
    return out
def add(tab,e,rows,prices,limit,mode='raw'):
    lookup={}
    values=tab[0].tolist()
    assert len(values)==588
    assert mode in ('raw','twirl','ideal')
    known={}
    for line in prices:
        d=tuple(line[0])
        assert valid(d) and d not in known and len(line)==7 and min(line[1:])>0
        known[d]=line[1:]
    for n in range(3,limit+1):
        lookup[n]=np.zeros(4**(n+1),np.int32)
        for d in words(n):
            b=known[d]
            val=b[:4]
            if mode=='twirl':val[2:]=map(min,b[2:4],b[4:])
            for s in range(2):
                if not profile(d,s):
                    old=fallback(d,rows)
                    val[s],val[s+2]=old[s],old[s+2]
            assert 0<max(val[:2])<1<<60
            idx=code(d)
            assert lookup[n][idx]==0
            lookup[n][idx]=len(values)
            values.append([e['encode_path'](q) for q in val] if mode!='ideal' else [-55*8192]*4)
    assert len(values)<65536
    e['paths']=lookup
    e['forbidden']=np.zeros(len(values),bool)
    return (np.array(values,np.int32),)+tab[1:]
STEPS=np.array([0,0,1,0,2,0,0,0,3,0,0,0,0,0,0,0],np.int32)
def find(paths,v,a,b,d,ed):
    if not paths:return
    lo=np.bitwise_count(v)==2
    q=lo[a]&lo[b]
    if not q.any():return
    z=np.column_stack([np.r_[a[q],b[q]],np.r_[b[q],a[q]]])
    k=np.r_[d[q]+2,d[q]]
    left=STEPS[v[z[:,0]]^(1<<k)]
    key=(left^2)*4+k
    right=STEPS[v[z[:,1]]^(1<<(k^2))]
    for size,ids in paths.items():
        edge=ed[z[:,-1],right]
        assert edge.min()>=0
        t=np.where(right>=2,b[edge],a[edge])
        keep=lo[t]
        if not keep.any():return
        key=(4*key+right)[keep]
        z=np.column_stack([z[keep],t[keep]])
        left=left[keep]
        right=STEPS[v[t[keep]]^(1<<(right[keep]^2))]
        idx=ids[4*key+right]
        q=idx>0
        if not q.any():continue
        x=z[q]
        assert x.shape[1]==size
        j=np.arange(len(x),dtype=np.int32).repeat(2)
        f0=np.column_stack([left[q],right[q]]).ravel()
        edge=ed[x[:,[0,-1]].ravel(),f0]
        assert edge.min()>=0
        yield x,idx[q],j,edge,f0
def labels(idx,a,N,whole,P,h,w,tr,n):
    assert h<30 and w<30 and idx.min()>0 and idx.max()<65536
    origin=np.concatenate([np.arange(N,dtype=np.int32),a]+[z[:,0] for z,_,_,_ in whole])
    x=P%(w+2);y=P//(w+2)%(h+2)
    if tr:x,y=y,x
    base=1024*(np.arange(N,dtype=np.int64)//n)+x+32*y
    return 65536*base[origin]+idx
def widen(t):
    def rep(a,b):
        nonlocal t
        assert t.count(a)==1,a
        t=t.replace(a,b)
    rep('  global portlogs','  global encode_path\n  encode_path=encode\n  global portlogs')
    rep('  tiles=np.concatenate(typ)','''  standard=len(whole)
  for z,u,j,edges,direc in finder(paths,v,a,b,d,ed):
    tid.append(u)
    T=np.sum(bit[z],1,dtype=np.int32)
    assert np.all(np.bitwise_count(T)==z.shape[1])
    typ.append(T)
    first.append(z.min(1))
    big.append((z,j[direc>=2],edges[direc>=2]))
    whole.append((z,j,edges,direc))
  tiles=np.concatenate(typ)''')
    rep('extensions(original,seam,ed,whole,tiles','extensions(standard,original,seam,ed,whole,tiles')
    return t
def engine():
    xs=inspect.getsource(f.cuts.extensions)
    xs=xs.replace('def extensions(marked','def extensions(standard,marked')
    xs=xs.replace('    for z,j,e,f in big:','    for seq,(z,j,e,f) in enumerate(big):',1)
    xs=xs.replace('        if o==4:','        if seq>=standard:continue\n        if o==4:')
    extra=dict(vars(f.cuts))
    exec(xs,extra)
    def modify(src):
        assert src.count('compile(prepare+t,')==1
        return src.replace('compile(prepare+t,','compile(widen(prepare+t),')
    main=inspect.getsource(f.engine)
    main=main.replace('source=inspect.getsource(cuts.enhance)','source=modify(inspect.getsource(cuts.enhance))')
    main=main.replace('env.update(merge=merge,labels=labels)','env.update(merge=merge,labels=labels,widen=widen)')
    env=dict(vars(f),modify=modify,labels=labels,widen=widen)
    exec(main,env)
    e=env['engine'](c)
    e.update(extensions=extra['extensions'],finder=find)
    return e
def initialize(file,limit,mode):
    e=engine()
    rows=f.choose(f.st.read(f.st.ref('g20','patched')))
    c.witness(rows,e['fin_data']())
    tab=e['fin_prepare'](rows)
    assert not e['forbidden'].any()
    assert f.sha(H/'cfinal1.json')=='e5faca69329672b8398503377a5b867e7050afc8ba757f94ac0554307dc645ed'
    prices=[json.loads(s) for s in file.read_text().splitlines()]
    tab=add(tab,e,rows,prices,limit,mode)
    c.note('measured path file',f.sha(file),'mode',mode,'length',limit,'rows',len(tab[0]))
    return e,rows,tab,f.st.read(H/'cfinal1.json')
