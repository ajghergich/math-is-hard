"""Change internal edge directions while preserving the required external flattening."""
from pathlib import Path
from types import FunctionType
from functools import lru_cache
import inspect,sys,math
from mix import S,DIR,BAD,ROOT,HARD
import mix,recombine,patch_rows
def arithmetic(V,E,ext,frag,edges,ports,result,closed):
    N=len(V)
    total=(1<<N)-1
    scale=S**(N-1)
    def up(x):
        assert type(x)==int and x>0
        return (x+scale-1)//scale
    def lower(t,key,value):
        if key not in t or value<t[key]:t[key]=value
    def mask(f):return sum(1<<i for i in f)
    masks={f:mask(f) for f in frag}
    # An incidence records site, leg and the bit of the other endpoint.
    border={}
    for f in frag:
        cross=[(i,d,0) for i,d in ext if i in f]
        for i,j,d in E:
            if i in f and j not in f:cross.append((i,d,1<<j))
            elif j in f and i not in f:cross.append((j,d^2,1<<i))
        border[f]=cross
    for s,side in enumerate(DIR):
        def permits(done,f,k,drop=None):
            signs=[]
            for i,d,bit in border[f]:
                if (i,d)==drop:continue
                incoming=(bool(done&bit) if bit else d in side)
                signs.append((incoming,d in DIR[k]))
            # A profile with a scalar source or sink bounds the Frobenius norm.
            return len({b for a,b in signs})<=1 or len({a^b for a,b in signs})<=1
        # Prefix and suffix prices use denominator S per site. The actual
        # fragments inside the prefix and suffix need not be the same for
        # two different marked contributions.
        trans=[[] for _ in range(total+1)]
        back={total:1}
        for done in reversed(range(total)):
            for f,m in masks.items():
                if done&m:continue
                nxt=done|m
                if nxt not in back:continue
                ratio=S**(len(f)-1)
                idx=[k for k in (0,1) if permits(done,f,k)]
                cost=ratio*min(frag[f][0][k] for k in idx) if idx else None
                trans[done].append((f,nxt,idx,cost,ratio))
                if cost:lower(back,done,cost*back[nxt])
        result['ordinary'].append(up(back[0]))
        if closed is not None:continue
        fore={0:1}
        seams=({},{});inner=({},{});expose={}
        for done in range(total):
            if done not in fore:continue
            for f,nxt,ids,cost,ratio in trans[done]:
                if cost:lower(fore,nxt,fore[done]*cost)
                coef=fore[done]*ratio*back[nxt]
                unit,obj,p=frag[f]
                for k in ids:
                    for mode,ch in enumerate(('raw','modified')):
                        val=obj[ch]
                        if f in edges:lower(seams[mode],f,val[k]*coef)
                        lower(inner[mode],f,val[k+2*(f in edges)]*coef)
                for slot,v in p.items():
                    if slot not in ports:continue
                    for k in (0,1):
                        if permits(done,f,k,slot):lower(expose,(slot,0),v[k]*coef)
                        if k not in ids:continue
                        for j in range(2,10,2):
                            if v[j+k]!=BAD:lower(expose,(slot,j),v[j+k]*coef)
        assert fore[total]==back[0]
        for mode,ch in enumerate(('raw','modified')):
            seam=seams[mode]
            assert set(seam)==set(edges)
            # A set partition is only an additive decomposition. Each
            # summand has its own acyclic schedule in the preceding table.
            fees={masks[f]:w-sum(v for e,v in seam.items() if e<=f) for f,w in inner[mode].items()}
            @lru_cache(None)
            def best(rem):
                if not rem:return 0
                root=rem&-rem
                return min(value+best(rem^m) for m,value in fees.items() if m&root and (rem&m)==m)
            result[ch].append(up(best(total)+sum(seam.values())))
        for slot,w in ports.items():
            for j in range(0,10,2):
                val=expose.get((slot,j))
                sing=frag[frozenset((slot[0],))][2][slot][j+s]
                assert bool(val)==(sing!=BAD)
                if val:
                    w[3+j+s]=up(val)
                    assert 0<w[3+j+s]<BAD
    if closed is not None:return result['ordinary']
    result['ports']=list(ports.values())
    return result

def generalized():
    src=inspect.getsource(mix.group).split('    def dag(')[0]
    text=inspect.getsource(mix.group)
    src+=text[text.index('    result=dict('):text.index('    for s,side in enumerate(DIR):')]
    src=src[:src.index('    def partitions(')]+src[src.index('    result=dict('):]
    src=src.replace('def group(idx,records,links,O,stamp):','def group(idx,records,links,O,stamp,closed=None):')
    src=src.replace('assert kind in (4,6,7)','assert kind in (4,5,6,7)\n    if closed is not None:ms=tuple(closed)')
    src=src.replace('assert len(ext) in (2,3)','assert len(ext) in (1,2,3) if closed is None else not ext')
    src=src.replace('v=[0,0] if lower[a].bit_count()==1 else INDEX[tuple(lower)]','''if lower[a].bit_count()==1:v=[0,0]
        elif tuple(lower) in INDEX:v=INDEX[tuple(lower)]
        else:
            assert len(ext)==1 and kind in (4,6,7)
            v=group(idx,records,links,O,stamp,lower)''')
    src+='    return arithmetic(V,E,ext,frag,edges,ports,result,closed)\n'
    env=dict(vars(mix),arithmetic=arithmetic)
    exec(compile(src,'oriented#geometry','exec'),env)
    return env['group']

def demo_j15():
    import demo
    original=mix.assemble
    assembly=FunctionType(original.__code__,dict(original.__globals__,group=generalized()))
    p=demo.preview
    run=FunctionType(p.__code__,dict(p.__globals__,assemble=assembly))
    run(15,'j15',ROOT/'oriented-j15')
    import hybrid as h
    base,coarse,_=h.inputs()
    new=h.read(ROOT/'oriented-j15/minimum-fit.json')
    limit=14
    e=h.c.environment()
    cases=[(n,M,tr) for t in (11,limit) for w in range(2,(t-2)//2+1) for n,M in e['fin_graphs'](w,t) for tr in range(1+(w!=M.shape[1]))]
    ref=h.read(h.J/'fin1.json')
    paid=h.read(h.PUSH/'small/higher/j-pay125.json')
    old,newbase=[],[]
    for a,b in zip(coarse,new):
        if a[0]=='GROUP':
            old.extend(a[-4:]);newbase.extend(b[-4:])
        elif a[0]=='PORT':
            old.extend(a[-12:]);newbase.extend(b[-12:])
    assert all(x>=y for x,y in zip(old,newbase))
    print('entries strictly improved',sum(x>y for x,y in zip(old,newbase)),'of',len(old))
    for name,data in [('oriented',new),('oriented with ordinary and response',h.splice(base,new,HARD,'OR'))]:
        h.evaluate(data,e,cases,ref,paid,limit,name)
if __name__=='__main__':
    if sys.argv[1:]==['--static']:
        generalized()
        print('compiled oriented assembly')
        raise SystemExit
    if sys.argv[1:]==['--demo']:
        demo_j15();raise SystemExit
    x=patch_rows.args()
    path=ROOT/'runs/d20'/x.label
    gauge=ROOT.parents[2]/'ordinary/d20'/x.label
    meta,O=mix.ordinary(gauge,path/'ordinary-manifest.json',gauge/x.caps)
    assert meta['js']=='01110210'
    recombine.generalized=generalized
    rows=patch_rows.combine(path,meta,O,x.measured,x.pairs,x.partial)
    mix.emit(path/x.out,rows)
