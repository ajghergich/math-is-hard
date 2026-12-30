"""Charge each marked row by an exponential factor per block.

Without --transfer this checks only the exact local prices.
"""
import sys
if sys.argv[1]=='Y':from rotcaps import *
else:from caps import *
from hashlib import sha256
from argparse import ArgumentParser
from math import factorial
import sys
def sha(path):
    return sha256(path.read_bytes()).hexdigest()
def require_source():
    doc=json.loads((R/'g20/best6.json').read_text())
    folder=R/'methods/highrank/d20/runs/d20/g20/patched'
    assert __debug__ and sha(source)=='8bc7f1c80bfcecf55df01d912b3cf7b36926af406b7e67de7a11ea925d8dcfd8'
    assert sha(R/'g20/best6.json')=='f41ee852609234e2be718aed89cb5aa55cd21074af3da6d49cc1c34f0755d41a'
    for path in [folder/'minimum-fit.json',folder/'minimum-meta.json',R/'g20/row1.json']:
        assert doc['inputs'][str(path.relative_to(R))]==sha(path)
    meta=json.loads((folder/'minimum-meta.json').read_text())
    assert meta['state']==doc['state'] and meta['native']==False and doc['g']==meta['g']=='3389/5000'
    assert len(allowed)==158 and len(ports)==593
    assert [F(str(x))*F(100001,100000)+F(1,10**12) for x in meta['special'][:4]]==[a0,d0,center,l0]
def exact_prices(k):
    assert type(k)==int and k>=200
    weights={}
    for i in allowed:
        t,m=names[i]
        weights[i]=50 if t==4 and internal[i]>15*normal[i] else 7 if 15 in m else 2 if t>=2 else 1
    vals=[F(0)]*440
    seen=0
    for h,i,j,p,q,d in contacts():
        assert h>=0
        s=h*weights[i]/(weights[i]+weights[j])
        vals[p]=max(vals[p],s)
        vals[q]=max(vals[q],h-s)
        seen+=1
    assert seen==24592
    require=lambda x:all(x[p]+x[q]>=h for h,i,j,p,q,d in contacts())
    assert require(vals) and not require([F(0)]*440)
    extra={}
    caps={}
    for i in allowed:
        v=sum(vals[p] for p in aff[i])+F(internal[i],normal[i])
        assert 0<v<16*k
        extra[i]=(16*k/(16*k-v))**16
        caps[i]=F(isqrt(prod(ord0[i])-1)+1,U if names[i][0]==2 else S)*extra[i] if i<N else a0*extra[i]
        assert 0<caps[i]<1
    sg={m:up(caps[i]*2**18) for m,i in singles.items()}
    pr={(m,n):up(caps[489+i]*2**18) for i,(m,n,d) in enumerate(link) if d==(sys.argv[1]=='Y')}
    sq={m:caps[i] for i,(t,m) in enumerate(names) if i in allowed and t==4}
    sp=F(up(max(caps[i] for i in allowed if i>=N)*10**8),10**8)
    assert len(sg)==11 and len(pr)==49 and len(sq)==92
    assert F(1,10)<sp<F(15,100) and F(sg[10],2**18)-sp>F(7,100)
    assert max([*sg.values(),*pr.values()])<2**18
    return sg,pr,sq,sp
def build(k,bottom):
    require_source()
    sg,pr,sq,sp=exact_prices(k)
    if sys.argv[1]=='Y':
        f=lambda m:(m>>1)|((m&1)<<3)
        sg={f(m):v for m,v in sg.items()}
        pr={(f(x),f(y)):v for (x,y),v in pr.items()}
        sq={tuple(map(f,m[1:]+m[:1])):v for m,v in sq.items()}
    raw=code[code.index('def bands('):code.index('"""Check the physical bond coefficients')]
    start=raw.index('  S0=2**60')
    end=raw.index('  one=lambda',start)
    raw=raw[:start]+'  D=2**18\n  flip=lambda x:x&5|(x&2)<<2|(x&8)>>2\n  si=SG\n  P=PR\n'+raw[end:]
    start=raw.index('      den=F(two(')
    end=raw.index('    f=j,p,r',start)
    raw=raw[:start]+'''      den=F(two(x,y))*F(two(p,r))
      for key in ((x,y,r,p),tuple(map(flip,(p,r,y,x)))):
        q=max(q,up(10**5*SQ[key]/den))
'''+raw[end:]
    # Reuse the G20 band modifications after local rate preparation.
    text=(R/'g20/band.py').read_text()
    text=text[text.index('    check="""'):text.index('    h=dict(note=note')]
    for pair in ["('tilt=F(51,50)','tilt=TILT',1),"]:
        assert text.count(pair)==1
        text=text.replace(pair,'')
    ns={}
    exec('def apply(text):\n'+text+'    return text\n',ns)
    raw=ns['apply'](raw)
    assert 7<=bottom<=16
    for old,new in [
        ('schedule=[38, 37, 36, 34, 32, 29, 26, 22, 19, 17, 15, 13]','schedule=[46,46,46,46,46,46,46,42,38,32,28,24]'),
        ('positions=(0,14)',f'positions=(0,{args.side-2})'),
        ('if m>=8:',f'if 2*m>={bottom}:'),
        ('if m==8 and v is last:continue',f'if 2*m-1<{bottom} and v is last:continue'),
        ('    last=x;p0=p;err=newerr','    print("step",m,"partial",total*1.e9,"residual",newerr,"norm",p)\n    last=x;p0=p;err=newerr')]:
        assert raw.count(old)==1
        raw=raw.replace(old,new)
    print('interval',args.axis,args.side,args.max,'height',bottom)
    env=dict(SG=sg,PR=pr,SQ=sq,SPECIAL=sp,WIDTH=args.max,QUICK=False,up=up,note=print)
    exec(raw,env)
    print('weighted k',k,'scalar',sp,'band code',sha256(raw.encode()).hexdigest())
    print('PASS 158 block budgets, 24592 contacts, zero rejected, price ranges')
    return env['bands']
def run(args):
    for bottom in args.bottom:
        k=args.k
        fn=build(k,bottom)
        if not args.transfer:continue
        q=fn(rows)
        # 0.368 > 1/e. Use lo[1] > 1 and eta < 1 for all interiors.
        assert sum(F(1,factorial(j)) for j in range(8))>F(1000,368)
        charge=10**6*k*F(368,1000)*q
        print('k, tilted band, marked interior per million',k,str(q),str(charge),float(charge))
if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('axis',choices=['X','Y'])
    p.add_argument('side',type=int)
    p.add_argument('max',type=int)
    p.add_argument('k',type=int)
    p.add_argument('bottom',nargs='+',type=int)
    p.add_argument('--transfer',action='store_true')
    args=p.parse_args()
    assert 7<=args.side<=args.max<=22
    run(args)
