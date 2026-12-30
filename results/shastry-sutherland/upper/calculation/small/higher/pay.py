"""Check direct logs. Export exact absolute prices for the requested IDs."""
from pathlib import Path
from fractions import Fraction as F
from copy import deepcopy
from collections import Counter
import sys,math,json,argparse
import run
from run import chart,graph,bind,meta,refs,BASE,SMALL,R,SPECS,sha,vr
if not __debug__:raise RuntimeError('enable assertions')

def observed(path):
    lines=path.read_text().splitlines()
    assert [s for s in lines if s.startswith('exit ')]==['exit 0'],'missing successful exit'
    assert not any('Traceback' in s for s in lines)
    def bad(v):raise ValueError('nonfinite '+v)
    return [json.loads(s,object_pairs_hook=chart.unique,parse_float=F,parse_constant=bad)
            for s in lines if s.startswith('{"event":')]

def keydata():
    p=R.parent/'test6785/lead/near-edges.json'
    assert sha(p)=='30331524b0374ad6400cc7d5e0efc2749836e4027ceecc113d4ac5ea3b140aaa'
    out=[]
    for edges in chart.read(p):
        key=tuple(sorted(map(tuple,edges)))
        n=len(coords(key))
        if len(key)>=n+2:out.append(key)
    out.sort()
    assert len(out)==len(set(out))==513
    assert graph.digest(out)==graph.KEYID=='a6f93c204c3e6feb4c5888fb3d7428f0e13e89485fa9f04678a936230aef9bfc'
    return out

def coords(key):
    seen=set()
    for x,y,t in key:
        assert type(x)==type(y)==type(t)==int and min(x,y)>=0 and t in (2,3)
        seen.add((x,y));seen.add((x+int(t==2),y+int(t==3)))
    return seen

def endpoints(row,key,method):
    n=len(coords(key))
    assert type(row['n'])==type(row['k'])==int and (row['n'],row['k'])==(n,len(key)-n+1),'incidence'
    assert row['key']==graph.digest(key) and row['method']==method,'geometry'
    assert len(row['dyadic'])==4
    vals=[]
    for txt in row['dyadic']:
        x=float.fromhex(txt)
        assert math.isfinite(x) and x.hex()==txt
        vals.append(F.from_float(x))
    w,r,d,h=vals
    assert min(r,h)>=0,'radius'
    return (w-r,w+r,d-h,d+h)

def intersection(a,b):
    l,u,x,y=max(a[0],b[0]),min(a[1],b[1]),max(a[2],b[2]),min(a[3],b[3])
    assert l<=u and x<=y,'empty intersection'
    return l,u,x,y

def guards(s,dim):
    lim={'input':100,'proposal':10**6,'factor':2**30,'difference':3*10**14,
         'rows':1+sum(v*v for v in dim),'columns':max(dim)+1}
    assert set(s)==set(lim),'guard list'
    for k,(top,count) in s.items():
        assert isinstance(top,(F,int)) and 0<=top<lim[k] and type(count)==int and count>0,'guard range'
    assert s['rows'][0]==lim['rows']-1 and s['columns'][0]==lim['columns']-1,'dimensions'
    h=s['input'][1]
    p=s['proposal'][1]
    assert 1<=h<=92 and h<=p<=len(dim)*h and s['factor'][1]==6*p,'visits'
    assert all(s[k][1]==p for k in ('difference','rows','columns')),'guard counts'

def context(label):
    _,ch,m=bind(label)
    targets,b,p=refs(label)
    mag=[j-i for j in map(int,m['js']) for i in range(2*j+1)]
    dims=Counter(x-y for x in mag for y in mag)
    dim=[dims[j] for j in range(min(dims),max(dims)+1)]
    assert dim=={'a12':[9,36,54,36,9],'j15':[16,56,81,56,16],
                 'f17':[1,8,30,64,83,64,30,8,1]}[label]
    assert sha(SMALL/'prices.py')=='c47cf6b7ecee64c234c860c38bbf5ab4773e0dbf979bed21deae3150a5153904'
    from prices import geometry
    keys=keydata()
    kinds=list(map(geometry,keys))
    return meta(label),keys,kinds,ch,targets,b,p,dim

def check(rows,ctx):
    expected,keys,kinds,ch,targets,b,p,dim=ctx
    m=expected['frozen']
    request,seed,state,caps,*items,result=rows
    maxrank=12
    if 'boost.py' in request['meta']['program']:
        import boost
        expected=boost.meta(expected['label'])
        maxrank=36
    assert request['event']=='request' and request['meta']==expected,'metadata'
    assert (request['b'],request['up'])==(str(b),str(p)),'deletion'
    ranks=request['ranks']
    assert len(ranks)==len(dim)//2+1 and ranks==sorted(ranks,reverse=True)
    assert all(type(n)==int and 1<=n<=maxrank for n in ranks),'rank'
    ids=request['ids']
    assert ids and len(set(ids))==len(ids) and all(type(i)==int and 0<=i<513 for i in ids),'ids'
    for e,row in [('input',seed),('state',state)]:
        assert row['event']==e and (row['state'],row['source'],row['g'],row['spin'])==(
            m['state_sha256'],m['input_sha256'],m['g'],m['js']),'input identity'
    assert 0<F(state['repair'])==F(ch['tau'])<F(1,10**7)
    assert F(state['tree'])+F(3,2)==F(ch['tree_plus_three_halves'])
    assert caps['event']=='caps' and caps['sectors']==dim,'sectors'
    assert 0<caps['response']<F(499,1000) and 0<caps['open_norm']<7
    assert all(0<caps[k]<70 for k in ('f0','fH','fZ','fP'))
    assert type(request['full'])==bool
    nf=5 if request['full'] else 1
    assert len(items)==nf+len(ids) and result['event']=='result','count'
    for j,(name,key) in enumerate(chart.fixtures()[:nf]):
        row=items[j]
        assert row['event']=='fixture' and row['name']==name
        a=endpoints(row,key,'binary')
        intersection(a,targets[j])
        if j==0:assert a[3]<0 and targets[j][3]<0
    out={};records=[]
    for row,i in zip(items[nf:],ids,strict=True):
        assert row['event']=='graph' and type(row['i'])==int and row['i']==i,'ID order'
        assert kinds[i]==('grid' if i in {3,39} else 'binary')
        if kinds[i]=='grid':guards(row['guards'],dim)
        else:assert row['guards']=={}
        out[i]=endpoints(row,keys[i],kinds[i])
        records.append([i,row['n'],row['k'],row['key'],row['method'],row['dyadic']])
    assert result['count']==len(ids) and result['mask']==hex(sum(1<<i for i in ids)),'mask'
    assert result['digest']==graph.digest(records),'raw rows'
    return out

def prior_a12(boxes,keys):
    known={}
    for path,dig,kind in [
        (SMALL/'underflow/a-grid.log','1ac75d2468c45440cce5ce460db4b8df454a09980fe1ecb26c33eb7943c5c2fc','grid'),
        (SMALL/'variants/a125.log','dad8f9f2dcdc80623fec69d6d7c8bc5e474743026791b4e8debc8df594344721','binary')]:
        assert sha(path)==dig
        for row in observed(path):
            if row['event']=='graph' and row['method']==kind:
                i=row['i']
                known[i]=endpoints(row,keys[i],kind)
    assert set(known)==set(chart.fixed_ids())
    for i,z in boxes.items():
        if i in known:intersection(z,known[i])
    print('PASS earlier A12 guarded and binary overlap',sorted(set(boxes)&set(known)))

def prices(boxes,ctx):
    _,keys,_,_,_,b,p,_=ctx
    out={}
    for i,(l,u,x,y) in sorted(boxes.items()):
        n=len(coords(keys[i]))
        out[str(i)]=[str(n*max(-l,u)*b**(n-1)),str(max(-x,y)*b**n)]
    return out

def verify(pay,boxes,ctx):
    _,keys,_,_,_,b,p,_=ctx
    assert set(pay)==set(map(str,boxes)),'price IDs'
    for i,(l,u,x,y) in boxes.items():
        n=graph.make(keys[i])[0]
        root=F(n)*(abs((l+u)/2)+(u-l)/2)*b**(n-1)
        energy=(abs((x+y)/2)+(y-x)/2)*b**n
        assert pay[str(i)]==[str(root),str(energy)],'price'

def controls(rows,ctx):
    good=check(rows,ctx)
    for reason in ['metadata','input identity','deletion','geometry','count','ID order','raw rows','mask','empty intersection','price']:
        c=deepcopy(rows)
        if reason=='metadata':c[0]['meta']['frozen']['g']='1/2'
        if reason=='input identity':c[2]['source']='0'*64
        if reason=='deletion':c[0]['up']='0'
        if reason=='geometry':c[-2]['key']='0'*64
        if reason=='count':c.pop(-2)
        if reason=='ID order':c[-2]['i']=(c[-2]['i']+1)%513
        if reason=='raw rows':c[-2]['dyadic'][2]=float(1).hex()
        if reason=='mask':c[-1]['mask']='0x0'
        if reason=='empty intersection':c[4]['dyadic'][2]=float(1).hex()
        try:
            if reason=='price':
                u=prices(good,ctx)
                k=next(iter(u))
                u[k][1]=str(F(u[k][1])-F(1,10**15))
                verify(u,good,ctx)
            else:check(c,ctx)
        except AssertionError as e:assert str(e)==reason,(reason,str(e))
        else:raise ValueError('accepted '+reason)
    if set(good)&{3,39}:
        c=deepcopy(rows)
        next(z for z in c if z.get('method')=='grid')['guards']['proposal'][0]=10**6
        try:check(c,ctx)
        except AssertionError as e:assert str(e)=='guard range'
        else:raise ValueError('accepted oversized proposal')
    print('PASS changed inputs, geometry, order, count, content, mask, square, guarded proposals when used and understated price')

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('label',choices=SPECS)
    p.add_argument('logs',type=Path,nargs='+')
    p.add_argument('--check',action='store_true')
    p.add_argument('--ids',type=int,nargs='+')
    p.add_argument('--intersect',action='store_true')
    p.add_argument('--save',type=Path)
    p.add_argument('--finite',type=Path)
    p.add_argument('--table',type=Path)
    args=p.parse_args()
    ctx=context(args.label)
    expected,keys,kinds,ch,targets,b,p,dim=ctx
    print('input',expected['frozen']['state_sha256'],'b',b,'up',p)
    raw={}
    for log in args.logs:
        records=observed(log)
        z=check(records,ctx)
        if args.check:controls(records,ctx)
        print(log.name,sha(log),'count',len(z),'ranks',records[0]['ranks'])
        for i,box in z.items():
            if i in raw:
                assert args.intersect,'duplicate ID across logs'
                box=intersection(raw[i],box)
            raw[i]=box
    if args.label=='a12':prior_a12(raw,keys)
    if args.ids:
        assert len(set(args.ids))==len(args.ids) and set(args.ids)<=set(raw)
        raw={i:raw[i] for i in sorted(args.ids)}
    pay=prices(raw,ctx)
    verify(pay,raw,ctx)
    out={int(i):(F(u),F(u),F(v)) for i,(u,v) in pay.items()}
    for i in sorted(out):
        if i in (3,39) or len(out)<=10:print('direct µ',i,vr.micros(out[i][0]),vr.micros(out[i][2]))
    vr.summary(out,{},False)
    if args.finite or args.table:
        assert args.finite and args.table
        print('finite',sha(args.finite),'table',sha(args.table))
        group=vr.finite(args.label,expected['frozen'],args.finite,keys,b,args.table)
        vr.summary(out,group,False)
    if args.save:
        with args.save.open('x') as f:json.dump(pay,f,separators=(',',':'))
        verify(chart.read(args.save),raw,ctx)
        print('saved',args.save,sha(args.save))
if __name__=='__main__':main()
