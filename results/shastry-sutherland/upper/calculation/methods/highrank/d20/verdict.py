"""Check all four G20 closed rows and their union with accepted binary and grid fees."""
import argparse, copy, io
from contextlib import redirect_stdout
from types import SimpleNamespace
from joint_check import H,P,WD,sha,Q,decode,rows,inputs,inspect,checkrun,beta
if not __debug__:raise RuntimeError('enable assertions')
from pathlib import Path
PAY= P/'small/higher/atoms'
IDS={51:14,59:164,73:89,304:196}
EXTRA={80,128,129,162,216,292,315,338,358,359,364,369,398}

def direct(t):
    z=decode(t)
    assert type(z)==dict
    out={}
    for s,v in z.items():
        assert str(int(s))==s and 0<=int(s)<513
        assert type(v)==list and len(v)==2 and all(type(q)==str for q in v)
        a,b=map(Q,v)
        assert min(a,b)>=0 and [str(a),str(b)]==v
        out[int(s)]=[a,b]
    return out

def rejected(fn,*args):
    try:fn(*args)
    except (AssertionError,KeyError,ValueError):return 1
    raise AssertionError('broken control passed')

def allrows():
    assert sha(H/'joint_check.py')=='0626447d5f7cc6d7966b1ada40d5a86ebad5f04c9da752b7e35ea18e9da37941'
    with redirect_stdout(io.StringIO()):
        checkrun(SimpleNamespace(name='joint',log=H/'joint-g20.log',merge=None,save=None))
    a=rows(WD/'joint-signed.jsonl')
    b=rows(WD/'joint.jsonl')
    data=inputs()
    assert len(a)==len(b)==4 and {x['case']:x['index'] for x in a}==IDS
    res={}
    for x,y in zip(a,b,strict=True):
        res[x['case']]=inspect(x,y,data)
        count=0
        for field in ('case','index','g','state','coeff','ordinary','derivative','shape','center','port'):
            z=copy.deepcopy(x);q=copy.deepcopy(y)
            if field in ('case','index'):z[field]+=1
            elif field in ('ordinary','derivative'):z[field][1]=str(Q(z[field][1])*Q(99,100))
            elif field=='shape':z[field][0][0]+=1
            elif field=='center':next(t for t in z['terms'] if t[0]=='center1')[3]+=0.001
            elif field=='port':q['ports'][0][1]^=2
            else:z[field]='invalid'
            count+=rejected(inspect,z,q,data)
        assert len(x['terms'])==12
        for j in range(12):
            z=copy.deepcopy(x);z['terms'].pop(j)
            count+=rejected(inspect,z,y,data)
            z=copy.deepcopy(x)
            z['terms'][j][3]*=-1
            count+=rejected(inspect,z,y,data)
        assert count==34
        print('PASS case',x['case'],'damaged rows rejected',count)
    print('joint inputs',*(sha(k) for k in [H/'joint-g20.log',WD/'joint.jsonl',WD/'joint-signed.jsonl']))
    return res

def union(other,joint):
    ref=PAY/'g25.json'
    assert sha(ref)=='e32877431921292a32fb9155a66d8d93e9d118e929dead2b714cb94020d1c7e8'
    known=direct(ref.read_text())
    assert len(known)==25 and set(other) in (set(known),set(known)|EXTRA)
    assert all(other[i]==v for i,v in known.items())
    assert set(joint)==set(IDS) and not set(joint).intersection(other)
    return joint|other

def verify(d,e):
    assert set(d)==set(e) and all(d[i]==v for i,v in e.items())

def main(o):
    j=allrows();x=direct(o.merge.read_text())
    merged=union(x,j)
    if o.direct:
        final=direct(o.direct.read_text())
        verify(final,merged)
        print('PASS exact union',len(final),sha(o.direct))
    else:print('No exported union supplied. Calculations use the in-memory union.')
    for s in ['{"1":["1","2"],"1":["3","4"]}','{"01":["1","2"]}','{"513":["1","2"]}',
              '{"2":["-1","2"]}','{"3":["1",1]}','{"1":["1","2/4"]}']:
        rejected(direct,s)
    for i in j:
        d=dict(merged);d.pop(i);rejected(verify,d,merged)
        d=copy.deepcopy(merged);d[i][1]-=Q(1,10**15);rejected(verify,d,merged)
    d=dict(x);d.pop(39);rejected(union,d,j)
    d=dict(x);d[51]=j[51];rejected(union,d,j)
    print('PASS 16 invalid fee files, omissions and corruptions rejected')
    print('Other direct inputs require their own proof and checks',len(x),sha(o.merge))
    costs=[]
    for path,h in ((P/'g20/fin1.json','c3726fd951a7b97747b5b84c7ac1b5a70ae0940b96e9ee6897f2049475053a6a'),
                   (H/'finite-cuts17.json','25e02d3193697b6accb32da9a5b4863bb9d27729c715d47caf568b0f661a3c94')):
        assert sha(path)==h
        c=decode(path.read_text())
        assert Q(c['b'])==beta and len(c['small'])==513
        print('finite',path.name,h)
        def payment(i,entry,fees):
            n,u,v=entry
            base=[n*beta**(n-1)*u/2**66,beta**n*v/2**66]
            return [10**6*min(p,q) for p,q in zip(base,fees.get(i,base),strict=True)]
        def subtotal(fees,ids):
            return [sum(t) for t in zip(*(payment(i,c['small'][i],fees) for i in ids))]
        for label,table in [('gross',{}),('prior',x),('joint',merged)]:
            print(label,'millionths',*(float(q) for q in subtotal(table,range(513))))
        costs.append(subtotal(merged,range(513)))
        old=subtotal(x,j);new=subtotal(merged,j)
        assert all(v>w for v,w in zip(old,new))
        print('four isolated prices before',*map(float,old),'after',*map(float,new))
        print('joint improvement',*(float(v-w) for v,w in zip(old,new)))
    print('8..11 cut improvement after direct minima',*(float(v-w) for v,w in zip(*costs)))
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--merge',type=Path,default=PAY/'g25.json')
    parser.add_argument('--direct',type=Path)
    main(parser.parse_args())
