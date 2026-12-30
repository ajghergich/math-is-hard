"""Select direct and grouped K12 upper prices using exact rational arithmetic.

--save writes only unscaled direct absolute pairs in aggregate/subtotal.py
format. --signed also reports the separate two-sign and signed-energy result.
No contractions run in this script.
"""
import argparse
from collections import Counter
from copy import deepcopy
from fractions import Fraction as F
import json
from pathlib import Path

import audit as a
import graph

R=a.HERE.parent
FINITE=R/'aggregate/fin1.json'
TABLE=R/'methods/highrank/checked1/minimum-fit.json'
TABLE_ID='5645cd0a3425b6a32ef4f16a35ba6296bf2e862655fea16d8441b3c525e31075'
FIN_ID='b379a82087a9dbc26050beb7fc9398ce5b778fd293c443d114bdf44a79e17dd7'
PILOT=R/'small/pilot-b.log'
PILOT_ID='e44326d438053ddfabc41f67fb8ac763413158e104001a4883115dd78a094574'

def grouped_rows(data,keys):
    assert data['source_sha']==a.adapt.PIN and data['data_sha']==TABLE_ID
    assert data['keys_digest']==graph.KEYID and data['g']==a.G and F(data['b'])==a.B
    rows=data['small']
    assert len(rows)==len(keys)==513
    result={}
    for i,(n,x,y) in enumerate(rows):
        assert all(type(j)==int for j in (n,x,y)) and n==len(graph.vertices(keys[i]))
        assert min(x,y)>0 and max(x,y)<2**63
        root=F(n*x,2**66)*a.B**(n-1)
        result[i]=(root,root,F(y,2**66)*a.B**n)
    return result

def grouped(keys):
    assert a.sha(FINITE)==FIN_ID and a.sha(TABLE)==TABLE_ID
    assert a.sha(PILOT)==PILOT_ID
    pilot=a.parse(PILOT)
    assert len(a.read(pilot,keys))==5
    assert [r['count'] for r in pilot if r['event']=='controls passed']==[5]
    assert [r['count'] for r in pilot if r['event']=='independent census']==[513]
    return grouped_rows(json.loads(FINITE.read_text()),keys)

def geometry(key):
    """Classify cuts for scheduling only. Recheck the result against each log."""
    *_,inc=graph.make(key)
    T=list(map(set,inc))
    while True:
        pair=next(((i,j) for i,A in enumerate(T) for j,B in enumerate(T[:i])
            if A&B and len(A^B)<=3 and (max(len(A),len(B))<4 or len(A&B)==2
            or min(len(A),len(B))==1)),None)
        if not pair:break
        i,j=pair
        T[j]^=T.pop(i)
    profile=tuple(sorted(map(len,T)))
    if profile==(0,):return 'binary'
    if profile==(3,3,3,3):
        assert all(len(X&Y)==1 for j,X in enumerate(T) for Y in T[:j])
        return 'no plan'
    assert profile==(3,3,3,3,4)
    return 'grid'

def mask(ids):return sum(1<<i for i in ids)

def collect(files,keys,shapes,intersect=False,ids=None):
    out={}
    for file in files:
        rows=a.parse(file)
        raw=a.read(rows,keys)
        for r in rows:
            if r['event'] in ('graph','no plan'):
                i=r['i']
                assert r.get('method',r['event'])==shapes[i],('shape',i,shapes[i],r)
        for i,(box,method) in raw.items():
            if i in out:
                assert intersect,'repeated direct entry'
                box=a.combine(out[i],box)
            out[i]=box
        print('input',file.name,a.sha(file),len(raw))
    if ids:
        assert len(ids)==len(set(ids)) and set(ids)<=out.keys()
        out={i:out[i] for i in ids}
    return {i:a.fee(len(graph.vertices(keys[i])),box) for i,box in sorted(out.items())}

def direct(row,signed):
    p,m,d,g,_=row
    assert min(p,m,g)>=0 and d<=g
    return (p,m,d) if signed else (max(p,m),max(p,m),g)

def export(data):return {str(i):list(map(str,direct(row,False)[1:])) for i,row in data.items()}

def check_export(payload,data):
    assert sorted(payload)==sorted(map(str,data))
    for key,values in payload.items():
        assert len(values)==2 and all(type(x)==str and str(F(x))==x for x in values)
        p,m,d,g,_=data[int(key)]
        assert list(map(F,values))==[max(p,m),g],('price',key)

def selected(group,data,signed):
    assert data.keys()<=group.keys()
    amounts={i:list(q) for i,q in group.items()}
    used=[0,0,0]
    for i,row in data.items():
        for j,c in enumerate(direct(row,signed)):
            if c<amounts[i][j]:
                amounts[i][j]=c
                used[j]|=1<<i
    return amounts,used

def total(pay):return [sum(x,F(0)) for x in zip(*pay.values())]

def report(group,data,keys,signed,top):
    before=a.room()
    amounts,used=selected(group,data,signed)
    print('signed' if signed else 'sign-free','direct counts',*[m.bit_count() for m in used])
    for j,k in enumerate(a.BASES):
        if not signed and j==1:continue
        print(k,'direct mask',hex(used[j]))
    sums=total(amounts)
    print('charges',*map(a.micro,sums))
    print('remaining after 8-11',*[a.micro(x-y,False) for x,y in zip(before,sums)])
    # Use the absolute envelope for boundary loss even for a signed payment.
    absolute,_=selected(group,data,False)
    side=sum(2*(len(graph.vertices(keys[i]))+4)*max(absolute[i][2],abs(row[2]))
             for i,row in amounts.items())
    print('extra boundary reserve times side length',a.micro(side))
    if top:
        for i in sorted(group,key=lambda i:-amounts[i][2])[:top]:
            print('largest marked',i,'paid',a.micro(amounts[i][2]),'grouped',a.micro(group[i][2]),
                  'direct',a.micro(direct(data[i],signed)[2]) if i in data else 'none')
    return sums

def controls(keys,group):
    def reject(f):
        try:f()
        except AssertionError:return
        raise ValueError('damaged control passed')
    raw=json.loads(FINITE.read_text())
    for k,v in [('keys_digest','0'*64),('b','1'),('data_sha','1'*64),('small',raw['small'][:-1])]:
        reject(lambda:grouped_rows(dict(raw,**{k:v}),keys))
    test=deepcopy(raw)
    test['small'][0][0]+=1
    reject(lambda:grouped_rows(test,keys))
    x=F(1,2**41)
    d={0:a.fee(10,(-3*x,-x,-9*x,-7*x))}
    signed,sel=selected(group,d,True)
    flat,sel2=selected(group,d,False)
    assert signed[0]==[0,30*x*a.B**9,-7*x*a.C**10]
    assert flat[0]==[30*x*a.B**9,30*x*a.B**9,9*x*a.B**10]
    assert sel==sel2==[1,1,1]
    check_export(export(d),d)
    wrong=export(d)
    wrong['0'][1]=str(F(wrong['0'][1])+F(1,10**15))
    reject(lambda:check_export(wrong,d))
    cheap={0:(x,x,11*x)}
    values,masks=selected(cheap,d,False)
    assert masks==[0,0,1] and values[0][:2]==[x,x]
    print('PASS metadata, count, size, negative interval, mixed masks, wrong price')

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('logs',nargs='+',type=Path)
    p.add_argument('--ids',type=int,nargs='+')
    p.add_argument('--intersect',action='store_true')
    p.add_argument('--check',action='store_true')
    p.add_argument('--signed',action='store_true')
    p.add_argument('--top',type=int,default=5)
    p.add_argument('--save',type=Path)
    o=p.parse_args()
    keys=graph.keys()
    group=grouped(keys)
    shapes=[geometry(k) for k in keys]
    assert Counter(shapes)=={'binary':424,'grid':17,'no plan':72}
    print('state',a.STATE,'g',a.G,'b',a.B,'upper',1/a.C)
    print('key digest',graph.KEYID,'grouped input',FIN_ID)
    if o.check:controls(keys,group)
    data=collect(o.logs,keys,shapes,o.intersect,o.ids)
    print('millionths per four-spin cell, columns positive rooted, negative rooted, marked')
    print('before small',*[a.micro(v,False) for v in a.room()])
    print('all grouped',*map(a.micro,total(group)))
    for name in ('binary','grid','no plan'):
        ids=[i for i,t in enumerate(shapes) if t==name]
        print(name,len(ids),'measured',len(data.keys()&set(ids)),'grouped',
              *map(a.micro,total({i:group[i] for i in ids})))
        if name=='no plan':
            print('scheduled no plan',hex(mask(ids)))
            print('scheduled no plan IDs',','.join(map(str,ids)))
    print('measured mask',hex(mask(data)))
    report(group,data,keys,False,o.top)
    if o.signed:report(group,data,keys,True,o.top)
    print('All 513 paid conditionally. Excludes larger sizes and boundary costs.')
    if o.save:
        payload=export(data)
        check_export(payload,data)
        with o.save.open('x') as f:json.dump(payload,f,separators=(',',':'))
        check_export(json.loads(o.save.read_text()),data)
        print('saved absolute direct pairs',o.save,a.sha(o.save))

if __name__=='__main__':main()
