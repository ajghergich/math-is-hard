"""Verify the first 25 G20 prices directly from the two pinned receipts."""
from collections import Counter
from copy import deepcopy
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import json,math
if not __debug__:raise RuntimeError('enable assertions')
V=Path(__file__).resolve().parent
H=V.parent
C=H/'atoms'
R=H.parents[1]
B=Q(500,499)
STATE='25834bfce345d71c7a6c66c3a3c1cc96cf4e5531ac3529728ae43051ef89e780'
ARCHIVE=R.parent/'test6785/lead/near-edges.json'
KEYS='a6f93c204c3e6feb4c5888fb3d7428f0e13e89485fa9f04678a936230aef9bfc'
GRID=39
BINARY=[24,43,87,102,141,160,165,175,187,234,238,244,250,337,370,371,375,379,384,394,396,412,460,475]
def sha(f):return sha256(f.read_bytes()).hexdigest()
def digest(x):return sha256(json.dumps(x,separators=(',',':')).encode()).hexdigest()
def unique(rows):
    assert len(rows)==len(dict(rows)),'duplicate JSON key'
    return dict(rows)
def reject(v):raise ValueError(v)
def read(text):return json.loads(text,parse_float=Q,object_pairs_hook=unique,parse_constant=reject)

def ends(edge):
    x,y,d=edge
    assert all(type(a)==int for a in edge) and x>=0 and y>=0 and d in (2,3)
    return (x,y),(x+(d==2),y+(d==3))

def census():
    assert sha(ARCHIVE)=='30331524b0374ad6400cc7d5e0efc2749836e4027ceecc113d4ac5ea3b140aaa'
    keys=[]
    for edges in read(ARCHIVE.read_text()):
        key=tuple(sorted(map(tuple,edges)))
        degrees=Counter(v for e in key for v in ends(e))
        if len(key)+1-len(degrees)<3:continue
        assert len(key)==len(set(key)) and 8<=len(degrees)<=11 and min(degrees.values())>=2
        assert all(min(v)==0 for v in zip(*degrees))
        seen={next(iter(degrees))}
        for _ in range(len(degrees)):
            for e in key:
                if seen.intersection(ends(e)):seen.update(ends(e))
        assert seen==degrees.keys()
        keys.append(key)
    keys.sort()
    assert len(keys)==len(set(keys))==513 and digest(keys)==KEYS
    assert set(keys[GRID])=={(x,y,d) for x in range(3) for y in range(3) for d in (2,3)
                             if (x<2 if d==2 else y<2)}
    return keys

def inputs():
    d=R/'ordinary/d20/g20'
    assert sha(d/'manifest.json')=='6b698e3a0f817a22ea1fce402ce4ccd46af07bcd19b7ee7bbf0b1de8ceacb13a'
    m=read((d/'manifest.json').read_text())
    ch=read((d/'state.json').read_text())
    assert m['state_sha256']==ch['state_sha256']==STATE and m['js']==ch['js']=='01110210'
    assert m['g']==ch['g']=='3389/5000' and Q(ch['a'])==Q(2**24-1,2**24)
    for filename,key in [('state.json','chart'),('input.npy','input'),('W.npy','gauge'),('coeff.npz','coeff')]:
        assert sha(d/filename)==m[key+'_sha256']
    f=R/'allow/first-g20/local.log'
    assert sha(f)=='a49ddc504af21f9a1eca5085700447bf33882348f13497ae90af4e39a2a7aab6'
    body=f.read_text().splitlines()
    assert body[-1].startswith('Completed local ')
    items=[read(x) for x in body if x.startswith('{')]
    cfg,=[x for x in items if x['stage']=='coverage configuration']
    assert cfg['state_sha256']==STATE and cfg['source_sha256']==m['input_sha256']
    assert cfg['coupling']==m['g'] and Q(cfg['a'])==Q(ch['a'])
    sq,=[x for x in items if x['stage']=='validated projected square']
    return m,ch,sq

def box(row):
    vals=[]
    for text in row['dyadic']:
        v=float.fromhex(text)
        assert math.isfinite(v) and v.hex()==text
        vals.append(Q.from_float(v))
    x,r,y,h=vals
    assert min(r,h)>0,'radius'
    return x,r,y,h

def packet(path,dig):
    assert sha(path)==dig
    lines=path.read_text().splitlines()
    assert lines[-2]=='exit 0' and [l for l in lines if l.startswith('exit ')]==['exit 0']
    assert not any('Traceback' in line for line in lines)
    return [read(l) for l in lines if l.startswith('{"event":')]

def check_guards(g):
    limits=dict(input=100,proposal=10**6,factor=2**30,difference=3*10**14,rows=33221,columns=117)
    assert g.keys()==limits.keys()
    for name,(x,count) in g.items():
        assert 0<=x<limits[name] and type(count)==int and count>0,'guard'
    assert g['columns']==[116,418] and g['rows']==[33220,418] and g['input'][1]==50
    assert g['proposal'][1]==g['difference'][1]==418 and g['factor'][1]==6*418

def receipt(rows,keys,source,grid):
    m,ch,sq=source
    req,start,state,caps,fixture,*graphs,final=rows
    assert [r['event'] for r in rows]==['request','input','state','caps','fixture']+['graph']*len(graphs)+['result']
    want=[GRID] if grid else BINARY
    assert req['ids']==want==[r['i'] for r in graphs] and req['full'] is False,'IDs'
    assert req['ranks']==([16,10,4,2,1] if grid else [6,4,2,1,1])
    assert req['b']==str(B) and req['up']=='3/250'
    meta=req['meta']
    assert meta['label']=='g20' and meta['frozen']==m and meta['keys']==KEYS
    assert meta['manifest']==sha(R/'ordinary/d20/g20/manifest.json')
    for k,v in meta['parents'].items():assert sha(H/k)==v
    for k,v in meta['program'].items():assert sha((V if k in ('run20.py','stream20.py') else C)/k)==v
    assert meta['kernel']==('157c4af333dc4537be7653570ead69e2f2721556496e7274080c374bbe963d8d' if grid else
                          'd2b757699f52de3b47fac5eca99dbe97bf332b6a79cc2b3df98d724c237bad56')
    for row in (start,state):
        assert row['state']==STATE and row['g']==m['g'] and row['source']==m['input_sha256'] and row['spin']==m['js']
    assert Q(state['tree'])+Q(3,2)==Q(ch['tree_plus_three_halves'])
    assert 0<Q(state['repair'])==Q(ch['tau'])<Q(1,10**7)
    assert caps['sectors']==[1,10,41,90,116,90,41,10,1] and 0<caps['open_norm']<Q(399,100)
    assert 0<caps['response']<Q(499,1000) and all(0<caps[k]<70 for k in ('f0','fH','fP','fZ'))
    assert fixture['name']=='square' and (fixture['n'],fixture['k'],fixture['method'])==(4,1,'binary')
    assert fixture['key']==digest([(0,0,2),(0,0,3),(0,1,2),(1,0,3)])
    t,r,d,h=box(fixture)
    assert t-r>0>d+h
    for x,v,(a,b) in ((t,r,sq['ordinary']),(d,h,sq['derivative'])):
        assert max(x-v,a)<=min(x+v,b),'square overlap'
    out={};payload=[]
    for row in graphs:
        i=row['i']
        assert type(i)==int
        n=len({v for e in keys[i] for v in ends(e)})
        assert (row['n'],row['k'],row['key'])==(n,len(keys[i])-n+1,digest(keys[i])),'graph key'
        assert row['method']==('grid' if grid else 'binary')
        if grid:check_guards(row['guards'])
        else:assert row['guards']=={}
        x,r,y,h=box(row)
        out[str(i)]=[n*B**(n-1)*(abs(x)+r),B**n*(abs(y)+h)]
        payload.append([i,n,row['k'],row['key'],row['method'],row['dyadic']])
    assert final['count']==len(out) and final['mask']==hex(sum(1<<i for i in want))
    assert digest(payload)==final['digest'],'raw payload'
    return out

def verify(out,fees):
    assert set(fees)==set(out),'coverage'
    for i,v in out.items():
        assert fees[i]==list(map(str,v)),('price',i)

def broken(fn):
    try:fn()
    except AssertionError as e:return str(e)
    raise ValueError('broken control passed')

def main():
    keys=census()
    ctx=inputs()
    a=packet(V/'g24.log','562a4f4b6e87a0a65051b128208e9721304700256f080ef1cf3dfb8a6f97d7ef')
    b=packet(C/'g16.log','2d3eee107bf5374b9ad047f407cbf4e98043d73cdfdfcf4dff39c9a48c3ef930')
    out=receipt(a,keys,ctx,False)|receipt(b,keys,ctx,True)
    p=C/'g25.json'
    fees=read(p.read_text())
    verify(out,fees)
    assert sha(p)=='e32877431921292a32fb9155a66d8d93e9d118e929dead2b714cb94020d1c7e8'
    print('PASS G20 exact unsigned prices',len(out),sha(p))
    for col in (0,1):
        total=sum(v[col] for v in out.values())
        up=-((-total*10**15)//1)
        print(('either root','per-cell marked')[col],f'{up//10**9}.{up%10**9:09d}','millionths')
    changed=deepcopy(fees)
    changed['39'][1]=str(out['39'][1]-Q(1,10**15))
    assert broken(lambda:verify(out,changed))=="('price', '39')"
    del changed['39']
    assert broken(lambda:verify(out,changed))=='coverage'
    g=deepcopy(b)
    g[5]['guards']['factor'][0]=2**30
    assert broken(lambda:receipt(g,keys,ctx,True))=='guard'
    r=deepcopy(a)
    r[5]['dyadic'][2]=float(2).hex()
    assert broken(lambda:receipt(r,keys,ctx,False))=='raw payload'
    print('PASS rejected plausible price short by 10^-15, omission, guard at limit, changed raw scalar')
if __name__=='__main__':main()
