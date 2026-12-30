"""Build exact positive cost witnesses for closed diagrams of size 8 through 11."""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
from functools import lru_cache
from types import SimpleNamespace
from collections import defaultdict
from time import monotonic
import hashlib,json,sys,math,re,argparse
ROOT=Path(__file__).resolve().parent
P=ROOT.parents[2]
sys.path.insert(0,str(ROOT.parent))
from k12_rows import near,shape
S=1<<60
BETA={'j15':F(400,399),'g20':F(500,499)}
STATE={'j15':'b153dd7d372a26780d7d03d8328a493a382c1f43078f09a8bb518dab15396b03','g20':'25834bfce345d71c7a6c66c3a3c1cc96cf4e5531ac3529728ae43051ef89e780'}
G={'j15':F(339,500),'g20':F(3389,5000)}
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def read(path):return json.loads(path.read_text())
def points(e):return {a for x,y,d in e for a in ((x,y),near((x,y),d))}
def keys():
    p=P.parent/'test6785/lead/near-edges.json'
    assert sha(p)=='30331524b0374ad6400cc7d5e0efc2749836e4027ceecc113d4ac5ea3b140aaa'
    v=sorted(tuple(sorted(map(tuple,e))) for e in read(p) if len(e)>=len(points(e))+2)
    assert len(set(v))==len(v)==513
    assert hashlib.sha256(json.dumps(v,separators=(',',':')).encode()).hexdigest()=='a6f93c204c3e6feb4c5888fb3d7428f0e13e89485fa9f04678a936230aef9bfc'
    return v

def ref(label,folder):
    if label=='j15':
        return ROOT.parent/'d15/runs/d15/j15/checked/minimum-fit.json' if folder=='checked' else ROOT/'hybrid-j15'/(folder+'.json')
    return ROOT/'runs/d20'/label/folder/'minimum-fit.json'
def stamps(label,folder):
    f=ref(label,folder)
    hdr=read(f.parent/'minimum-meta.json' if label!='j15' or folder=='checked' else ref(label,'checked').parent/'minimum-meta.json')
    assert hdr['name']=='minimum' and not hdr['native']
    assert hdr['state']==STATE[label] and F(hdr['g'])==G[label]
    return dict(label=label,g=str(G[label]),beta=str(BETA[label]),state=hdr['state'],folder=folder,prices=sha(f))
def prices(path):
    names={};raw={};spills=defaultdict(dict);pair={};twist=defaultdict(list);field={}
    for kind,*r in read(path):
        if kind=='GROUP':
            i,t,*v=r
            names[i]=t,tuple(v[:-4])
            raw[i]=v[-4:]
        elif kind=='PORT':
            i,j,d,*v=r
            spills[i][j,d]=v
        elif kind=='PAIR':
            u,v,d,*cost=r
            pair[u,v,d]=cost
        elif kind=='J':twist[r[0]].append(tuple(r[1:]))
        else:
            assert kind=='CENTER'
            field[r[0]]=r[1]
    assert len(names)==489 and len(pair)==98 and len(spills)==489
    by_head=defaultdict(list)
    for i,(t,m) in names.items():
        pos=shape(t,m)
        assert pos[0]==(0,0)
        by_head[m[0]].append((m,pos,raw[i],spills[i]))
    return by_head,pair,twist,field

def subs(t):
    u=t
    while True:
        yield u
        if not u:break
        u=(u-1)&t

def compute(key,data):
    catalog,pairs,J,field=data
    pts=sorted(points(key))
    N=len(pts)
    assert 8<=N<=11
    allb=(1<<N)-1
    m=[0]*N
    edges=[]
    for x,y,d in key:
        i=pts.index((x,y));j=pts.index(near((x,y),d))
        m[i]|=1<<d;m[j]|=1<<(d-2)
        edges.append((i,j,d))
    assert all(t.bit_count()>=2 for t in m)
    tiles={}
    def insert(slots,normal,mrk,channels=None,lnk=None):
        f=sum(1<<v for v in slots)
        assert f not in tiles and f.bit_count()==len(slots)
        z=S**(len(slots)-1)
        p={}
        for (pos,d),a in (channels or {}).items():
            p[slots[pos],d]=[x*z for x in a]
        tiles[f]=SimpleNamespace(cost=[x*z for x in normal],mark=[x*z for x in mrk],ports=p,link=[x*z for x in lnk] if lnk else None)
    for i,(x,y) in enumerate(pts):
        for seq,pos,raw,spills in catalog[m[i]]:
            add=[(x+a,y+b) for a,b in pos]
            if all(p in pts for p in add):
                slots=[pts.index(p) for p in add]
                if tuple(m[z] for z in slots)==seq:insert(slots,raw[:2],raw[2:],spills)
    for i,j,d in edges:
        raw=pairs[m[i],m[j],d-2]
        insert([i,j],raw[:2],raw[4:],lnk=raw[2:4])
    def pattern(f,skip):
        ends=[]
        for x in range(N):
            if not f>>x&1:continue
            for d in range(4):
                if (x,d)==skip or not m[x]>>d&1:continue
                y=pts.index(near(pts[x],d))
                if not f>>y&1:ends.append((y,d))
        orient={}
        for s,side in enumerate(((0,1),(0,3))):
            enter=leave=0
            for y,d in ends:
                if d in side:enter|=1<<y
                else:leave|=1<<y
            orient[s]=enter,leave
        fringe=orient[0][0]|orient[0][1]
        allowed={}
        for seen in subs(fringe):
            allowed[seen]=tuple(s for s,(a,b) in orient.items() if not a or not b or
                                not(a&b) and seen in (a,b))
        return fringe,allowed
    for f,t in tiles.items():
        t.fringe,t.allowed=pattern(f,None)
        t.reduce={x:pattern(f,x) for x in t.ports}
        t.plain={z:min(((t.cost[s],s) for s in h),default=None) for z,h in t.allowed.items()}
        t.closed={(i,j) for i,j,d in edges if f>>i&1 and f>>j&1}
    U=[None]*(allb+1);prev=[None]*(allb+1)
    U[0]=1
    for done,x in enumerate(U):
        if not x:continue
        for f,t in tiles.items():
            if done&f:continue
            item=t.plain[done&t.fringe]
            if item:
                v,s=item;r=done|f;y=x*v
                if U[r] is None or U[r]>y:U[r]=y;prev[r]=(f,s)
    assert U[-1]
    def walk(z):
        seq=[]
        while z:
            f,s=prev[z]
            seq.append([f,s]);z^=f
        return seq[::-1]
    # Each selected tensor may use a different complete acyclic schedule.
    internal={};domino={}
    for f,t in tiles.items():
        rest=allb^f
        best=[None,None]
        for z in subs(rest):
            if not U[z] or not U[rest^z]:continue
            factor=U[z]*U[rest^z]
            for s in t.allowed[z&t.fringe]:
                val=(factor,z)
                if best[s] is None or val<best[s]:best[s]=val
        for dest,cost in ((internal,t.mark),(domino,t.link)):
            if cost is None:continue
            offers=[(b[0]*cost[s],s,b[1]) for s,b in enumerate(best) if b is not None]
            if offers:
                y,s,z=min(offers)
                dest[f]=(S*y,walk(z)+[[f,s]]+walk(rest^z)[::-1])
    link={};lw={}
    for i,j,d in edges:
        bit=(1<<i)|(1<<j)
        assert bit in domino
        best,spec=domino[bit]
        link[i,j]=best;lw[i,j]=['pair',spec]
        # Put the two marked port blocks consecutively. Reverse the order of
        # the suffix, preserving each local norm by transposition.
        a=(i,d);b=(j,d^2)
        terms=[(2,0,S),(0,2,S)]+[(4+2*k,4+2*l,q) for k,l,q in J[d]]
        choices=[None]*len(terms)
        for f,t in tiles.items():
            if a not in t.ports:continue
            for r,u in tiles.items():
                if f&r or b not in u.ports:continue
                left=t.ports[a];right=u.ports[b]
                rest=allb^f^r
                # Group the common spectator schedules by their two profile choices.
                for drop in (0,1):
                    lmask,la=t.reduce[a] if drop else (t.fringe,t.allowed)
                    rmask,ra=u.reduce[b] if drop else (u.fringe,u.allowed)
                    outside={}
                    for z in subs(rest):
                        if not U[z] or not U[rest^z]:continue
                        factor=U[z]*U[rest^z]
                        for s in la[lmask&z]:
                            for h in ra[rmask&(z|f)]:
                                if (s,h) not in outside or factor<outside[s,h][0]:outside[s,h]=(factor,z)
                    for (s,h),(factor,z) in outside.items():
                        for q,(a0,b0,w) in enumerate(terms):
                            if (q<2)!=bool(drop):continue
                            v=w*factor*left[a0+s]*right[b0+h]
                            if choices[q] is None or v<choices[q][0]:choices[q]=(v,z,rest,f,s,r,h)
        if None not in choices:
            v=field[d]*U[-1]+sum(x[0] for x in choices)
            if v<best:
                link[i,j]=v
                lw[i,j]=['ports',[[f,r,walk(z)+[[f,s],[r,h]]+walk(rest^z)[::-1]] for _,z,rest,f,s,r,h in choices]]
    fee={f:cost-sum(link[e] for e in tiles[f].closed) for f,(cost,spec) in internal.items()}
    @lru_cache(None)
    def choose(remaining):
        if not remaining:return 0,()
        first=remaining&-remaining
        return min((charge+q,(f,)+parts) for f,charge in fee.items() if f&first and remaining&f==f
                   for q,parts in [choose(remaining^f)])
    value,parts=choose(allb)
    owed={e:r for e,r in lw.items() if all(e not in tiles[f].closed for f in parts)}
    y=sum(internal[f][0] for f in parts)+sum(link[e] for e in owed)
    assert y==value+sum(link.values())
    return dict(ordinary=U[-1],marked=y,regular=walk(allb),inside=[[f,internal[f][1]] for f in parts],
                links=[[i,j,w] for (i,j),w in sorted(owed.items())])
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('label',choices=('j15','g20'))
    parser.add_argument('folder')
    parser.add_argument('file')
    parser.add_argument('--ids',type=int,nargs='+')
    o=parser.parse_args()
    assert all(re.fullmatch(r'[a-zA-Z0-9_-]+',v) for v in (o.folder,o.file))
    start=monotonic()
    info=stamps(o.label,o.folder)
    print('closed schedules',info,flush=True)
    tab=prices(ref(o.label,o.folder))
    graphs=keys()
    ids=o.ids or list(range(513))
    assert len(set(ids))==len(ids) and min(ids)>=0 and max(ids)<513
    with (ROOT/(o.file+'.jsonl')).open('x') as file:
        print(json.dumps(info,separators=(',',':')),file=file)
        for i in ids:
            r=compute(graphs[i],tab)
            print(json.dumps(dict(i=i,**r),separators=(',',':')),file=file,flush=True)
            if i in (39,51,59,73,304) or i%50==0:
                n=len(points(graphs[i]))
                print('ID',i,'N',n,'gross marked',float(10**6*BETA[o.label]**n*r['marked']/S**(n+1)),
                      'time',round(monotonic()-start,3),flush=True)
    print('committed',len(ids),sha(ROOT/(o.file+'.jsonl')),round(monotonic()-start,3))
if __name__=='__main__':main()
