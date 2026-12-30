"""Read a schedule as an exact proof of two bounds conditional on a local price table."""
from pathlib import Path
from fractions import Fraction as Q
from types import FunctionType
from collections import defaultdict,Counter
from time import monotonic
from copy import deepcopy
import sys,json,argparse,re,hashlib,math
H=Path(__file__).resolve().parent
sys.path.insert(0,str(H.parent))
import k12_rows as local
S=1<<60
if not __debug__:raise RuntimeError('enable assertions')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_text())
P=H.parents[2]
def adj(a,t):
    dx,dy=[(-1,0),(0,-1),(1,0),(0,1)][t]
    return a[0]+dx,a[1]+dy
def candidates():
    path=P.parent/'test6785/lead/near-edges.json'
    assert sha(path)=='30331524b0374ad6400cc7d5e0efc2749836e4027ceecc113d4ac5ea3b140aaa'
    allkeys=[]
    for row in read(path):
        vertices=set()
        for x,y,t in row:
            assert t in (2,3)
            vertices.add((x,y));vertices.add(adj((x,y),t))
        if len(row)>len(vertices)+1:allkeys.append(sorted(row))
    allkeys.sort()
    assert len(allkeys)==513 and hashlib.sha256(json.dumps(allkeys,separators=(',',':')).encode()).hexdigest()=='a6f93c204c3e6feb4c5888fb3d7428f0e13e89485fa9f04678a936230aef9bfc'
    return allkeys
def load(header,calibration):
    name=header['label'];dir0=header['folder']
    assert name in ('g20','j15') and re.fullmatch(r'[A-Za-z0-9_-]+',dir0)
    j=name=='j15'
    assert calibration or not j or dir0=='checked'
    g,b=(Q(339,500),Q(400,399)) if j else (Q(3389,5000),Q(500,499))
    assert Q(header['g'])==g and Q(header['beta'])==b
    folder=(H.parent/'d15/runs/d15/j15/checked' if j else H/'runs/d20/g20'/dir0)
    meta=read(folder/'minimum-meta.json')
    manifest=read(P/'ordinary'/('d15/j15' if j else 'd20/g20')/'manifest.json')
    assert meta['state']==header['state']==manifest['state_sha256']
    assert meta['coeff']==manifest['coeff_sha256']
    assert Q(meta['g'])==Q(manifest['g'])==g and meta['name']=='minimum' and meta['native'] is False
    filepath=folder/'minimum-fit.json' if not j or dir0=='checked' else H/'hybrid-j15'/(dir0+'.json')
    assert sha(filepath)==header['prices']
    rows=read(filepath)
    expected=sorted((d,i,k,math.ceil(3*S*(g if z<2 else 1))) for d in (2,3) for z,(i,k) in enumerate(local.cross[d-2]))
    geo=FunctionType(local.check.__code__,dict(vars(local),expected=expected))
    geo(rows)
    return rows,b

class Inspector:
    def __init__(self,rows):
        self.normal={};self.port=defaultdict(dict);self.singles={};self.pair={};self.terms=defaultdict(list);self.center={}
        for kind,*v in rows:
            if kind=='GROUP':
                i,t,*r=v
                ms=r[:-4]
                form=local.shape(t,ms)
                a=tuple(sorted(zip(form,ms)))
                assert a not in self.normal
                self.normal[a]=(i,r[-4:],form)
            elif kind=='PAIR':self.pair[tuple(v[:3])]=v[3:]
            elif kind=='J':self.terms[v[0]].append((4+2*v[1],4+2*v[2],v[3]))
            elif kind=='CENTER':self.center[v[0]]=v[1]
            else:
                assert kind=='PORT'
                self.port[v[0]][v[1],v[2]]=v[3:]
    def diagram(self,key):
        vertices=set()
        for x,y,d in key:vertices.update(((x,y),adj((x,y),d)))
        pts=sorted(vertices)
        self.n=len(pts)
        assert 8<=self.n<=11
        self.masks=[0]*self.n
        self.links={}
        self.inc=defaultdict(list)
        for x,y,d in key:
            i=pts.index((x,y));j=pts.index(adj((x,y),d))
            assert (i,j) not in self.links
            self.links[i,j]=d
            for a,t,c in ((i,d,j),(j,d-2,i)):
                self.inc[a].append((t,c));self.masks[a]+=1<<t
        self.grid=pts
        self.vertex=set(range(self.n))
        self.lookup={}
    def unit(self,m):
        if m in self.lookup:return self.lookup[m]
        assert type(m)==int and 0<m<1<<self.n
        vs={i for i in self.vertex if m>>i&1}
        cut=[(i,t,j) for i in vs for t,j in self.inc[i] if j not in vs]
        if len(vs)==2:
            i,j=sorted(vs)
            d=self.links[i,j]
            z=self.pair[self.masks[i],self.masks[j],d-2]
            o,w,l,p=z[:2],z[4:],z[2:4],{}
        else:
            # Each arm may extend to negative local coordinates. Search all
            # translations using each candidate point as the local origin.
            good=[]
            for u in vs:
                x,y=self.grid[u]
                relative={(self.grid[i][0]-x,self.grid[i][1]-y):i for i in vs}
                ident=tuple(sorted((a,self.masks[h]) for a,h in relative.items()))
                if ident in self.normal:
                    i,z,form=self.normal[ident]
                    p={(relative[form[r]],d):cost for (r,d),cost in self.port[i].items()}
                    good.append((z[:2],z[2:],None,p))
            (o,w,l,p),=good
        self.lookup[m]=(vs,cut,o,w,l,p)
        return self.lookup[m]
    def walk(self,order,inside=0,link=0,ports=None):
        assert order and 1<=len(order)<=self.n
        done=set();price=1;hit=[]
        for m,s in order:
            assert type(s)==int and s in (0,1)
            vs,boundary,o,w,l,p=self.unit(m)
            assert vs.isdisjoint(done)
            omit=None
            if m==inside:
                price*=w[s];hit.append(m)
            elif m==link:
                assert l
                price*=l[s];hit.append(m)
            elif ports and m in ports:
                tag,index=ports[m]
                if index<4:omit=tag
                value=p[tag][index+s]
                if index>=4:assert value!=31<<58
                price*=value;hit.append(m)
            else:price*=o[s]
            src=[];dst=[]
            for i,t,j in boundary:
                if omit==(i,t):continue
                src.append(j in done)
                dst.append(t in ((0,1) if s==0 else (0,3)))
            assert len(set(dst))<=1 or src==dst or src==[not d for d in dst],('orientation',m,s)
            done|=vs
        assert done==self.vertex
        assert hit==(list(ports) if ports else [inside or link] if inside or link else [])
        return price*S**(self.n-len(order))
    def check(self,rec):
        u=self.walk(rec['regular'])
        assert type(rec['ordinary'])==int and rec['ordinary']==u
        marked=0;coverage=Counter();inside=set()
        for m,order in rec['inside']:
            nodes=self.unit(m)[0]
            coverage.update(nodes)
            inside.update((a,b) for a,b in self.links if a in nodes and b in nodes)
            marked+=S*self.walk(order,inside=m)
        assert coverage==Counter(self.vertex)
        todo=set(self.links)-inside
        for a,b,body in rec['links']:
            assert (a,b) in todo
            todo.remove((a,b))
            d=self.links[a,b]
            kind,data=body
            if kind=='pair':
                marked+=S*self.walk(data,link=(1<<a)|(1<<b))
            else:
                assert kind=='ports' and len(data)==5
                marked+=self.center[d]*u
                for (x,y,q),(left,right,order) in zip([(2,0,S),(0,2,S),*self.terms[d]],data):
                    assert left!=right
                    roles={left:((a,d),x),right:((b,d-2),y)}
                    marked+=q*self.walk(order,ports=roles)
        assert not todo and type(rec['marked'])==int and marked==rec['marked']
        return u,marked

def main():
    t=monotonic()
    p=argparse.ArgumentParser()
    p.add_argument('name')
    p.add_argument('--baseline',type=Path)
    p.add_argument('--direct',type=Path)
    p.add_argument('--save')
    p.add_argument('--calibration',action='store_true')
    args=p.parse_args()
    assert re.fullmatch(r'[A-Za-z0-9_-]+',args.name)
    assert not args.calibration or args.save is None
    data=H/(args.name+'.jsonl')
    h,*items=map(json.loads,data.read_text().splitlines())
    rows,b=load(h,args.calibration);z=Inspector(rows)
    keys=candidates();values={}
    for item in items:
        i=item['i'];assert i not in values and type(i)==int and 0<=i<513
        z.diagram(keys[i]);u,v=z.check(item)
        n=z.n
        values[i]=[Q(n*u,S**n)*b**(n-1),Q(v,S**(n+1))*b**n]
    assert values
    for tag in ('ordinary','marked','inside','regular'):
        broken=deepcopy(items[-1])
        if tag in ('ordinary','marked'):broken[tag]-=1
        else:broken[tag].pop()
        try:z.check(broken)
        except AssertionError:pass
        else:raise AssertionError('accepted corruption '+tag)
    print('validated exact schedules',len(values),'negative controls rejected',sha(data),'elapsed',round(monotonic()-t,3))
    direct={}
    if args.direct:
        direct={int(i):list(map(Q,v)) for i,v in read(args.direct).items()}
        assert all(0<=i<513 and len(v)==2 and min(v)>=0 for i,v in direct.items())
        print('direct remains conditional on its own checks',len(direct),sha(args.direct))
    result={i:[min(x,y) for x,y in zip(direct.get(i,v),v)] for i,v in values.items()}
    result.update((i,v) for i,v in direct.items() if i not in result)
    if args.baseline:
        r=read(args.baseline)
        assert r['data_sha']==h['prices'] and Q(r['g'])==Q(h['g']) and Q(r['b'])==b and len(r['small'])==513
        old={i:[Q(n*x,2**66)*b**(n-1),Q(y,2**66)*b**n] for i,(n,x,y) in enumerate(r['small'])}
        def sub(fees):return {i:[min(u,v) for u,v in zip(amt,fees.get(i,amt))] for i,amt in old.items()}
        before=sub(direct);after=sub(result)
        def micro(ledger):return [round(float(sum(t)*10**6),8) for t in zip(*ledger.values())]
        print('baseline then improved in millionths',micro(before),micro(after))
        print('largest savings',sorted(((round(float((before[i][1]-after[i][1])*10**6),6),i) for i in values),reverse=True)[:16])
    print('all new independent prices, incl any direct',len(result),[round(float(sum(t)*10**6),8) for t in zip(*result.values())])
    if args.save:
        assert re.fullmatch(r'[A-Za-z0-9_-]+',args.save)
        f=H/(args.save+'.json')
        with f.open('x') as file:json.dump({k:list(map(str,v)) for k,v in sorted(result.items())},file,separators=(',',':'),sort_keys=True)
        print('saved',f,sha(f))
if __name__=='__main__':main()
