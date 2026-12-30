"""Check compositional entries independently by topological schedules."""
from pathlib import Path
from functools import lru_cache
from itertools import product
from collections import defaultdict,Counter
import argparse,json,sys,math,hashlib
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent))
from k12_rows import shape,near,S
if not __debug__:raise RuntimeError('enable assertions')
BAD=31<<58
def load(p):return json.loads(p.read_bytes())
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
class Audit:
    def __init__(self,table):
        self.sig={};self.group={};self.port=defaultdict(dict);self.edge={}
        self.site={};self.pattern=[]
        for tag,*r in table:
            if tag=='GROUP':
                i,k,*v=r
                u=tuple(v[:-4])
                self.sig[i]=k,u
                self.group[i]=v[-4:]
                if k==1:self.site[u[0]]=i
                elif k in (4,5):self.pattern.append((i,shape(k,u),u))
            if tag=='PORT':
                i,j,p,*v=r
                self.port[i][j,p]=v
            if tag=='PAIR':
                m,n,h,*v=r
                self.edge[m,n,h]=v
        assert len(self.edge)==98 and len(self.group)==489 and len(self.site)==11
        self.ids={u:i for i,(k,u) in self.sig.items()}
    def verify(self,i,s,closed=None):
        k,u=self.sig[i]
        if closed is not None:u=closed
        assert k!=1
        loc=shape(k,u)
        N=len(u)
        # The nodes are position indices. For each smaller block try all translations of its first point.
        chunks=[]
        def add(label,indices):
            cost=self.group[label]
            exposed={(indices[j],p):x[2:] for (j,p),x in self.port[label].items()}
            chunks.append((sum(1<<j for j in indices),cost[s],cost[s+2],exposed,None))
        for j,m in enumerate(u):add(self.site[m],[j])
        for label,base,pattern in self.pattern:
            if len(base)>=N:continue
            for point in loc:
                shift=(point[0]-base[0][0],point[1]-base[0][1])
                points=[(x+shift[0],y+shift[1]) for x,y in base]
                if all(p in loc for p in points):
                    q=[loc.index(p) for p in points]
                    if tuple(u[j] for j in q)==pattern:add(label,q)
        directed=[]
        for x,pos in enumerate(loc):
            for d in (2,3):
                if not (u[x]>>d&1) or near(pos,d) not in loc:continue
                y=loc.index(near(pos,d))
                assert u[y]>>(d-2)&1
                a,b=(y,x) if s==1 and d==3 else (x,y)
                directed.append((1<<a,1<<b))
                v=self.edge[u[x],u[y],d-2]
                chunks.append(((1<<a)|(1<<b),v[s],v[4+s],{},v[2+s]))
        @lru_cache(None)
        def schedules(rem):
            if not rem:return ((),)
            found=set()
            for t,(vertices,*_) in enumerate(chunks):
                if rem&vertices!=vertices:continue
                rest=rem^vertices
                if any(rest&a and vertices&b for a,b in directed):continue
                for tail in schedules(rest):found.add(tuple(sorted((t,*tail))))
            return tuple(found)
        # Use denominator S^N throughout. Do not round any summand.
        allp=schedules((1<<N)-1)
        assert allp
        def costs(p):
            x=math.prod(chunks[j][1] for j in p)*S**(N-len(p))
            return x,[(x//chunks[j][1],chunks[j]) for j in p]
        expr=[costs(p) for p in allp]
        best=min(x for x,_ in expr)
        unit=S**(N-1)
        if closed is not None:return best
        assert self.group[i][s]*unit>=best,('ordinary',i,s)
        link={}
        ports={}
        for _,ps in expr:
            for factor,(vertices,o,a,exposed,r) in ps:
                if r is not None:
                    val=factor*r
                    link[vertices]=min(val,link.get(vertices,val))
                for slot,values in exposed.items():
                    if slot not in self.port[i]:continue
                    for h in range(s,10,2):
                        if values[h]==BAD:continue
                        val=factor*values[h]
                        key=slot,h
                        ports[key]=min(val,ports.get(key,val))
        assert set(link)=={a|b for a,b in directed}
        def mark(ps):
            v=sum(f*c[2] for f,c in ps)
            for a,b in directed:
                if not any((c[0]&a) and (c[0]&b) for f,c in ps):v+=link[a|b]
            return v
        assert self.group[i][2+s]*unit>=min(mark(ps) for _,ps in expr),('derivative',i,s)
        for slot,v in self.port[i].items():
            j,p=slot
            sub=list(u);sub[j]^=1<<p
            if tuple(sub) not in self.ids and sub[j].bit_count()>1:
                assert v[s]*unit>=self.verify(i,s,tuple(sub)),('closure',i,s,slot)
            for h in range(s,10,2):
                if (slot,h) not in ports:assert v[h+2]==BAD
                else:assert BAD>v[h+2] and v[h+2]*unit>=ports[slot,h],('port',i,s,slot,h)
    def run(self,direct):
        targets=[i for i,(k,u) in self.sig.items() if k!=1 and i not in direct]
        assert targets
        for i in sorted(targets,key=lambda x:len(self.sig[x][1])):
            for s in range(2):self.verify(i,s)
        for index in (0,2):
            i=targets[0]
            old=self.group[i][index]
            self.group[i][index]=0
            try:self.verify(i,0)
            except AssertionError as e:assert e.args[0][0]==('ordinary' if index==0 else 'derivative')
            else:raise AssertionError('accepted zero cost')
            self.group[i][index]=old
        print('PASS schedules on both sweeps, including two corruption checks',len(targets))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('label')
    p.add_argument('--folder',default='checked')
    p.add_argument('--direct',nargs='+',default=['controls.jsonl','light.jsonl'])
    p.add_argument('--demo',action='store_true')
    x=p.parse_args()
    if x.demo:
        root=ROOT/('demo-'+x.label)
        from light import HARD
        direct=set(range(489))-set(HARD)
    else:
        base=ROOT/'runs/d20'/x.label
        root=base/x.folder
        meta=load(root/'minimum-meta.json')
        direct={}
        for name in x.direct:
            for line in (base/name).read_text().splitlines():
                row=json.loads(line)
                assert row['name']=='group' and all(meta[k]==row[k] for k in ('g','state','coeff'))
                i=row['index']
                if i in direct:assert direct[i]==row
                direct[i]=row
    for m in (['minimum'] if x.demo else ['plain','modified','minimum']):
        path=root/(m+'-fit.json')
        print('audit',m,digest(path))
        report=Audit(load(path))
        if not x.demo:
            for i,r in direct.items():
                assert report.sig[i]==(r['kind'],tuple(r['masks']))
                marked=(list(map(min,r['raw'],r['modified'])) if m=='minimum' else r['raw' if m=='plain' else 'modified'])
                assert report.group[i][2:]==marked
                if r['kind']!=1:assert report.group[i][:2]==r['ordinary']
                assert len(report.port[i])==len(r['ports'])
                for a,b,v,*cost in r['ports']:
                    y=report.port[i][a,b]
                    assert y[2:]==cost
                    if isinstance(v,list):assert y[:2]==v
                    else:assert y[:2]==report.group[v][:2]
        report.run(direct)
