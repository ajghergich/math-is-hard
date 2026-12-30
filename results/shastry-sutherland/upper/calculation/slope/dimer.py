"""Construct dimer-only prices from a charged table and exact rational arithmetic."""
import sys,json,hashlib
from fractions import Fraction as F
from functools import lru_cache
from math import ceil
from pathlib import Path
from copy import deepcopy
A=Path(__file__).resolve().parent
R=A.parent
sys.path.insert(0,str(R/'methods/highrank'))
from k12_rows import near,shape
SP=(0,1,3,2)
S=1<<60
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def load(path):return json.loads(path.read_text())
def record(name,table=None,log=None):
    dim={'g20':20,'j15':15}[name]
    hd=R/f'methods/highrank/d{dim}/runs/d{dim}/{name}'
    if table is None:table=hd/('patched' if dim==20 else 'checked')/'minimum-fit.json'
    if log is None:log=A/(name+'diag.log')
    lines=log.read_text().splitlines()
    assert lines[-2]=='exit 0'
    z,=[json.loads(s[9:]) for s in lines if s.startswith('verified ')]
    meta=load(table.with_name(table.name.replace('-fit','-meta')))
    man=z['manifest']
    assert man==load(hd/'ordinary-manifest.json')
    assert not meta['native'] and meta['state']==man['state_sha256'] and meta['coeff']==man['coeff_sha256']
    assert F(meta['g'])==F(man['g']) and z['scale']==10**8
    rows=load(table)
    assert len(rows)==1683
    print('input',name,table,sha(table),log,sha(log),'state',meta['state'])
    return rows,z,meta['special'],dict(table=sha(table),local=sha(log),state=meta['state'],name=name)
def read(rows,s):
    O={};G={};P={};Z={};Y={}
    for k,*v in rows:
        if k=='GROUP':
            i,t,*m=v[:-4]
            G[i]=t,tuple(m)
            O[tuple(m)]=F(v[-4+s],S)
        if k=='PAIR':
            l,r,d=v[:3]
            Y[l,r,d]=F(v[3+s],S)
        if k=='PORT':
            i,j,d=v[:3]
            a=G[i][1],j,d
            P[a]=F(v[3+s],S)
            Z[a]=F(v[3+4+2*SP[d]+s],S)
    assert len(O)==len(G)==489 and len(P)==len(Z)==1088 and len(Y)==98
    assert min(O.values())>0 and min(P.values())>=0 and min(Y.values())>0 and 0<min(Z.values())<=max(Z.values())<3
    return O,G,P,Z,Y
def adapt(rows,z,sp):
    out=deepcopy(rows)
    b,U,M=[F(z[k],z['scale']) for k in ('center','response','message')]
    assert 0<b<F(1,20) and 0<U<1 and 0<M<2
    raw={int(m):F(v,z['scale']) for m,v in z['site'].items()}
    joint={tuple(map(int,m.split(','))):F(v,z['scale']) for m,v in z['link'].items()}
    def price(a):return max(1,ceil(S*a))
    full=F(0)
    special=F(sp[0])
    special_mark=F(0)
    for sweep in (0,1):
        O,G,P,Z,Y=read(rows,sweep)
        def one(m):return O[m,]
        def augmented(m,j,d):
            h=tuple(v|(1<<d) if k==j else v for k,v in enumerate(m))
            return U*O[h]+M*Z[h,j,d]
        def site(m):
            val=sum(augmented((m,),0,d) for d in range(4) if not m>>d&1)
            return min(val,raw.get(m,val))
        def link(l,r,d):
            e=d+2
            val=b*Y[l,r,d]+U*(one(l)*P[(r,),0,d]+P[(l,),0,e]*one(r))+3*Z[(l,),0,e]*Z[(r,),0,d]
            return min(val,joint.get((l,r,d),val))
        alpha=max(v/O[m] for (m,j,d),v in Z.items())
        beta=max(v/O[m] for (m,j,d),v in P.items())
        internal=F(0)
        for i,(t,m) in G.items():
            if t==1 and m[0].bit_count()==2:
                special_mark=max(special_mark,site(m[0]))
                for d in range(4):
                    if m[0]>>d&1:
                        alpha=max(alpha,Z[m,0,d]/special)
        for key,y in Y.items():
            l,r,d=key
            rate=min(y,one(l)*one(r))
            for j,(x,v) in enumerate(((l,r),(r,l))):
                for k in range(4):
                    if k==d+2-2*j or not x>>k&1:continue
                    alpha=max(alpha,Z[(x,),0,k]*one(v)/rate)
                    beta=max(beta,P[(x,),0,k]*one(v)/rate)
        kinds={m:t for t,m in G.values()}
        def group(t,m):
            pts=shape(t,m)
            edges=[(a,pts.index(near(pt,d+2)),d) for a,pt in enumerate(pts) for d in range(2)
                       if m[a]>>(d+2)&1 and near(pt,d+2) in pts]
            loc=tuple(range(len(m)))
            tiles=[((a,),one(m[a])) for a in loc]+[((l,r),Y[m[l],m[r],d]) for l,r,d in edges]
            if t>4:
                for x,y in pts:
                    sq=[(x,y),(x+1,y),(x+1,y+1),(x,y+1)]
                    if all(v in pts for v in sq):
                        j=tuple(pts.index(v) for v in sq)
                        q=tuple(m[a] for a in j)
                        if q in O:tiles.append((j,O[q]))
            @lru_cache(None)
            def cover(q):
                if not q:return F(1)
                return min(v*cover(tuple(j for j in q if j not in a))
                           for a,v in tiles if q[0] in a and all(j in q for j in a))
            ans=F(0)
            for j,pt in enumerate(pts):
                rest=cover(tuple(k for k in loc if j!=k))
                val=F(0)
                for d in range(4):
                    if m[j]>>d&1:continue
                    inc=augmented((m[j],),0,d)*rest
                    h=tuple(v|(1<<d) if k==j else v for k,v in enumerate(m))
                    if near(pt,d) not in pts and (h,j,d) in Z and kinds[h]==t and shape(t,h)==pts:
                        inc=min(inc,augmented(m,j,d))
                    val+=inc
                ans+=min(val,site(m[j])*rest)
            for l,r,d in edges:
                rest=cover(tuple(k for k in loc if k!=l and k!=r))
                ans+=rest*link(m[l],m[r],d)
            return ans
        for row in out:
            k=row[0]
            if k=='CENTER':row[2]=price(b)
            elif k=='J':
                d,a,c=row[1:4]
                row[4]=3*S if a==SP[d] and c==SP[d^2] else 1
            elif k=='GROUP':
                t,m=G[row[1]]
                val=group(t,m)
                row[-2+sweep]=price(val)
                base=O[m] if t>1 or m[0].bit_count()!=2 else min(special,O[m])
                internal=max(internal,val/(len(m)*base))
            elif k=='PAIR':
                l,r,d=row[1:4]
                val=link(l,r,d)
                row[6+sweep]=price(val)
                val+=one(l)*site(r)+one(r)*site(l)
                row[8+sweep]=price(val)
                internal=max(internal,val/(2*min(Y[l,r,d],one(l)*one(r))))
            else:
                assert k=='PORT'
                m=G[row[1]][1]
                row[6+sweep]=price(U*O[m])
        K=internal+2*(b+2*U*beta+3*alpha**2)
        print('uniform charges',sweep,'inside per site, spin, vacuum, K',*[float(v) for v in (internal,alpha,beta,K)])
        full=max(full,K)
    assert all(v>0 for v in (full,special_mark))
    summary=[sp[0],float(special_mark),float(b),1.]
    return out,summary,ceil(full)
def adjust(rows,scale=1<<12):
    out=deepcopy(rows)
    starts={'CENTER':[2],'J':[4],'PAIR':[6,7,8,9],'GROUP':[-2,-1],'PORT':[6,7]}
    for row in out:
        for j in starts[row[0]]:row[j]=(row[j]+scale-1)//scale
    return out
if __name__=='__main__':
    rows,z,sp,meta=record(sys.argv[1])
    _,spec,K=adapt(rows,z,sp)
    print('charges',spec,K)
