"""Verify proposed edge factors by rational arithmetic on the saved price integers."""
import hashlib,json,sys,math,struct
from ast import literal_eval
from fractions import Fraction as Q
from pathlib import Path
from zipfile import ZipFile

S=1<<60
Z=1<<26
B=1<<28
ROOT=Path(__file__).resolve().parents[1]
DEG=[bin(i).count("1") for i in range(16)]
MASK=[i for i in range(16) if DEG[i]>=2]
PORT=[(i,d) for i in MASK for d in range(4) if i&(1<<d)]
KEY=[(d,i,j) for d in range(2) for i in MASK for j in MASK if i&(4<<d) and j&(1<<d)]
assert len(PORT)==28 and len(KEY)==98
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def panels(path):
    """Load 2^-60 site and contact prices from one archive or one marked table."""
    if path.suffix==".npz":
        def load(f,k,shape):
            x=f.read(k+"_i.npy")
            assert x[:8]==b"\x93NUMPY\x01\x00"
            n=10+struct.unpack("<H",x[8:10])[0]
            assert literal_eval(x[10:n].decode("ascii"))==dict(descr="<i8",fortran_order=False,shape=shape)
            return struct.unpack("<%dq"%math.prod(shape),x[n:])
        with ZipFile(path) as f:
            a=load(f,"one",(2,16))
            c=[load(f,k,(2,16,16)) for k in ("horizontal","vertical")]
            site={i:[a[16*t+i] for t in (0,1)] for i in MASK}
            pair={(d,i,j):[c[d][256*t+16*i+j] for t in (0,1)] for d,i,j in KEY}
    else:
        rows=json.loads(path.read_text())
        site={x[3]:x[-4:-2] for x in rows if x[0]=="GROUP" and x[2]==1}
        pair={(x[3],x[1],x[2]):x[4:6] for x in rows if x[0]=="PAIR"}
    assert set(site)==set(MASK) and set(pair)==set(KEY)
    assert all(len(q)==2 and all(type(v)==int and 0<v<S for v in q) for q in (*site.values(),*pair.values()))
    return site,pair

def ratios(site,pair):
    return {key:[min(Q(1),Q(v*S,site[key[1]][t]*site[key[2]][t])) for t,v in enumerate(pair[key])] for key in KEY}

def expbox(x):
    """Enclose exp on the rational interval from 0 through 10."""
    assert 0<=x<=10
    y=Q(1)
    a=y
    for k in range(1,49):
        a=a*x/k
        y+=a
    return y,y+a*x/49/(1-x/50)

def reward(q):
    # A certified lower bound on -Z log(q).
    b=max(0,math.floor(-math.log(float(q))*Z))
    while expbox(Q(b,Z))[1]*q>1:b-=1
    return b

def rebate(F,step,b,u,v):
    """Return the least charge at either endpoint's knots, rounded down."""
    def val(j,y):
        k,r=divmod(y,step)
        return step*F[j][k] if r==0 else (step-r)*F[j][k]+r*F[j][k+1]
    return min((step*F[a][k]+val(c,b-k*step))//step
               for a,c in ((u,v),(v,u)) for k in range(b//step+1))

def check(rows,doc,display=True):
    r=ratios(*rows)
    assert doc["mode"] in ("common","split")
    common=doc["mode"]=="common"
    step=doc["step"]
    assert type(step)==int and step>0
    parts=doc["parts"]
    assert len(parts)==(1 if common else 2)
    ceiling=doc["ceiling"]
    assert ceiling in (1,2)
    gain={k:0 for k in KEY}
    for t,item in enumerate(parts):
        assert len(item["charges"])==len(PORT) and len(item["reward"])==len(KEY)
        F=dict(zip(PORT,item["charges"]))
        n=len(F[PORT[0]])
        assert n>=2
        for p,h in F.items():
            assert len(h)==n and h[0]==0 and all(type(a)==int for a in h)
            assert all(0<=y-x and ceiling*(y-x)<=step for x,y in zip(h,h[1:]))
        for m in MASK:
            for k in range(1,n):
                assert sum(F[m,d][k] for i,d in PORT if i==m)<=k*step
        for key,b in zip(KEY,item["reward"]):
            d,i,j=key
            assert type(b)==int and 0<=b<=(n-1)*step
            q=math.prod(r[key]) if common else r[key][t]
            assert expbox(Q(b,Z))[1]*q<=1,(key,b)
            gain[key]+=rebate(F,step,b,(i,d+2),(j,d))
    assert len(doc["edges"])==len(KEY)
    h=dict(zip(KEY,doc["edges"]))
    for k,z in h.items():
        assert type(z)==int and 0<z<=B
        assert expbox(Q(gain[k],2*Z))[0]*z>=B,(k,z)
    if display:
        print("PASS exact incidence comparison",doc["mode"],"slope at most",Q(1,ceiling),"steps",n-1,"per part",len(parts),"factors",len(h))
    return h

def verify(path,proposal,damaged=False):
    doc=json.loads(proposal.read_text())
    rows=panels(path)
    assert doc["price_sha256"]==sha(path)
    h=check(rows,doc)
    if damaged:
        def reject(change):
            d=json.loads(proposal.read_text())
            change(d)
            try:check(rows,d,False)
            except AssertionError:return
            raise AssertionError("Accepted damaged proposal")
        reject(lambda d:d["edges"].__setitem__(0,1))
        reject(lambda d:d["parts"][0]["charges"][0].__setitem__(1,2*d["step"]))
        reject(lambda d:d["parts"][0]["reward"].__setitem__(0,10*Z))
        # Counting only the two endpoints can miss a minimum in the middle.
        u,v=(6,2),(3,0)
        ex={u:[0,0,2],v:[0,0,2]}
        assert rebate(ex,2,4,u,v)==0<min(ex[u][-1],ex[v][-1])
        print("PASS rejected underpriced edge, oversized charge, overstated reward and endpoint shortcut")
    print("checked",path,sha(path),proposal,sha(proposal))
    return h
if __name__=="__main__":
    assert __debug__ and len(sys.argv)==3
    verify(Path(sys.argv[1]),Path(sys.argv[2]),True)
