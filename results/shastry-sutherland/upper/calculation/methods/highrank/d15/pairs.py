"""Bound link and joint marks by charge, with a direct low-order comparison."""
from pairwise import *
from binding import LABEL
import blocks
from build import BASE,ROOT,sha
BAND=3*QMAX
assert sha(ROOT/'pairwise.py')=='50fd5f7fa5fd2977e77a29edee3312b9278e5b52df658bf8be9e23a69b0a0c0a'
def charges(dev,A,B,k):
    assert A.j==k and B.j==k-2
    parts=[(-1,-1,-dev.ib[k]),(-4,-3,-1),(-3,-4,-1),*dev.contact(k)]
    channel=[(a,b,float(z)) for a,b,z in parts+[(-1,-2,1),(-2,-1,1)]]
    assert len(set((a,b) for a,b,z in channel))==len(channel)==8
    r=np.zeros((2,2,2*BAND+1))
    for s in range(2):
        slices=defaultdict(list)
        for (c,i),H in B.traces[s].items():slices[c].append((i,H))
        for (c,i),G in A.traces[s].items():
            terms=[(a,b,z) for a,b,z in channel if c==0 or (a not in (-3,-4) and b not in (-3,-4))]
            for j,H in slices[c]:
                allv=link=0.
                assert abs(i+j)<=BAND
                for l,(a,b,x) in enumerate(terms):
                    for u,v,y in terms[:l+1]:
                        t=x*y*float(np.vdot(G[a,u],H[b,v]))
                        if (a,b)!=(u,v):t*=2
                        allv+=t
                        if l<len(terms)-2:link+=t
                r[s,0,BAND+i+j]+=link
                r[s,1,BAND+i+j]+=allv
    costs=[]
    assert np.max(np.abs(r-r[:,:,::-1]))<1.e-8 and r.min()>-1.e-9
    for i in range(2):
        terms=channel[:-2] if i==0 else channel
        val=sum(c*z*float(np.sum(A.Z[a,u]*B.Z[b,v])) for a,b,c in terms for u,v,z in terms)
        assert max(abs(r[:,i].sum(axis=1)-val))<1.e-8 and val>0.
        p=sum(abs(z)*A.f[a]*B.f[b] for a,b,z in terms)
        err=1.2e-5
        d=1.0001*(sum(abs(z)*err*(A.f[a]+B.f[b]+err) for a,b,z in terms)+2.e-9*p+1.e-17)
        for a in r[:,i]:
            costs.append(sqrt(max(0.,max(a))+5.e-9*p*p+1.e-22)+d)
    return r,prices(costs)

def check(dev,m,n,d,totals):
    ms=(m,n)
    net=network(((0,0),near((0,0),d+2)),ms)
    ext={q:j for p,l,w in net for q,j in w.items()}
    run=dev.group([list(L) for _,L,_ in net],ms,True)
    peak=0.
    for z,h in enumerate((-2,-1)):
        X,f,r,L=run(h)
        D=[ext[q] for q in L]
        A=dev.apply(X,D)
        for s,ori in enumerate(sweeps):
            u=np.zeros(2*BAND+1)
            for key,V in A.items():
                w=sum(a for j,a in zip(D,key) if j in ori)
                u[BAND+w]+=float(np.vdot(V,V))
            peak=max(peak,float(np.max(np.abs(u-totals[s,z]))))
    assert peak<1.e-8,(m,n,d,peak)
    return peak

def smaller(G,dev):
    j=G.j
    tab={}
    b=2*QMAX
    for name in (-2,*spins(dev,j)):
        vals=[]
        for r in G.masses[name]:
            f=sqrt(max(r.sum(),0.))
            assert norm(r-r[::-1])<1.e-8 and .01<f<10.
            if name==-2:
                d=float(np.sum((dev.W[j].T@dev.W[j])*G.Z[-2,-2]))
                assert abs(d-r.sum())<1.e-8
                v=r[b:]-np.r_[r[b+1:],0.]
                assert min(v)>-1.e-8
                e=5.e-5
                vals.append(sqrt(max(v)+4.e-6+2.01*e*(f+e)))
            else:
                assert abs(f*1.000001-G.f[name])<1.e-8
                vals.append(sqrt(max(r)+4.e-6)+1.21e-5)
        tab[name]=prices(vals)
        note('charge singleton',j,name,'total',f,'caps',vals)
    return tab

def singleton_row(dev,G,tab):
    z=four(dev,G)
    z['modified']=[min(p) for p in zip(z['raw'],*(x[-2] for x in tab))]
    for port in z['ports']:
        k=port[1]
        for i in spins(dev,k):
            j=5+2*i
            port[j:j+2]=list(map(min,port[j:j+2],tab[k][i]))
    return z

def reference():
    if DIM!=12:return {}
    assert LABEL=='a12'
    p=BASE/'runs/d12/a12/pairs.jsonl'
    return {tuple(row['pair']):row for row in map(json.loads,p.read_text().splitlines()) if row['name']=='pair'}

def main(args):
    path=HERE/args.file
    assert path.parent==HERE and path.suffix=='.jsonl' and not path.exists()
    dev=Runtime(20)
    crosscheck(dev)
    ix=grouped_indices(dev)
    high=[]
    tab=[]
    if not args.low_only:
        dev.clear()
        dev.T.clear()
        gc.collect()
        for j in range(4) if args.one_seam is None else (args.one_seam,):
            y=gram(dev,15,j,ix)
            high.append(y)
            tab.append(smaller(y,dev))
            note('Gram',15,j,y.f)
        if args.one_seam is not None:
            note('pilot, no rows written')
            return
        for m in og.MASKS[:-1]:dev.T[m]=blocks.projected(dev,m)
    old=reference()
    count=short_count=0
    peak=diff=0.
    stats=defaultdict(list)
    with path.open('x') as f:
        def write(label,z):
            print(json.dumps(summary(dev,label,z),separators=(',',':'),allow_nan=False),file=f,flush=True)
        if high:write('group',singleton_row(dev,high,tab))
        cache={}
        def get(m,j):
            if m==15:return high[j]
            if (m,j) not in cache:cache[m,j]=gram(dev,m,j,ix)
            return cache[m,j]
        for axis in range(2):
            for m,n,a in PAIRS:
                if a!=axis:continue
                if args.low_only and 15 in (m,n):continue
                if args.high_only and 15 not in (m,n):continue
                A,B=get(m,a+2),get(n,a)
                direct=prices(direct_mark(dev,A,B,a))
                R,new=charges(dev,A,B,a+2)
                if m.bit_count()+n.bit_count()<=5:
                    row=short(dev,m,n,a)
                    assert all(x<=y for x,y in zip(row['raw'],direct))
                    peak=max(peak,check(dev,m,n,a,R))
                    short_count+=1
                else:
                    row=dict(pair=[m,n,a],raw=direct,modified=list(map(min,direct,new)))
                    kind=tuple(sorted((m.bit_count(),n.bit_count())))
                    stats[kind].append(np.array(new)/np.array(direct))
                if old:
                    v=old[m,n,a]
                    assert v['state']==og.STATE and v['coeff']==state.digest(og.HERE/'coeff.npz')
                    diff=max(diff,max(abs(x-y) for x,y in zip(row['raw'],v['raw']))/SCALE)
                    assert diff<4.e-4,(diff,m,n,a)
                count+=1
                write('pair',row)
            note('pair count, short, direct charge discrepancy, A12 raw difference',count,short_count,peak,diff)
            cache.clear()
            dev.clear()
            gc.collect()
    assert count==(72 if args.low_only else 26 if args.high_only else 98)
    assert short_count==(0 if args.high_only else 54)
    for kind,r in sorted(stats.items()):
        note('charge ratios',kind,np.quantile(r,[0,.5,1],axis=0))
    note('done',count,'pairs',state.digest(path))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('file')
    q=p.add_mutually_exclusive_group()
    q.add_argument('--low-only',action='store_true')
    q.add_argument('--high-only',action='store_true')
    q.add_argument('--one-seam',type=int,choices=range(4))
    main(p.parse_args())
