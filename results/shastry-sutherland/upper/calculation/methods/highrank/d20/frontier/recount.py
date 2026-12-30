"""Re-enumerate chains from their middle site, extend backwards and replay the full census."""
from cap import *
import resource
turn=np.full((16,4),-1,np.int32)
for m in range(16):
    if m.bit_count()==2:
        i,j=(d for d in range(4) if m>>d&1)
        turn[m,i]=j
        turn[m,j]=i
def from_middle(table,v,a,b,d,ed):
    N=len(v)
    adj=np.full((N,4),-1,np.int32)
    adj[a,d+2]=b
    adj[b,d]=a
    deg2=np.bitwise_count(v)==2
    mid,l=np.nonzero((adj>=0)&deg2[:,None])
    if not len(mid):return
    mid=mid.astype(np.int32);l=l.astype(np.int32)
    r=turn[v[mid],l]
    x=adj[mid,l];y=adj[mid,r]
    good=deg2[x]&deg2[y]
    if not np.any(good):return
    x=x[good];y=y[good];mid=mid[good];l=l[good];r=r[good]
    z=np.column_stack((x,mid,y))
    west=turn[v[x],l^2];east=turn[v[y],r^2]
    word=(west^2)*64+(l^2)*16+r*4+east
    for n in range(3,7):
        rid=table[n][word]
        q=np.flatnonzero(rid>0)
        if len(q):
            # Reverse the insertion order as well as the construction order.
            q=q[::-1]
            tr=z[q]
            j=np.arange(len(q),dtype=np.int32).repeat(2)
            f0=np.stack([west[q],east[q]],axis=1).ravel()
            edges=np.stack([ed[tr[:,0],west[q]],ed[tr[:,-1],east[q]]],axis=1).ravel()
            assert np.all(edges>=0)
            yield tr,rid[q],j,edges,f0
        if n==6:break
        p=adj[z[:,0],west]
        keep=np.flatnonzero(deg2[p])
        if not len(keep):return
        w=p[keep]
        west=turn[v[w],west[keep]^2]
        assert west.min()>=0
        word=(west^2)*(4**(n+1))+word[keep]
        east=east[keep]
        z=np.column_stack([w,z[keep]])
def run():
    e,rows,tab,old=initialize(F/'chain6.jsonl',6,'twirl')
    e['finder']=from_middle
    full=F/'full17.json'
    assert f.sha(full)=='e6ee84d8f3b27f83e3982c4cbc23b8e1a756319839241d6318b29b9f96a1d37f'
    evidence=json.loads(full.read_text())
    small=F/'short-paths.json'
    assert f.sha(small)=='1ea2c18fce8d37e426982bff5c246ce9208d40846d18219a25ad686c7ae15a09'
    cases={}
    for w in range(2,5):
        for n,M in e['fin_graphs'](w,11):
            for tr in range(1+(w!=M.shape[1])):
                X,Y=f.evaluate(e,M,tr,tab)
                for j,m in enumerate(M):
                    k=c.tag(m,tr)
                    assert k not in cases
                    cases[k]=[n,int(X[j]),int(Y[j])]
    assert c.digest(sorted(cases))==c.SMALL
    assert [cases[k] for k in sorted(cases)]==json.loads(small.read_text())['items']
    c.note('all 513 small keys and prices matched')
    count=0
    for w in range(2,8):
        acc=[[0]*3 for _ in range(6)]
        for n,M in e['fin_graphs'](w,17):
            for tr in range(1+(w!=M.shape[1])):
                x,y=f.evaluate(e,M[::-1],tr,tab)
                for j,z in enumerate([len(x),*c.two_sums(x,y)]):acc[n-12][j]+=z
                assert resource.getrusage(resource.RUSAGE_SELF).ru_maxrss<1000000000
                count+=len(x)
        assert acc==evidence['parts'][str(w)]
        c.note('all counts and both grid sums at width',w,'matched; rows',count)
    assert count==1986062
    print('PASS independent path enumeration and reverse-order replay through 17')
if __name__=='__main__':run()
