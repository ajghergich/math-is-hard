"""Study the distribution of the checked 12..14 finite bill and its component prices."""
from pathlib import Path
from collections import defaultdict,Counter
import json,sys,hashlib
import numpy as np
F=Path(__file__).resolve().parent
H=F.parent
P=H.parents[2]
sys.path[:0]=[str(H),str(P/'g20')]
import cfinal as f
import bridges20 as bridge
import census as c
def init():
    e=f.engine(c)
    table=f.choose(f.st.read(f.st.ref('g20','patched')))
    c.witness(table,e['fin_data']())
    tab=e['fin_prepare'](table)
    assert f.sha(H/'cfinal1.json')=='e5faca69329672b8398503377a5b867e7050afc8ba757f94ac0554307dc645ed'
    return e,table,tab,f.st.read(H/'cfinal1.json')
def merge(other,data,N,E):
    x,y,z=f.merge(other,data,N,E)
    B=len(x);n=N//B
    gid=data[1]>>20
    assert len(gid)==len(y) and gid[-1]<B
    vals=[]
    for v,w in [(data[6],other[6]),(data[4],other[4]),(data[3],other[3])]:
        order=f.align(data[1],other[1])[N:N+E]-N
        vals.append(np.minimum(v,w[order]))
    split,center,dom=vals
    def total(t):
        return np.bincount(gid[N:N+E],weights=t,minlength=B)
    arr=[y[:N].reshape(B,n).sum(1),total(z),total(center),total(dom)]
    arr.extend(total(t) for t in split.T)
    stack.append(np.column_stack(arr))
    return x,y,z
def run():
    e,rows,tab,base=init()
    e['merge']=merge
    pools=[]
    for w in range(2,7):
        acc=[[0,0,0] for _ in range(3)]
        for n,M in e['fin_graphs'](w,14):
            loc=M!=0
            D=np.bitwise_count(M)
            arm=bridge.bridges(M,n).reshape(len(M),n)
            for tr in range(1+(w!=M.shape[1])):
                stack.clear()
                x,y=f.evaluate(e,M,tr,tab)
                z=np.concatenate(stack)
                for j,u in enumerate([len(x),*c.two_sums(x,y)]):acc[n-12][j]+=u
                cells=(M if not tr else ((M.transpose(0,2,1)&5)<<1)|((M.transpose(0,2,1)&10)>>1))
                for j,a in enumerate(cells):
                    k=np.count_nonzero(D[j]==3);l=np.count_nonzero(D[j]==4)
                    p=int(arm[j].sum())
                    code='.'.join(''.join(format(int(q),'x') for q in h) for h in a)
                    pools.append((n,w,k,l,p,code,int(x[j]),int(y[j]),z[j]))
        assert acc==base['parts'][str(w)][:3]
        c.note('exact matched',w,len(pools))
    names=['n','w','three','four','bridge','code','x','y','parts']
    save={key:np.asarray(items) for key,items in zip(names,zip(*pools))}
    out=F/'probe14.npz'
    with out.open('xb') as h:np.savez_compressed(h,**save)
    print('saved',out,f.sha(out))
    rate=lambda n:(500/499)**n*10**6/2**66
    y=rate(save['n'])*save['y'];x=rate(save['n'])*save['x']
    order=np.argsort(-y)
    print('highest',[(k,float(sum(y[order[:k]]))) for k in (1,4,10,25,50,100,200,500,1000,2000,5000,10000)])
    for i in order[:30]:print(*pools[i][:6],round(float(x[i]),6),round(float(y[i]),6),np.round(rate(pools[i][0])*pools[i][-1],3))
    for k in ('four','three','bridge','w','n'):
        print(k,np.bincount(save[k],weights=y))
    cat=defaultdict(float)
    for i in range(len(y)):cat[pools[i][:4]]+=y[i]
    print('classes',sorted(((round(float(q),5),u) for u,q in cat.items()),reverse=True)[:25])
    print('mark ordinary sums',float(y.sum()),float(x.sum()))
    print('sum of singleton marks, seams, centers, direct seam, split5',np.sum(rate(save['n'])[:,None]*save['parts'],axis=0))
stack=[]
if __name__=='__main__':run()
