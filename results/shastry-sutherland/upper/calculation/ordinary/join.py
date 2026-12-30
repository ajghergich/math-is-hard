"""Merge independently checked K12 sweep tables and tighter contacts on the same gauge."""
from checker import *

def read(path):
    with np.load(path,allow_pickle=False) as z:
        sw=z['checked_sweeps'].tolist()
        assert sw in ([0,1],[0],[1])
        assert str(z['state_sha256'])==STATE and str(z['js'])=='011100'
        assert str(z['input_sha256'])==SOURCE and str(z['g'])==str(G)
        assert str(z['coeff_sha256'])==sha(HERE/'coeff.npz') and str(z['gauge_sha256'])==sha(HERE/'W.npy')
        tab={k:z[k] for k in arrs()}
        check_arrays(tab,sw)
        for k,v in to_integer(tab).items():
            assert z[k].dtype==np.int64 and np.array_equal(z[k],v)
    return tab,sw

def add_dense(tab,d):
    assert set(d)=={'state','coeff','records'} and d['state']==STATE and d['coeff']==sha(HERE/'coeff.npz')
    seen=set()
    assert d['records']
    for s,a,m,n,v in d['records']:
        assert all(type(i)==int for i in (s,a,m,n)) and s in (0,1) and a in (0,1)
        assert valid(a,m,n) and 15 in (m,n) and min(len(legs(m)),len(legs(n)))>=3
        assert type(v)==float and 0.<v<1.
        key=(a,m,n)
        assert (s,key) not in seen
        seen.add((s,key))
        name,ix=loc(key)
        prev=val(tab,key,s)
        tab[name][(s,)+ix]=min(prev,v)
        note('extra',s,key,'price',v,'previous',prev)
def merge(paths):
    tab=arrs()
    done=set()
    for p in paths:
        assert p.parent==HERE
        note('source',p.name,sha(p))
        if p.suffix=='.npz':
            src,sw=read(p)
            assert done.isdisjoint(sw)
            for name in tab:tab[name][sw]=src[name][sw]
            done.update(sw)
        else:
            assert done=={0,1} and p.suffix=='.json'
            add_dense(tab,json.loads(p.read_text()))
    assert done=={0,1}
    check_arrays(tab,[0,1])
    return tab

def compare(a):
    ref=native()
    summary={}
    for k in sorted(expected(),key=str):
        cls='site'+str(len(legs(k))) if isinstance(k,int) else ''.join(map(str,sorted(map(lambda v:len(legs(v)),k[1:]))))
        ratio=sqrt((val(a,k,0)*val(a,k,1))/(clip_native(ref,k,0)*clip_native(ref,k,1)))
        summary.setdefault(cls,[]).append((ratio,k))
    for cls in sorted(summary):
        values=summary[cls]
        note('vs native',cls,'cases',len(values),'median',np.median([x for x,k in values]),'max',max(values))
def main():
    p=argparse.ArgumentParser()
    p.add_argument('inputs',nargs='+')
    p.add_argument('--label',default='caps')
    p.add_argument('--verify')
    args=p.parse_args()
    tab=merge([HERE/name for name in args.inputs])
    compare(tab)
    save(tab,[0,1],args.label,args.verify)
    note('complete',22,'sites',196,'ordered contacts')
if __name__=='__main__':main()
