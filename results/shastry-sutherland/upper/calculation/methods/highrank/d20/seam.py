"""Resume completed high-pair charge profiles. Keep the original Gram arithmetic."""
import argparse,sys,re,json,time,inspect,gc
from pathlib import Path
from itertools import product
from types import FunctionType
from build20 import ROOT,generate
import seam_store as store
def work(dev,j,ix):
    Y=pairs.Gram(dev,j)
    path=store.getfile(folder,j)
    start=store.load(path,dev,Y,stamp) if path else 0
    zlist=[z for z in product(range(-4,5),repeat=4) if not sum(z) and z>=tuple(-a for a in z)]
    assert len(zlist)==245
    note('starting seam',j,'profiles ready',start)
    kets={-2:dev.iH@dev.K}
    for v in pairs.spins(dev,j):kets[v]=dev.isp[v,:,None]*dev.K
    saved=time.monotonic()
    for step,z in enumerate(zlist[start:],start+1):
        n=rows=0
        for t,A in pairs.four_columns(dev,j,ix,z,kets):
            rows+=len(A[-1]);n+=1
            Y.add(dev,pairs.legs(15),z,t,A,any(z))
            pairs.singleton(Y,dev,j,z,t,A,any(z))
            del A
        assert rows==pairs.prod(len(dev.idx[z[i]]) for i in range(4) if i!=j)
        stop=args.seconds and time.monotonic()-T0>=args.seconds
        if stop or step in (1,245) or time.monotonic()-saved>=args.period:
            key,volume=store.save(folder,dev,Y,stamp,step)
            note('verified checkpoint',j,step,key,volume,'bytes')
            saved=time.monotonic()
        if stop and step<245:return False
    Y.finish()
    note('verified seam',j,Y.f,pairs.smaller(Y,dev))
    return True

def restore(dev,m,j,ix):
    if m!=15:return pairs.gram(dev,m,j,ix)
    Y=pairs.Gram(dev,j)
    path=store.getfile(folder,j)
    assert path is not None and store.load(path,dev,Y,stamp)==245
    note('restored complete Gram',j,store.sha(path))
    return Y.finish()
def run():
    if args.combine:
        assert not args.ports and args.output
        fn=pairs.main
        call=FunctionType(fn.__code__,dict(fn.__globals__,gram=restore))
        return call(argparse.Namespace(file=args.output,high_only=True,low_only=False,one_seam=None))
    assert args.ports and not args.output
    assert len(set(args.ports))==len(args.ports)
    dev=pairs.Runtime(20)
    pairs.crosscheck(dev)
    ix=pairs.grouped_indices(dev)
    dev.clear();dev.T.clear();pairs.blocks.table.cache_clear();gc.collect()
    for j in args.ports:
        if not work(dev,j,ix):break
        if args.seconds and time.monotonic()-T0>=args.seconds:break
    note('committed profiles, inspect for completion',store.size(folder))
if __name__=='__main__':
    T0=time.monotonic()
    p=argparse.ArgumentParser()
    p.add_argument('d',type=int,choices=[20])
    p.add_argument('label')
    p.add_argument('folder')
    p.add_argument('--ports',nargs='+',type=int,choices=range(4))
    p.add_argument('--seconds',type=int,default=0)
    p.add_argument('--period',type=int,default=50)
    p.add_argument('--output')
    p.add_argument('--combine',action='store_true')
    args=p.parse_args()
    assert re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]*',args.folder)
    assert args.period>=1 and args.seconds>=0
    generate()
    import binding
    sys.path.insert(0,str(ROOT))
    import pairs
    assert Path(pairs.__file__).resolve()==ROOT/'pairs.py'
    assert store.sha(ROOT/'pairs.py')=='a7c300f797185fe08ee410f4538b0219bed4f15d2c54657700d617de7d03bc6e'
    note=pairs.note
    folder=pairs.HERE/args.folder
    stamp=dict(state=binding.og.STATE,g=str(binding.og.G),coeff=store.sha(binding.og.HERE/'coeff.npz'),
               gauge=store.sha(binding.og.HERE/'W.npy'),label=args.label,
               code={f:store.sha(ROOT/f) for f in ['seam.py','seam_store.py','pairs.py','pairwise.py','binding.py','runtime.py','groups.py','blocks.py','kernel.py']})
    tag=folder/'owner.json'
    if not folder.exists():
        assert not args.combine
        folder.mkdir()
        with tag.open('x') as f:json.dump(stamp,f,sort_keys=True)
    assert tag.is_file() and json.loads(tag.read_text())==stamp
    if not args.combine:store.recover(folder)
    run()
