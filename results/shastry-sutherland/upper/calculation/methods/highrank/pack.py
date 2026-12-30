"""Join measured arrays and validate row coverage and integer rounding."""
from pairwise import *
from fractions import Fraction
from math import ceil

def read(path,caps):
    f=Path(path)
    if not f.is_absolute():f=(HERE/f).resolve()
    note('input',f,state.digest(f))
    with f.open() as file:
        for line in file:
            z=json.loads(line)
            assert z['state']==og.STATE and z['g']==str(og.G) and z['coeff']==caps
            yield z
def columns0(path,native):
    root=og.HERE
    if native:
        path=D/'k12-native.npz'
        z=np.load(path,allow_pickle=False)
        assert str(z['input_sha256'])==og.SOURCE
        note('WARNING: unverified ordinary file in original gauge')
        def p(k,m):
            return prices(z[k][(slice(None),*m)])
    else:
        path=(root/path).resolve()
        z=np.load(path,allow_pickle=False)
        assert str(z['input_sha256'])==og.SOURCE and str(z['state_sha256'])==og.STATE and str(z['g'])==str(og.G)
        assert str(z['coeff_sha256'])==state.digest(root/'coeff.npz') and str(z['gauge_sha256'])==state.digest(root/'W.npy')
        assert sorted(z['checked_sweeps'].tolist())==[0,1]
        def p(k,m):
            x=z[k+'_i'][(slice(None),*m)].tolist()
            assert min(x)>0 and x==prices(z[k][(slice(None),*m)])
            return x
    note('ordinary',path,state.digest(path))
    one={m:p('one',(m,)) for m in og.MASKS}
    pairs={(m,n,a):p(('horizontal','vertical')[a],(m,n)) for m,n,a in PAIRS}
    return one,pairs

def choose(z,mode):
    x,y=z['raw'],z['modified']
    assert len(x)==len(y)==(4 if z['name']=='pair' else 2) and min(x+y)>0
    if mode=='minimum':return list(map(min,x,y))
    if mode=='plain':return x
    if mode=='modified':return y
    raise KeyError(mode)
def output(args,mode,groups,links,ins,special):
    one,pairs=ins
    ports={}
    rows=[]
    for row in data:
        tag,*z=row
        if tag=='GROUP':
            i,t,*a=z
            m=tuple(a[:-4])
            t0=groups[i]
            assert t==t0['kind'] and m==tuple(t0['masks'])
            o=one[m[0]] if t==1 else t0['ordinary']
            assert len(o)==2 and min(o)>0
            row=row[:-4]+o+choose(t0,mode)
            for j,k,v,*q in t0['ports']:
                if isinstance(v,int):
                    sub=list(m)
                    sub[j]^=1<<k
                    assert v==ID[tuple(sub)]
                    v=one[sub[0]] if t==1 else groups[v]['ordinary']
                assert len(v)==2 and min(v)>=0 and len(q)==10 and min(q)>0
                assert (i,j,k) not in ports
                ports[i,j,k]=v+q
        elif tag=='PORT':
            i,j,k=z[:3]
            row=row[:-12]+ports[i,j,k]
        elif tag=='PAIR':
            m,n,a=z[:3]
            row=row[:-6]+pairs[m,n,a]+choose(links[m,n,a],mode)
        elif tag=='J':
            d,a,b=z[:3]
            bond=(a,b) if d>=2 else (b,a)
            h=state.T.CROSS[d%2].index(bond)
            c=3*(Fraction(1) if h==2 else og.G)
            row=row[:-1]+[ceil(c*SCALE)]
        elif tag=='CENTER':
            row=row[:-1]+[special['centers'][z[0]]]
        else:raise ValueError(tag)
        assert all(type(x)==int and x>=0 for x in row[1:])
        rows.append(row)
    assert len(rows)==1683 and len(ports)==1088
    assert [r[1] for r in rows if r[0]=='CENTER']==[2,3]
    expected=[(d,i,j) for d in (2,3) for i,j in sorted(state.T.CROSS[d%2])]
    assert [tuple(r[1:4]) for r in rows if r[0]=='J']==expected
    assert sum(1 for r in rows if r[0]=='J' and r[-1]==3*SCALE)==2
    return rows

def main(args):
    out=HERE/args.out
    assert out.parent==HERE and not out.exists()
    sig=state.digest(og.HERE/'coeff.npz')
    groups={}
    links={}
    for path in args.files:
        for z in read(path,sig):
            if z['name']=='group':
                i=z['index']
                assert i not in groups
                groups[i]=z
            else:
                assert z['name']=='pair'
                key=tuple(z['pair'])
                assert key not in links
                links[key]=z
    assert sorted(groups)==list(range(489)) and set(links)==set(PAIRS)
    sp=json.loads((HERE/args.special).read_text())
    assert sp['state']==og.STATE and sp['g']==str(og.G) and sp['coeff']==sig
    ins=columns0(args.ordinary,args.native)
    target={mode:output(args,mode,groups,links,ins,sp) for mode in ('minimum','plain','modified')}
    if args.native:
        assert args.out.startswith('forecast')
    out.mkdir()
    for k,v in target.items():
        p=out/(k+'-fit.json')
        with p.open('x') as f:json.dump(v,f,separators=(',',':'))
        with (out/(k+'-meta.json')).open('x') as f:
            json.dump(dict(name=k,special=sp['special'],state=og.STATE,coeff=sig,native=args.native,g=str(og.G)),f)
        note('wrote',p,state.digest(p))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('out')
    p.add_argument('files',nargs='+')
    p.add_argument('--native',action='store_true')
    p.add_argument('--ordinary',default='caps.npz')
    p.add_argument('--special',default='special.json')
    main(p.parse_args())
