"""Check price selection on K12 checked2 without importing the packer."""
from k12_rows import *
from zipfile import ZipFile
from struct import unpack
from ast import literal_eval

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def parse(buffer):
    def unique(pairs):
        d=dict(pairs)
        assert len(d)==len(pairs)
        return d
    return json.loads(buffer,object_pairs_hook=unique)

def provenance():
    ref=parse((state/'state.json').read_text())
    root=h.parents[1]/'ordinary'
    source=sha(state/'input.npy')
    assert ref['source_sha256']==source and Q(ref['g'])==g
    cap=root/'caps34.npz'
    assert sha(cap)=='c8f7c043ec2a0ae0047d109bf86bd5737fd800dc38f686f41815429855e6b986'
    def read(key):
        b=z.read(key+'.npy')
        assert b[:8]==b'\x93NUMPY\x01\x00'
        e=10+int.from_bytes(b[8:10],'little')
        hdr=literal_eval(b[10:e].decode('ascii'))
        assert hdr['fortran_order'] is False
        if hdr['descr']=='<i8':return hdr['shape'],unpack('<'+'q'*((len(b)-e)//8),b[e:])
        assert hdr['shape']==() and hdr['descr'].startswith('<U')
        return b[e:].decode('utf-32-le')
    with ZipFile(cap) as z:
        assert read('js')=='011100' and read('input_sha256')==source and read('state_sha256')==ref['state_sha256']
        assert read('gauge_sha256')==sha(root/'W.npy') and read('coeff_sha256')==sha(root/'coeff.npz')
        assert read('g')==str(g) and read('checked_sweeps')==((2,),(0,1))
        ordinary={}
        for k,key in enumerate(('one_i','horizontal_i','vertical_i')):
            shape,v=read(key)
            assert shape==((2,16) if k==0 else (2,16,16))
            if k==0:
                for m in masks:ordinary[m]=[v[m+16*s] for s in (0,1)]
            else:
                for a,b,d in pairs:
                    if d+1==k:ordinary[a,b,d]=[v[a*16+b+256*s] for s in (0,1)]
    assert len(ordinary)==109 and min(map(min,ordinary.values()))>0
    return ordinary,dict(g=str(g),coeff=sha(root/'coeff.npz'),state=ref['state_sha256'])

def verify(rows,meta):
    category=check(rows)
    ordinary,stamp=provenance()
    def same(d):
        assert all(d[k]==v for k,v in stamp.items())
        return d
    def read(name):
        return same(parse((h/name).read_text()))
    same(meta)
    assert meta['name']=='minimum' and not meta['native']
    ref=read('special.json')
    assert ref['special']==meta['special']
    assert [max(v[k] for v in ref['singles']) for k in (1,2)]==ref['special'][:2]
    assert max(v[-1] for v in ref['links'])==ref['special'][3]
    log=[parse(x) for x in (state/'local.log').read_text().splitlines() if x.startswith('{')]
    record,=[r for r in log if r['stage']=='verified local reference and responses']
    for i,t in enumerate(('horizontal','vertical')):
        bound=max(abs(Q(x)) for x in record[t])
        assert Q(ref['centers'][2+i],S)>=bound and Q(ref['special'][2])>=bound
    groups={}
    links={}
    for p in ('groups.jsonl','pairs.jsonl'):
        for row in (h/p).read_text().splitlines():
            v=same(parse(row))
            if v['name']=='pair':
                assert p=='pairs.jsonl' and tuple(v['pair']) not in links
                links[tuple(v['pair'])]=v
            else:
                assert v['name']=='group' and v['index'] not in groups
                groups[v['index']]=v
    assert len(groups)==489 and set(links)==pairs
    spins=read('spin-all.json')
    cuts={(i,p,k,a):(u,v) for i,p,k,a,u,v in spins['rows']}
    assert spins['name']=='spin' and len(cuts)==len(spins['rows'])==1856
    polar=read('polar15.json')
    assert polar['name']=='rotation'
    extra={(r['m'],r['n'],r['a']):r['upper'] for r in polar['rows']}
    assert len(extra)==len(polar['rows'])==44
    assert set(extra)=={q for q in pairs if q[0].bit_count()+q[1].bit_count()>=6}
    four=polar['four']
    assert set(four)=={'0','1','2','3'} and all(len(d)==3 for d in four.values())
    normal={}
    for i,v in groups.items():normal[i]=ordinary[v['masks'][0]] if v['kind']==1 else v['ordinary']
    count=Counter()
    for row in rows:
        tag,*v=row
        if tag=='CENTER':
            assert v[1]==ref['centers'][v[0]]
        elif tag=='PAIR':
            key=tuple(v[:3])
            rec=links[key]
            assert v[3:5]==ordinary[key]
            for t,y in enumerate(v[5:]):
                z=min(rec['raw'][t],rec['modified'][t])
                if key in extra:z=min(z,extra[key][t//2])
                assert y==z
        elif tag=='GROUP':
            i,t,*q=v
            rec=groups[i]
            assert (t,q[:-4])==(rec['kind'],rec['masks']) and q[-4:-2]==normal[i]
            for s,y in enumerate(q[-2:]):
                z=min(rec['raw'][s],rec['modified'][s])
                if rec['masks']==[15]:z=min(z,*(d['-2'][s] for d in four.values()))
                assert y==z
        elif tag=='PORT':
            i,p,k,*z=v
            rec=groups[i]
            port,=[r for r in rec['ports'] if r[:2]==[p,k]]
            vac=port[2]
            if type(vac)==int:
                sub=list(rec['masks'])
                sub[p]^=1<<k
                assert sub==groups[vac]['masks']
                vac=normal[vac]
            assert z[:2]==vac and z[2:4]==port[3:5]
            for a in range(4):
                recs=cuts.pop((i,p,k,a),(None,None))
                if rec['masks']==[15] and str(a) in four[str(k)]:
                    recs=four[str(k)][str(a)]
                    count['four']+=1
                for s,x in enumerate(recs):
                    initial=port[5+2*a+s]
                    if x is not None:
                        assert initial!=31<<58 and x>0
                        count['spin']+=int(x<initial)
                    assert z[4+2*a+s]==(initial if x is None else min(initial,x))
        else:assert tag=='J'
    assert not cuts and count==dict(four=8,spin=2754+16)
    return category,count

if __name__=='__main__':
    path=h/'checked2/minimum-fit.json'
    rows=parse(path.read_text())
    meta=parse(path.with_name('minimum-meta.json').read_text())
    print(sha(path),verify(rows,meta))
    for label,tag in [('changed price','PAIR'),('changed exposure','PORT')]:
        k=next(i for i,r in enumerate(rows) if r[0]==tag)
        copy=rows.copy()
        copy[k]=rows[k].copy()
        copy[k][-1 if tag=='PAIR' else 6]-=1
        try:verify(copy,meta)
        except AssertionError:print('rejected',label)
        else:raise AssertionError(label)
