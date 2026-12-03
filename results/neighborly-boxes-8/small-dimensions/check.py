"""Check the smaller-dimensional upper bounds from the supplied decision trees."""
import gzip
from itertools import combinations, product
from pathlib import Path
from struct import iter_unpack

HERE = Path(__file__).resolve().parent
POP = getattr(int, 'bit_count', lambda z: bin(z).count('1'))
FLIP = str.maketrans('01', '10')


def conflicts(a, b):
    return sum((x, y) in (('0', '1'), ('1', '0')) for x, y in zip(a, b))


def split_case(d, size, prev):
    least_side = size - prev
    return [r for r in range(1, d+1) if size <= 2**r and r*(least_side+1) <= 2*(size-1)]


def replay(d, size, previous, support, raw, symmetry=True):
    root = '0'*support + '*'*(d-support)
    rest = (''.join(chars) for chars in product('*01', repeat=d))
    rest = (v for v in rest if d - v.count('*') <= support and conflicts(v, root) in (1, 2))
    words = [root] + sorted(rest, key=lambda v: (-v.count('*'), v))
    full = (1 << len(words))-1
    sides = [sum(1 << i for i, u in enumerate(words) if u[j] == x) for j in range(d) for x in '01']
    adjacent, private = [], []
    for u in words:
        opposing = [0 if x == '*' else sides[2*j + int(x=='0')] for j,x in enumerate(u)]
        zero, one, two = full, 0, 0
        for hits in opposing:
            # Count the coordinates in which each candidate conflicts with u.
            # Vertices move up one group on a hit. Counts over two drop out.
            zero, one, two = zero & ~hits, (one & ~hits) | (zero & hits), (two & ~hits) | (one & hits)
        adjacent.append(one | two)
        private.append([one & hits for hits in opposing])
    # Literal word-pair checks of both compiled graph relations on an evenly spaced sample.
    sample = range(0,len(words),max(1,len(words)//31))
    for i, j in product(sample,repeat=2):
        oppositions = [k for k in range(d) if {words[i][k],words[j][k]}=={'0','1'}]
        assert bool(adjacent[i] & (1<<j)) == (len(oppositions) in (1,2))
        for k in range(d):
            assert bool(private[i][k] & (1<<j)) == (oppositions == [k])
    entries = iter(iter_unpack('<H',raw))
    visited = 0

    def orbit(chosen, new):
        columns = [''.join(words[i][j] for i in (*chosen, new)) for j in range(d)]
        return tuple(sorted(min(c,c.translate(FLIP)) for c in columns))

    def check(pool, chosen, taken):
        nonlocal visited
        assert len(chosen) < size
        entry = next(entries,None)
        assert entry is not None, 'certificate ended early'
        group, = entry
        visited += 1
        if group == 0:
            domain, need = full, size-len(chosen)
        elif group <= 2*d:
            domain = sides[group-1]
            need = size - previous - POP(domain & taken)
        else:
            i, j = divmod(group-1-2*d,d)
            assert i in chosen and words[i][j] != '*'
            domain = private[i][j]
            need = 1-POP(domain & taken)
        assert need > 0
        remaining = pool & domain
        # Each greedy group is independent. At most need-1 clique vertices can
        # occur in their union. An extension must take a surviving vertex.
        for _ in range(need-1):
            if not remaining:break
            can_color=remaining
            while can_color:
                bit = can_color & -can_color
                v=bit.bit_length()-1
                remaining ^= bit
                can_color &= ~(bit | adjacent[v])
        seen = set()
        while remaining:
            v = remaining.bit_length()-1
            bit = 1 << v
            remaining ^= bit
            if symmetry and len(chosen) <= 3:
                key=orbit(chosen,v)
                if key in seen:continue
                seen.add(key)
            else:
                pool ^= bit
            check(pool & adjacent[v],chosen+(v,),taken|bit)

    check(adjacent[0], (0,), 1)
    assert next(entries,None) is None,'extra certificate entries'
    return visited


CASES = [(5,13,9), (6,17,12), (7,22,16)]


def check_all():
    if not __debug__:raise RuntimeError('run Python with assertions enabled')
    # n(2,3)<=6 follows by counting singleton cubes and their antipodes.
    assert split_case(4,10,6)==[]
    print('d=4 no possible largest support')
    for d,n,b in CASES:
        for r in split_case(d,n,b):
            path=HERE/f'd{d}-r{r}.bin.gz'
            with gzip.open(path,'rb') as stream:raw=stream.read()
            nodes=replay(d,n,b,r,raw)
            print(f'd={d} size={n} largest support={r} verified {nodes} nodes',flush=True)
            if d==5:
                try:replay(d,n,b,r,raw[:-2])
                except AssertionError:pass
                else:raise AssertionError('damaged certificate passed')
    good=('000','110','100','010','1*1','0*1')
    assert all(conflicts(a,b) in (1,2) for a,b in combinations(good,2))
    assert conflicts('000','111')==3 and conflicts('00*','0*0')==0
    print('accepted six-word control, rejected zero and three conflicts, rejected truncated certificate')


if __name__=='__main__':check_all()
