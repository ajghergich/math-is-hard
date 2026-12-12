"""All extremal 13-leaf tanglegrams. See README.md for the proof."""
from collections import Counter
from functools import cache, lru_cache
from itertools import combinations_with_replacement, count, product
import hashlib
import json
import sys

N = 13
SCALE = 1 << N
CAP = N*(N-1)//2 - 2*27
LIMIT = CAP * SCALE
# Index 0 is empty, 1 is one leaf and 2 is a surviving original cherry.
# A projected pair of singleton leaves has its own internal node, distinct from 2.
nodes = [None, None, None]
size = [0, 1, 2]


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


@cache
def intern(i, a, b):
    nodes.append((i, a, b))
    size.append(size[a] + size[b])
    return len(nodes) - 1


def join(i, a, b):
    if not a or not b:
        return a or b
    if i == -1 and b < a:
        a, b = b, a
    return intern(i, a, b)


def shapes(n):
    groups = [[], [1], [2]]
    for m in range(3, n + 1):
        group = []
        for k in range(1, m // 2 + 1):
            x, y = groups[k], groups[m-k]
            pairs = combinations_with_replacement(x, 2) if k == m-k else product(x, y)
            group.extend(join(-1, a, b) for a, b in pairs)
        groups.append(group)
    return groups


@cache
def forget(t):
    if t < 3:
        return t
    _, a, b = nodes[t]
    return join(-1, forget(a), forget(b))


def tag(t, ids):
    if t < 3:
        return t
    _, a, b = nodes[t]
    return join(next(ids), tag(a, ids), tag(b, ids))


@cache
def mean(ds):
    sums = [0]
    for d in ds:
        sums = [s+d for s in sums] + [s-d for s in sums]
    require(len(sums) <= SCALE, 'mean denominator')
    return sum(map(abs, sums)) * (SCALE // len(sums))


def cost(z, terms):
    return z*SCALE + mean(tuple(sorted(abs(d) for _, d in terms)))


@lru_cache(maxsize=4000)
def cuts(t, k):
    """Project onto k red leaves and the remaining blue leaves."""
    n = size[t]
    if k == 0:
        return ((0, t, 0, ()),)
    if k == n:
        return ((t, 0, 0, ()),)
    if t == 2:
        return ((1, 1, 1, ()),)
    i, a, b = nodes[t]
    p = size[a]
    out = set()
    for r in range(max(0, k-size[b]), min(k, p)+1):
        d = r*n - k*p
        for (s, u, f, x), (v, w, g, y) in product(cuts(a, r), cuts(b, k-r)):
            terms = x + y + (((i, d),) if d else ())
            out.add((join(i, s, v), join(i, u, w), f+g, terms))
    return tuple(out)


@cache
def options(t, k):
    """For the average only, the cheapest split per projection pair suffices."""
    out = {}
    for a, b, z, terms in cuts(t, k):
        value = cost(z, terms)
        if (a, b) not in out or value < out[a, b]:
            out[a, b] = value
    return tuple((a, b, v) for (a, b), v in out.items())


@cache
def best(t, u):
    """Least scaled average among the matchings from t to u."""
    if u == 1:
        return 0
    if u == 2:
        return SCALE
    _, a, b = nodes[u]
    return min(price + best(l, a) + best(r, b) for l, r, price in options(t, size[a]))


@cache
def code(t):
    if t == 1:
        return 'x'
    if t == 2:
        return '(xx)'
    _, a, b = nodes[t]
    return '(' + ''.join(sorted((code(a), code(b)))) + ')'


@cache
def display(t):
    """Give both children the order used by the printed tree."""
    if t < 3:
        return t
    _, a, b = nodes[t]
    l, r = sorted((a, b), key=code)
    return intern(-2, display(l), display(r))


@lru_cache(maxsize=4500)
def choices(t, k):
    """Keep a red mask. A split of an original cherry has two equivalent choices."""
    n = size[t]
    if k == 0:
        return ((0, t, 0, (), 0),)
    if k == n:
        return ((t, 0, 0, (), (1 << n)-1),)
    if t == 2:
        return ((1, 1, 1, (), 1),)
    i, a, b = nodes[t]
    out = []
    for r in range(max(0, k-size[b]), min(k, size[a])+1):
        d = r*n - k*size[a]
        for (s, u, f, x, j), (v, w, g, y, h) in product(choices(a, r), choices(b, k-r)):
            terms = x + y + (((i, d),) if d else ())
            out.append((join(i, s, v), join(i, u, w), f+g, terms, j | (h << size[a])))
    return tuple(out)


def profile(x, y, cap, recover=False):
    """Count matchings by exact score. Optionally recover representatives."""
    ids = count()
    left = tag(display(x), ids)
    rows = next(ids)
    length = 1 << max(0, rows-1)
    unit = int.from_bytes(bytes([1])*length, 'little')
    signs = [int.from_bytes(bytes(2*((j >> i) & 1) for j in range(length)), 'little') - unit
             for i in range(rows)]
    absolute = bytes(abs(i-64) for i in range(256))
    high = unit*128
    excess = cap - size[y]//2
    if excess < 0:
        return {}, set()

    @cache
    def column(z, terms):
        biased = 64*unit + sum(d*signs[i] for i, d in terms)
        data = biased.to_bytes(length, 'little').translate(absolute)
        return z*unit + int.from_bytes(data, 'little')

    def transitions(t, u, budget):
        _, a, b = nodes[u]
        shift = unit*(127-excess-size[u]//2)
        for l, r, z, terms, mask in choices(t, size[a]):
            v = cost(z, terms)
            p = best(forget(l), forget(a))
            q = best(forget(r), forget(b))
            if v+p+q > budget:
                continue
            c = column(z, terms)
            off = shift + c
            if (off + unit*(size[a]//2 + size[b]//2)) & high:
                continue
            A = l, a, budget-v-q
            for e, L, h in rec(*A):
                sub = off + L
                if (sub + unit*(size[b]//2)) & high:
                    continue
                B = r, b, budget-v-e
                for f, R, g in rec(*B):
                    if (sub + R) & high:
                        continue
                    yield v+e+f, c+L+R, (h*g) << z, mask, A, L, B, R

    @cache
    def rec(t, u, budget):
        if u == 1:
            return ((0, 0, 1),)
        if u == 2:
            return ((SCALE, unit, 2),)
        total = Counter()
        for v, table, m, *_ in transitions(t, u, budget):
            total[v, table] += m
        return tuple((v, t, m) for (v, t), m in total.items())

    @cache
    def trace(state, target):
        # Each word lists source positions in destination order.
        t, u, _ = state
        if u <= 2:
            return (tuple(range(size[u])),)
        words = []
        for _, table, _, mask, A, L, B, R in transitions(*state):
            if table != target:
                continue
            first = [i for i in range(size[t]) if (mask >> i) & 1]
            second = [i for i in range(size[t]) if not ((mask >> i) & 1)]
            for a, b in product(trace(A, L), trace(B, R)):
                words.append(tuple(first[i] for i in a) + tuple(second[i] for i in b))
        return tuple(words)

    state = left, display(y), cap*SCALE
    hist = Counter()
    words = set()
    for v, table, m in rec(*state):
        data = table.to_bytes(length, 'little')
        require(sum(data)*SCALE == v*length, 'table mean')
        hist[max(data)] += m
        if recover:
            words.update(trace(state, table))
    rec.cache_clear()
    column.cache_clear()
    trace.cache_clear()
    return dict(hist), words


def inverse(p):
    q = [0]*len(p)
    for i, v in enumerate(p):
        q[v] = i
    return tuple(q)


@cache
def automorphisms(t, start=0):
    """Images of the leaves under each automorphism of the displayed tree."""
    if t == 1:
        return ((start,),)
    _, a, b = (None, 1, 1) if t == 2 else nodes[t]
    group = []
    for l, r in product(automorphisms(a, start), automorphisms(b, start+size[a])):
        group.append(l+r)
        if a == b:
            group.append(r+l)
    return tuple(group)


def least(t, p):
    """Sort the word within all interchangeable source subtrees."""
    if t == 1:
        return p
    if t == 2:
        return min(p, p[::-1])
    _, a, b = nodes[t]
    l, r = least(a, p[:size[a]]), least(b, p[size[a]:])
    return r+l if a == b and r < l else l+r


def canonical(s, t, p):
    """Minimum word and size of its orbit when the two sides keep their roles."""
    reduced = {least(s, tuple(b[i] for i in p)) for b in automorphisms(t)}
    return min(reduced), len(reduced)*len(automorphisms(s))


def classes(x, y, words, raw):
    """Normalize the orientation to increasing shape code, then allow side exchange."""
    if code(x) <= code(y):
        s, t = display(x), display(y)
        perms = map(inverse, words)
    else:
        s, t = display(y), display(x)
        perms = iter(words)
    label_set = list(range(size[s]))
    orbits = {}
    for p in {least(s, word) for word in perms}:
        require(sorted(p) == label_set, 'permutation')
        rep, mass = canonical(s, t, p)
        orbits[rep] = mass
    require(sum(orbits.values()) == raw, 'orbit mass')
    rows = []
    for p, mass in sorted(orbits.items()):
        if s == t:
            q, other = canonical(s, t, inverse(p))
            require(other == mass and orbits.get(q) == mass, 'inverse class')
            if q < p:
                continue
            copies = 1 if p == q else 2
        else:
            copies = 2
        rows.append((code(s), code(t), p, mass, copies))
    require(sum(z[-1] for z in rows) == len(orbits)*(1 if s == t else 2), 'class count')
    return rows


def splits(t, labels, out):
    if t == 1:
        return {next(labels)}
    _, l, r = (None, 1, 1) if t == 2 else nodes[t]
    a = splits(l, labels, out)
    b = splits(r, labels, out)
    out.append((a, b))
    return a | b


def direct_score(s, t, p):
    """Evaluate one representative from the original trees with no table pruning."""
    left, right = [], []
    require(splits(s, iter(p), left) == splits(t, iter(range(size[t])), right), 'labels')
    totals = [0]*(1 << len(left))
    for c, d in right:
        values = [0]
        for a, b in left:
            w = len(a & c)*len(b & d) - len(a & d)*len(b & c)
            values = [v+w for v in values] + [v-w for v in values] if w else values*2
        totals = [u+abs(v) for u, v in zip(totals, values)]
    return max(totals)


def census():
    group = shapes(N)[N]
    require(len({code(t) for t in group}) == len(group) == 983, 'tree shapes')
    tested = 0
    counts = {}
    examples = []
    for x, y in combinations_with_replacement(group, 2):
        a = best(x, y)
        if a > LIMIT:
            continue
        b = best(y, x)
        if b > LIMIT:
            continue
        tested += 1
        if a < b:
            x, y = y, x
        hist, words = profile(x, y, CAP, recover=True)
        require(set(hist) <= {CAP}, 'matching with a different score at or below the cap')
        if not hist:
            continue
        s, t = sorted((display(x), display(y)), key=code)
        rows = classes(x, y, words, hist[CAP])
        key = code(s), code(t)
        require(key not in counts and rows, 'positive pair')
        counts[key] = hist[CAP], len(rows), sum(r[-1] for r in rows)
        for _, _, p, mass, _ in rows:
            require(direct_score(s, t, p) == CAP, 'representative score')
            require(mass == len(automorphisms(s))*len(automorphisms(t)), 'symmetry')
        examples.extend(rows)
    require(tested == 2661 and len(counts) == 28, 'tested or positive pairs')
    require(len({s for key in counts for s in key}) == 22, 'participating shapes')
    require(sum(a == b for a, b in counts) == 5, 'equal pairs')
    require(sum(r[0] for r in counts.values()) == 2248576, 'bijection sum')
    require(sum(r[2] for r in counts.values()) == 979, 'ordered count')
    require(len(examples) == 506 and sum(x[-1] == 1 for x in examples) == 33, 'exchange count')
    return counts, sorted(examples)


def tables(counts, examples):
    pairs = ['tree_1\ttree_2\tbijections\tclasses_allowing_exchange\tclasses_keeping_sides']
    for (a, b), (m, r, o) in sorted(counts.items()):
        pairs.append(f'{a}\t{b}\t{m}\t{r}\t{o}')
    atlas = ['tree_1\ttree_2\tdestinations\tbijections_per_orientation\torientations']
    for a, b, p, m, k in examples:
        word = ','.join(map(str, p))
        atlas.append(f'{a}\t{b}\t{word}\t{m}\t{k}')
    return {k: '\n'.join(v)+'\n' for k, v in [('pairs', pairs), ('classes', atlas)]}


def main():
    counts, examples = census()
    result = tables(counts, examples)
    digest = {k: hashlib.sha256(v.encode('ascii')).hexdigest() for k, v in result.items()}
    if len(sys.argv) > 1:
        require(sys.argv[1:] in (['--pairs'], ['--classes']), 'unknown argument')
        sys.stdout.write(result[sys.argv[1][2:]])
        return
    print('Tree shapes 983. Unordered pairs 483636. After screening 2661.')
    print('28 pairs attain 27, using 22 shapes. 5 pairs have identical trees.')
    print('2248576 bijections summed over one orientation of each shape pair.')
    print('979 classes keeping the sides, 33 invariant under exchange, 506 allowing exchange.')
    for key, value in digest.items():
        print(key+'.tsv sha256', value)
    optimum = (N*(N-1)//2 - CAP)//2
    print(json.dumps({'interval': [str(optimum), str(optimum)]}))


if __name__ == '__main__':
    main()
