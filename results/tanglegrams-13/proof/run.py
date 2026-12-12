"""Exact maximum tangle crossing number at 13 leaves. See README.md for the proof."""
from functools import cache, lru_cache
from itertools import combinations_with_replacement, count, product
import json

N = 13
SCALE = 1 << N
CAP = N*(N-1)//2 - 2*28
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


def screen(group):
    pairs = []
    for t, u in combinations_with_replacement(group, 2):
        if best(t, u) <= LIMIT and best(u, t) <= LIMIT:
            pairs.append((t, u))
    return pairs


def feasible_vectors(x, y, cap):
    """Attainable score functions whose maximum is at most cap."""
    ids = count()
    tagged = tag(x, ids)
    rows = next(ids)
    length = 1 << rows
    unit = int.from_bytes(bytes([1])*length, 'little')
    # Component j uses sign pattern j. Add a bias of 64 before extracting bytes.
    signs = [int.from_bytes(bytes(2*((j >> i) & 1) for j in range(length)), 'little') - unit
             for i in range(rows)]
    absolute = bytes(abs(i - 64) for i in range(256))
    limit_shift = (127-cap)*unit
    high = 128*unit

    def column(z, terms):
        biased = 64*unit + sum(d*signs[i] for i, d in terms)
        data = biased.to_bytes(length, 'little').translate(absolute)
        return z*unit + int.from_bytes(data, 'little')

    @cache
    def rec(t, u, budget):
        if u == 1:
            return ((0, 0),)
        if u == 2:
            return ((SCALE, unit),)
        _, a, b = nodes[u]
        results = set()
        for l, r, z, terms in cuts(t, size[a]):
            v = cost(z, terms)
            p = best(forget(l), a)
            q = best(forget(r), b)
            if v+p+q > budget:
                continue
            c = column(z, terms)
            for e, left in rec(l, a, budget-v-q):
                for f, right in rec(r, b, budget-v-e):
                    total = c + left + right
                    if not ((total + limit_shift) & high):
                        results.add((v+e+f, total))
        return tuple(results)

    result = rec(tagged, y, cap*SCALE)
    rec.cache_clear()
    return result


# woud420-3, with the right tree relabeled by the inverse matching.
LEFT = (((0, ((1, 2), 3)), (4, (5, (6, (7, 8))))), (((9, 10), 11), 12))
RIGHT = (((8, 10), 2), (((6, 11), 3), ((((9, 1), 4), 7), (12, (0, 5)))))


def orders(tree):
    if isinstance(tree, int):
        yield (tree,)
        return
    for a, b in product(*(orders(child) for child in tree)):
        yield a+b
        yield b+a


def minimum_for_order(right, positions):
    """Return leaf positions and the best crossing count on this right subtree."""
    if isinstance(right, int):
        return [positions[right]], 0
    a, p = minimum_for_order(right[0], positions)
    b, q = minimum_for_order(right[1], positions)
    bad = sum(i > j for i in a for j in b)
    return a+b, p+q+min(bad, len(a)*len(b)-bad)


def witness():
    layouts = list(orders(LEFT))
    labels = list(range(N))
    require(len(layouts) == len(set(layouts)) == 2**(N-1), 'left layout count')
    require(sorted(layouts[0]) == sorted(next(orders(RIGHT))) == labels, 'matching')
    result = min(minimum_for_order(RIGHT, {v:i for i, v in enumerate(order)})[1]
                 for order in layouts)
    print('Left:', str(LEFT).replace(' ', '') + ';')
    print('Right:', str(RIGHT).replace(' ', '') + ';')
    print('Match equal labels. Left orders:', len(layouts), 'minimum:', result)
    return result


def shape(tree):
    if isinstance(tree, int):
        return 1
    a, b = map(shape, tree)
    return 2 if a == b == 1 else join(-1, a, b)


def main():
    lower = witness()
    require(lower == 27, 'attaining example')
    group = shapes(N)[N]
    require(len(set(group)) == len(group) == 983, 'shape count')
    pairs = screen(group)
    print('Shapes:', len(group), 'unordered pairs:', len(group)*(len(group)+1)//2)
    print('Pairs passing both average tests:', len(pairs))
    require(len(pairs) == 99, 'average screen')
    for x, y in pairs:
        require(not feasible_vectors(x, y, CAP), 'a matching survives')
    print(f'Pairs admitting a score vector with maximum at most {CAP}: 0')
    # Positive control. The attaining example must pass the relaxed cap.
    profiles = feasible_vectors(shape(RIGHT), shape(LEFT), CAP+2)
    require(profiles, 'positive control at 24')
    print('Positive control at 24 passed')
    upper = (N*(N-1)//2 - CAP - 2)//2
    require(lower == upper, 'exact interval')
    print(json.dumps({'interval': [str(lower), str(upper)]}))


if __name__ == '__main__':
    main()
