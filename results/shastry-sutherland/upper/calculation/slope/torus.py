"""Check the 4 by 4 periodic Heisenberg slope bound with integer arithmetic."""
from fractions import Fraction
from itertools import combinations


def rows():
    # The 4-cycle has Gray labels 00,01,11,10. The torus is the 4-cube.
    edges = [(i, i ^ t) for i in range(16) for t in (1, 2, 4, 8) if not (i & t)]
    assert len(edges) == 32
    masks = [sum(1 << i for i in a) for a in combinations(range(16), 8)]
    assert len(masks) == 12870
    # Assign a common coordinate to each orbit. Check the row sums for every mask.
    maps = [[j ^ 1 for j in range(16)], [(2*j % 16) + j//8 for j in range(16)],
            [(j & 12) + (j & 1)*2 + ((j >> 1) & 1) for j in range(16)]]
    group = {}
    k = 0
    for start in masks:
        if start in group:
            continue
        group[start] = k
        todo = [start]
        while todo:
            s = todo.pop()
            ones = [j for j in range(16) if s >> j & 1]
            for t in [65535-s] + [sum(1 << p[j] for j in ones) for p in maps]:
                if t not in group:
                    group[t] = k
                    todo.append(t)
                assert group[t] == k
        k += 1
    assert len(group) == 12870
    matrix = [None] * k
    for s in masks:
        i = group[s]
        v = [0] * k
        for j, h in edges:
            if ((s >> j) ^ (s >> h)) & 1:
                v[i] += 1
                v[group[s ^ (1 << j) ^ (1 << h)]] += 1
        assert 0 < sum(v) <= 64
        compact = [(j, x) for j, x in enumerate(v) if x]
        if matrix[i] is not None:
            assert compact == matrix[i]
        matrix[i] = compact
    return matrix


def apply(matrix, v):
    return [sum(x * v[j] for j, x in row) for row in matrix]


def certify(matrix, v, bound):
    assert len(matrix) == len(v) and min(v) > 0
    # H after a sublattice sign change equals 8 I - B/2. Request H/16 >= -bound.
    return all(y <= (16 + 32*bound) * x for x, y in zip(v, apply(matrix, v)))


def main():
    matrix = rows()
    v = [1]*len(matrix)
    bound = Fraction(701781, 10**6)
    assert not certify(matrix, v, bound)
    for _ in range(256):
        v = apply(matrix, v)
    assert certify(matrix, v, bound)
    assert not certify(matrix, v, Fraction(7, 10))
    print("periodic order 4, sectors tested 12870 rows, orbit count", len(matrix))
    print("square bond energy per spin >=", -bound, "rejected uniform and -0.7")
    for g in [Fraction(339, 500), Fraction(3389, 5000)]:
        d = g*bound-Fraction(3, 8)
        print("at", g, "D <", d, float(d))


if __name__ == '__main__':
    assert __debug__
    main()
