"""Unique translation classes of square-grid three-path graphs."""
from collections import Counter
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import sys

FAST = Path(__file__).resolve().parents[2] / 'fast'
sys.path.insert(0, str(FAST))
from branch_shapes import DIR, adjacency, enumerate_cores, rotated, paths, shift
from budget import polygons


def add(p, step):
    d = DIR[step]
    return p[0] + d[0], p[1] + d[1]


def reverse(word):
    return tuple(step ^ 2 for step in reversed(word))


def path_vertices(word, start=(0, 0)):
    for step in word:
        start = add(start, step)
        yield start


def edge_set(words):
    edges = []
    for word in words:
        vertices = [(0, 0), *path_vertices(word)]
        edges.extend(tuple(sorted(edge)) for edge in zip(vertices, vertices[1:]))
    return shift(edges)


@lru_cache(None)
def core_pairs(perimeter):
    out = []
    for seq in polygons(perimeter):
        if len(seq) != perimeter:
            continue
        word = tuple(j for i, j in seq)
        vertices = [(0, 0), *path_vertices(word)][:perimeter]
        assert len(set(vertices)) == perimeter
        for i, j in combinations(range(perimeter), 2):
            p, q = vertices[i], vertices[j]
            forward = word[i:j]
            backward = reverse(word[j:] + word[:i])
            if p > q:
                p, q = q, p
                forward = reverse(forward)
                backward = reverse(backward)
            a, b = sorted((forward, backward), key=lambda word: (len(word), word))
            forbid = frozenset((u - p[0], v - p[1]) for u, v in vertices)
            target = q[0] - p[0], q[1] - p[1]
            assert all(list(path_vertices(w))[-1] == target for w in (a, b))
            out.append((a, b, target, forbid - {(0, 0), target}))
    return tuple(out)


def continuations(a, b, target, forbid, lower, upper):
    """The third arm is longest, with word order resolving length ties."""
    ban_first = {a[0], b[0]}
    ban_last = {a[-1], b[-1]}
    seen = set(forbid) | {(0, 0)}
    word = []

    def walk(current, left):
        if abs(current[0]-target[0])+abs(current[1]-target[1]) > left:
            return
        if left == 0:
            if current == target and (len(word) > len(b) or tuple(word) > b):
                yield tuple(word)
            return
        if current == target:
            return
        for direction in range(4):
            if not word and direction in ban_first:
                continue
            if left == 1 and direction in ban_last:
                continue
            other = add(current, direction)
            if other in seen or (other == target) != (left == 1):
                continue
            seen.add(other)
            word.append(direction)
            yield from walk(other, left - 1)
            word.pop()
            seen.remove(other)

    for length in range(max(lower, len(b)), upper + 1):
        if (length - sum(target)) % 2:
            continue
        yield from walk((0, 0), length)


def theta_shapes(lower, upper):
    for perimeter in range(4, (2 * upper) // 3 + 1, 2):
        for a, b, target, forbid in core_pairs(perimeter):
            for c in continuations(a, b, target, forbid, lower-perimeter, upper-perimeter):
                yield a, b, c


def controls():
    from collections import Counter
    ours = Counter(edge_set(t) for t in theta_shapes(1, 9))
    assert set(ours.values()) == {1}
    reference = set()
    for shape, (_, cycles) in enumerate_cores():
        if len(cycles) == 3:
            for j in range(4):
                reference.add(shape)
                shape = rotated(shape)
    assert set(ours) == reference
    broken = set(ours) - {min(ours)}
    assert broken != reference
    print('short census', len(ours), 'unique, agrees with older census, missing-shape control rejected', flush=True)


def main():
    import argparse
    p = argparse.ArgumentParser()
    p.add_argument('--through', type=int, default=16)
    a = p.parse_args()
    controls()
    z = Counter(sum(map(len, words)) for words in theta_shapes(1, a.through))
    for e, n in sorted(z.items()):
        print('edges', e, 'classes', n, flush=True)


if __name__ == '__main__':
    main()
