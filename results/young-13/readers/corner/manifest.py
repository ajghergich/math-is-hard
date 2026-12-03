"""List all corner-tuple orbit representatives, one tuple per line."""
import argparse
from collections import Counter
from itertools import product
import sys


def turn(code, rc):
    r, c = rc
    if code & 4:
        r, c = c, r
    return (1 - r if code & 2 else r, 1 - c if code & 1 else c)


CORNERS = tuple(product(range(2), repeat=2))
PERM = tuple(tuple(CORNERS.index(turn(code, p)) for p in CORNERS)
             for code in range(8))
COMPOSE = tuple(tuple(PERM.index(tuple(a[i] for i in b)) for b in PERM)
                for a in PERM)
INVERSE = tuple(row.index(0) for row in COMPOSE)


def reroot(triple, square):
    orientations = (0,) + triple
    roots = []
    for s, perm in enumerate(PERM):
        old_root = perm.index(0)
        anchor = orientations[old_root]
        if not square and (s ^ anchor) & 4:
            continue
        changed = [None] * 4
        for i, code in enumerate(orientations):
            right = COMPOSE[INVERSE[anchor]][INVERSE[s]]
            changed[perm[i]] = COMPOSE[COMPOSE[s][code]][right]
        if changed[0] != 0:
            raise RuntimeError("new corner prototype is not identity")
        roots.append(tuple(changed[1:]))
    if len(roots) != (8 if square else 4):
        raise RuntimeError("wrong number of eligible board maps")
    return frozenset(roots)


def representatives(square):
    orbits = {t: reroot(t, square) for t in product(range(8), repeat=3)}
    for t, orbit in orbits.items():
        if t not in orbit or any(orbits[image] != orbit for image in orbit):
            raise RuntimeError(f"inconsistent orbit of {t}")
    reps = sorted({min(orbit) for orbit in orbits.values()})
    sizes = Counter(len(orbits[rep]) for rep in reps)
    if sum(size * count for size, count in sizes.items()) != 512:
        raise RuntimeError("incomplete 512-tuple partition")
    return reps, dict(sorted(sizes.items()))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("n", "h", "w"):
        p.add_argument(name, type=int)
    p.add_argument("--start", default=0, type=int)
    p.add_argument("--stop", type=int)
    a = p.parse_args()
    if not 2 <= a.h <= a.w < a.n:
        p.error("require 2 <= H <= W < N")
    reps, counts = representatives(a.h == a.w)
    stop = len(reps) if a.stop is None else a.stop
    if not 0 <= a.start <= stop <= len(reps):
        p.error("invalid half-open index range")
    print(f"covered=512 representatives={len(reps)} orbit_size_counts={counts} "
          f"start={a.start} stop={stop}", file=sys.stderr)
    for row in reps[a.start:stop]:
        print(*row)


if __name__ == "__main__":
    main()
