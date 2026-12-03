"""Build tiny Cartesian-product test trees independent of the C++ bitboard code."""
from itertools import combinations, product
from pathlib import Path
import subprocess
import sys

BINARY = Path(sys.argv[1]).resolve()


def mask(cells, stride):
    return sum(2 ** (y * stride + x) for y, x in cells)


def placements(shape, n):
    all_cells = set()
    for a, b in product([-1, 1], repeat=2):
        for points in ([(a*y, b*x) for y, x in shape],
                       [(a*x, b*y) for y, x in shape]):
            rows, cols = zip(*points)
            for dy in range(-min(rows), n-max(rows)):
                for dx in range(-min(cols), n-max(cols)):
                    all_cells.add(frozenset((y+dy, x+dx) for y, x in points))
    return sorted(all_cells, key=lambda cells: mask(cells, n))


class Full(Exception):
    pass


def fixture(n, h, w, bounds=None):
    box = list(product(range(h), range(w)))
    board = frozenset(product(range(n), repeat=2))
    roots = []
    for rest in combinations(box[1:], n-1):
        shape = frozenset(rest) | {(0, 0)}
        if max(y for y, _ in shape) != h-1 or max(x for _, x in shape) != w-1:
            continue
        if n % 2:
            imbalance = sum((-1) ** (y+x) for y, x in shape)
            if abs(imbalance) != 1:
                continue
        if bounds and not (bounds[0] <= mask(shape, w) < bounds[1]):
            continue
        roots.append(shape)
    stream = bytearray()
    count = 0
    for shape in sorted(roots, key=lambda cells: mask(cells, w)):
        count += 1
        library = placements(shape, n)

        def rec(occupied):
            if occupied == board:
                raise Full()
            # A mix of constrained and broad pivots exercises internal branching.
            left = board - occupied
            compatible = [p for p in library if occupied.isdisjoint(p)]
            if len(stream) % 4:
                pivot = min(left, key=lambda c: (sum(c in p for p in compatible), c))
            else:
                pivot = max(left)
            stream.append(pivot[0]*n + pivot[1])
            for placement in compatible:
                if pivot in placement:
                    rec(occupied | placement)
        try:
            rec(shape)
        except Full:
            return bytes(stream), count, True
    return bytes(stream), count, False


def run(label, dims, data, expected_rc, text, bounds=()):
    cmd = [str(BINARY), *map(str, dims), "-", *map(str, bounds)]
    p = subprocess.run(cmd, input=data, capture_output=True)
    message = (p.stdout + p.stderr).decode().strip()
    print(f"{label} n,h,w={dims} bounds={bounds} input_bytes={len(data)} rc={p.returncode} {message}")
    if p.returncode != expected_rc or text not in message:
        raise SystemExit(f"failed {label}: expected {expected_rc}, {text}")


for dims, expected in [((3, 2, 2), False), ((5, 2, 3), False),
                       ((5, 3, 3), False), ((13, 2, 7), False), ((2, 2, 2), True),
                       ((4, 2, 2), True), ((13, 1, 13), True),
                       ((13, 13, 1), True), ((1, 1, 1), True)]:
    data, roots, found = fixture(*dims)
    if found != expected:
        raise SystemExit(f"reference contradicted expected result {dims}")
    run("exact-tree", dims, data, int(found), "full tiling reached" if found else
        f"roots={roots} nodes={len(data)} solutions=0")
    if dims == (5, 3, 3):
        run("truncated", dims, data[:-1], 1, "incomplete proof")
        run("extra", dims, data + b'\x00', 1, "trailing byte")
        run("out-of-range", dims, b'\xff' + data[1:], 1, "pivot outside board")
        run("covered", dims, b'\x00' + data[1:], 1, "pivot already covered")
dims = (5, 3, 3)
# Cut at an admitted root, so boundary inclusion is observable.
cut = 283
pieces = []
total_roots = 0
for limits in [(0, cut), (cut, cut+1), (cut+1, 512)]:
    stream, roots, found = fixture(*dims, bounds=limits)
    if found or (limits == (cut, cut+1) and roots != 1):
        raise SystemExit("bad shard fixture")
    run("shard", dims, stream, 0, f"roots={roots} nodes={len(stream)}", limits)
    pieces.append(stream)
    total_roots += roots
whole = b"".join(pieces)
run("adjacent-shards-joined", dims, whole, 0, f"roots={total_roots} nodes={len(whole)}")
run("shard-extra", dims, pieces[0]+pieces[1], 1, "trailing byte", (0, cut))
run("shard-empty", dims, b"", 0, "roots=0 nodes=0", (cut, cut))
run("reversed-bounds", dims, b"", 1, "mask bounds outside", (cut, cut-1))
run("out-of-box-bounds", dims, b"", 1, "mask bounds outside", (0,513))
run("area-too-large-for-bounds", (13, 13, 13), b"", 1, "mask bounds require", (0,1))
print("all controls passed")
