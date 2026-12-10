"""Generate whole V footprints, the square action, and the arithmetic checks."""

from collections import Counter
from functools import lru_cache
from itertools import product


SIDE = 44
LAST = SIDE - 1
CELLS = tuple(product(range(SIDE), repeat=2))
BOARD = frozenset(CELLS)
CORNERS = ((0, 0), (0, LAST), (LAST, LAST), (LAST, 0))
TRANSFORMS = tuple(product((False, True), repeat=3))
QUADRANTS = tuple(frozenset(p for p in CELLS if max(abs(p[0] - r), abs(p[1] - c)) < 22)
                  for r, c in CORNERS)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def cell_id(cell):
    row, col = cell
    return SIDE * row + col


def hole(cell):
    return 7057 + cell_id(cell)


def square(width):
    return frozenset(product(range(width), repeat=2))


def transform(point, swap, flip_rows, flip_cols):
    row, col = point[::-1] if swap else point
    return (LAST - row if flip_rows else row, LAST - col if flip_cols else col)


def move(points, action):
    return frozenset(transform(p, *action) for p in points)


def transpose(points):
    return tuple(sorted((c, r) for r, c in points))


def half_turn(point):
    return LAST - point[0], LAST - point[1]


@lru_cache(maxsize=8)
def box_tiles(size=SIDE):
    """Use row-major box origin, then the elbow's row and column offsets."""
    return tuple(
        tuple(sorted({(r + u, c + j) for j in range(3)} | {(r + j, c + v) for j in range(3)}))
        for r, c, u, v in product(range(size - 2), range(size - 2), (0, 2), (0, 2))
    )


@lru_cache(maxsize=8)
def arm_tiles(size=SIDE):
    """Independently generate each five-cell footprint from its elbow."""
    return frozenset(
        frozenset(((r, c), (r + u, c), (r + 2*u, c), (r, c + v), (r, c + 2*v)))
        for r, c, u, v in product(range(size), range(size), (-1, 1), (-1, 1))
        if 0 <= r + 2*u < size and 0 <= c + 2*v < size
    )


def touching(tiles, region):
    return {i for i, footprint in enumerate(tiles, 1) if region.intersection(footprint)}


def check_invariants(tiles, weight=lambda ax, p: 2 * p[1 - ax] + 1):
    for axis in (0, 1):
        stripes = [{p for p in CELLS if p[axis] % 3 == residue} for residue in range(3)]
        require([len(s) for s in stripes] == [660, 660, 616], "wrong stripe areas")
        require([sum(weight(axis, p) for p in s) % 4 for s in stripes] == [0, 0, 0],
                "board weighted stripe sums differ")
        for t in tiles:
            require(sorted(len(s.intersection(t)) for s in stripes) == [1, 1, 3],
                    "tile stripe multiplicity differs")
            require(len({sum(weight(axis, p) for p in s.intersection(t)) % 4 for s in stripes}) == 1,
                    "tile weighted stripe sums differ")


def square_action(tiles):
    permutations = []
    corner_windows = [frozenset(p for p in q if max(abs(p[0]-r), abs(p[1]-c)) < 16)
                      for q, (r, c) in zip(QUADRANTS, CORNERS)]
    tile_set = set(map(frozenset, tiles))
    for action in TRANSFORMS:
        require(move(CELLS, action) == BOARD, "square symmetry fails on cells")
        require({move(t, action) for t in tiles} == tile_set, "square symmetry fails on tiles")
        images = tuple(QUADRANTS.index(move(q, action)) for q in QUADRANTS)
        require(all(move(q, action) == corner_windows[i] for q, i in zip(corner_windows, images)),
                "square symmetry sends a window to a different quadrant")
        permutations.append(images)
    group = set(permutations)
    require(len(group) == 8 and all(tuple(a[i] for i in b) in group for a in group for b in group),
            "wrong action on quadrants")
    return permutations


def check_geometry():
    legacy = tuple(sorted(box_tiles()))
    require(len(legacy) == len(set(legacy)) == len(arm_tiles()) == 7056, "wrong tile count")
    require(set(map(frozenset, legacy)) == arm_tiles(), "different arm and box enumerations")
    row = touching(legacy, QUADRANTS[0] | QUADRANTS[1]) & touching(legacy, QUADRANTS[2] | QUADRANTS[3])
    col = touching(legacy, QUADRANTS[0] | QUADRANTS[3]) & touching(legacy, QUADRANTS[1] | QUADRANTS[2])
    require((len(row), len(col), len(row & col), len(row | col)) == (336, 336, 16, 656),
            "crossing census differs")
    example = tuple(sorted(((21, 21), (22, 21), (23, 21), (21, 22), (21, 23))))
    require((legacy.index(example) + 1, box_tiles().index(example) + 1) == (3611, 3613),
            "legacy and box tile IDs differ")
    print("GEOMETRY 7,056 placements; row/column midlines 336 each; both 16; either 656")

    corner_actions = [(False, a, b) for a, b in ((False, False), (False, True),
                                               (True, True), (True, False))]
    for side, full, overhang in ((5, 96, 60), (9, 320, 124), (11, 480, 156), (12, 572, 172),
                                 (13, 672, 188), (15, 896, 220), (22, 1932, 332)):
        patch = square(side)
        local = {t for t in arm_tiles(side + 2) if t & patch}
        for action in corner_actions:
            window = move(patch, action)
            retained = {t for t in arm_tiles() if t & window}
            require({move(t, action) for t in local} == retained, f"bad {side}x{side} projection")
            require((len(retained), sum(not t <= window for t in retained)) == (full, overhang),
                    f"wrong {side}x{side} fringe size")
    print("GEOMETRY seven corner sizes, all four orientations, complete two-cell fringes")

    permutations = square_action(legacy)
    profiles = ("3337", "3346", "3355", "3436", "3445", "3454", "3535", "4444")
    observed = Counter(min(tuple(p[i] for i in action) for action in permutations)
                       for p in product(range(3, 8), repeat=4) if sum(p) == 16)
    expected = {tuple(map(int, p)): n for p, n in zip(profiles, (4, 8, 4, 4, 8, 4, 2, 1))}
    require(observed == expected, "wrong quadrant orbits for minimum three and four")
    for codes, fixed in (("3445", {(False, False, False)}),
                         ("3535", {(s, f, f) for s, f in product((False, True), repeat=2)})):
        stabilizer = {m for m, p in zip(TRANSFORMS, permutations)
                      if tuple(codes[j] for j in p) == tuple(codes)}
        require(stabilizer == fixed, f"{codes}: stabilizer differs")
    print("SYMMETRY eight whole-board maps; seven minimum-three orbits and one balanced orbit")
    check_invariants(legacy)
    print("ARITHMETIC parity and weighted mod-four stripe identities, both axes")
    return row, col
