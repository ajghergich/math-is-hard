"""Exhaust the nested local corner coverings with prescribed holes."""

from functools import lru_cache
from itertools import combinations, product

from formula import CORNER_PAIRS
from geometry import arm_tiles, require


def surviving(width, hole_sets):
    fringe = width + 2

    def mask(points):
        return sum(1 << (r * fringe + c) for r, c in points)

    cells = tuple(product(range(width), repeat=2))
    region = mask(cells)
    tiles = sorted(mask(t) for t in arm_tiles(fringe))
    through = {bit: tuple(t for t in tiles if t & bit) for bit in (mask([p]) for p in cells)}

    @lru_cache(maxsize=500000)
    def complete(blocked):
        remaining = region & ~blocked
        options = None
        while remaining:
            bit = remaining & -remaining
            remaining ^= bit
            legal = tuple(t for t in through[bit] if not t & blocked)
            if not legal:
                return False
            if options is None or len(legal) < len(options):
                options = legal
            if len(legal) == 1:
                break
        return options is None or any(complete(blocked | t) for t in options)

    result = [holes for holes in hole_sets if complete(mask(holes))]
    complete.cache_clear()
    return result


def check_census():
    sites = list(product(range(9), repeat=2))
    require(not surviving(9, [()] + [(p,) for p in sites]), "outer 9x9 permits at most one hole")
    pairs = list(combinations(sites, 2))
    for side, n in ((9, 46), (11, 20), (13, 12), (15, 4), (22, 4)):
        pairs = surviving(side, pairs)
        require(len(pairs) == n, f"wrong corner census at side {side}")
    require(set(pairs) == set(CORNER_PAIRS), "final corner pairs differ")
    print("CENSUS no zero- or one-hole 9x9 covering; two-hole pairs 46, 20, 12, 4, 4 at sides 9/11/13/15/22")
