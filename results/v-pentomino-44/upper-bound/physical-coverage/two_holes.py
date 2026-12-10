"""Rebuild the floor, two-hole prerequisites, budgets, 3337 and 3346."""

from itertools import product

from formula import Formula, project
from geometry import CELLS, QUADRANTS, box_tiles, cell_id, move, require, square
from inputs import load_data, reject


CELLS_IDS = range(len(CELLS))
ALL = frozenset(CELLS_IDS)
LEGACY = tuple(sorted(tuple(map(cell_id, t)) for t in box_tiles()))
CLOCKWISE = tuple(frozenset(map(cell_id, q)) for q in QUADRANTS)
NW, NE, SE, SW = CLOCKWISE
ROW_MAJOR = (NW, NE, SW, SE)
HALVES = (NW | NE, SW | SE, NW | SW, NE | SE)
KNOWN = {"A": {0, 88}, "B": {91, 132}}
TILE_LABELS = {"A": "backbone-certificate-0,0_2,0", "B": "backbone-certificate-2,3_3,0"}
VARIABLE_ORDERS = ("A-budget-6-8-alt", "A-budget-7-8-compact")


def cap(f, variables, bound):
    require(bound >= 0, "negative cap")
    if bound == 0:
        for v in variables:
            f.add(-v)
    elif bound == len(variables) - 1:
        f.add(*(-v for v in variables))
    elif bound < len(variables):
        f.at_most(variables, bound)


def window_ids(width):
    return tuple(frozenset(map(cell_id, move(square(width), (False, rf, cf))))
                 for rf, cf in product((False, True), repeat=2))


def remap(tiles, owned):
    return {cell: len(tiles) + i for i, cell in enumerate(sorted(owned), 1)}


def regional(tiles, owned, holes, highest=None):
    identifiers, rows = project(owned, tiles, CELLS_IDS, holes)
    require(len(identifiers) == len(tiles), "regional list contains an unowned tile")
    f = Formula(len(tiles) + len(holes) if highest is None else highest)
    f.clauses = rows
    return f


def fixed_region(owned, bound):
    tiles = [t for t in LEGACY if owned.intersection(t)]
    holes = remap(tiles, owned)
    result = regional(tiles, owned, holes)
    cap(result, list(holes.values()), bound)
    return result, holes


def add_parity(f, holes, fixed):
    for axis, residue in product(range(2), range(3)):
        def stripe(c):
            return CELLS[c][axis] % 3 == residue

        stripe_vars = [v for c, v in holes.items() if stripe(c)]
        acc = stripe_vars[0]
        for v in stripe_vars[1:]:
            acc = f.xor(acc, v)
        f.add(acc if sum(stripe(c) for c in fixed) % 2 else -acc)


def region_cap(f, holes, fixed, area, upper, lower=0):
    already = len(area & fixed)
    remaining = [h for c, h in holes.items() if c in area]
    cap(f, remaining, upper - already)
    if lower > already:
        cap(f, [-h for h in remaining], len(remaining) - lower + already)


def forced_tiles():
    data = load_data("forced-tiles.json")
    tiles = {}
    for pattern, count in (("A", 30), ("B", 72)):
        footprints = {tuple(sorted(cell_id(p) for p in t)) for t in data[pattern]}
        used = {c for t in footprints for c in t}
        require(len(footprints) == count == len(data[pattern]), f"{pattern}: forced tile count differs")
        require(len(used) == count * 5 and not used.intersection(KNOWN[pattern]),
                f"{pattern}: forced tiles overlap or cover a fixed hole")
        require(footprints <= set(LEGACY) and all(NW.intersection(t) for t in footprints),
                f"{pattern}: invalid forced tile")
        tiles[pattern] = footprints
    return tiles


def check_floor_and_backbones(inputs, forced):
    f, _ = fixed_region(window_ids(9)[0], 1)
    inputs.match("cc-9-1", f)
    f, holes = fixed_region(NW, 2)
    for pair in (KNOWN["A"], KNOWN["B"], {0, 2}, {3, 134}):
        f.add(*(-holes[c] for c in sorted(pair)))
    inputs.match("quadrant2-patterns", f)
    f, _ = fixed_region(HALVES[0], 5)
    inputs.match("half5", f)
    for pat, label in TILE_LABELS.items():
        open_cells = NW - KNOWN[pat]
        tiles = [t for t in LEGACY if t and NW.intersection(t) and not KNOWN[pat].intersection(t)]
        f = regional(tiles, open_cells, {})
        omitted = tuple(-i for i, t in enumerate(tiles, 1) if t in forced[pat])
        require(len(omitted) == len(forced[pat]), f"{pat}: forced tile mapping differs")
        f.add(*omitted)
        inputs.match(label, f)
        f.clauses[-1] = (-omitted[0], *omitted[1:])
        reject(lambda: inputs.match(label, f), f"reversed {pat} omission literal")


def focus(pattern, area, forced, total, quotas=None, order=None, parity=False, top_floor=6):
    known = KNOWN[pattern]
    used = set(c for t in forced[pattern] for c in t) | known
    require(NW <= area, "focused region omits part of NW")
    region = area - used
    tiles = [t for t in LEGACY if not used.intersection(t) and region.intersection(t)]
    if order is not None:
        require(set(order) == set(range(len(tiles))) and len(order) == len(tiles),
                "tile order is not a permutation")
        tiles = [tiles[i] for i in order]
    holes = remap(tiles, region - NW)
    result = regional(tiles, region, holes)
    if quotas is not None:
        require(area == ALL and quotas[0] == 2 and sum(quotas) == total == 16,
                "wrong full-board cap")
        for q, bound in zip(ROW_MAJOR, quotas):
            region_cap(result, holes, known, q, bound)
    else:
        region_cap(result, holes, known, area, total)
        for half, lower in zip(HALVES, (top_floor, 6, 6, 6)):
            if half <= area:
                region_cap(result, holes, known, half, min(10, total), lower)
    for i, patch in enumerate(window_ids(9)):
        if patch <= area:
            region_cap(result, holes, known, patch, min(2 if i == 0 else 10, total), 2)
    if quotas is None:
        for q in ROW_MAJOR:
            if q <= area:
                region_cap(result, holes, known, q, min(10, total), 2)
    if parity:
        add_parity(result, holes, known)
    return result


def budget_leaf(pattern, top, left):
    if pattern == "A":
        if (top, left) == (6, 6):
            return "A-ell10"
        if (top, left) == (7, 7):
            return "A77"
        suffix = {(6, 8): "-alt", (7, 8): "-compact"}.get((top, left), "")
        return f"A-budget-{top}-{left}{suffix}"
    if top == 6:
        return "B-top6"
    if (top, left) == (7, 6):
        return "B-ell11"
    return f"B-budget-{top}-{left}"


def budgets(inputs, forced):
    opening = {(2 + ne, 2 + sw)
               for ne, se, sw in product(range(2, 11), repeat=3)
               if ne + se + sw == 14 and min(2 + ne, 2 + sw, sw + se, ne + se) >= 6}
    require(opening == {(x, y) for x, y in product(range(6, 11), repeat=2) if x + y <= 16},
            "wrong half-bound split")
    rows = inputs.manifests["other-pairs"]["two_hole_budget_map"]
    require(set((r["pattern"], r["top"], r["left"]) for r in rows)
            == {(p, x, y) for p, (x, y) in product("AB", opening)} and len(rows) == 30,
            "missing or repeated budget")
    orders = load_data("tile-orderings.json")
    require(set(orders) == set(VARIABLE_ORDERS), "wrong reordered full-board cases")
    regional_cases = {"A-ell10": (NW | NE | SW, 10, 6),
                      "B-top6": (NW | NE, 6, 6),
                      "B-ell11": (NW | NE | SW, 11, 7)}
    checked = set()
    for row in rows:
        pattern, x, y, label = (row[k] for k in ("pattern", "top", "left", "leaf"))
        require(label == budget_leaf(pattern, x, y), f"wrong leaf for {pattern} {x} {y}")
        count = (2, x - 2, 18 - x - y, y - 2)
        require(list(count) == row["quadrants_clockwise_NW_NE_SE_SW"], "clockwise counts differ")
        require(row["ell_union_holes"] == x+y-2, "wrong top/left union count")
        require(row["cnf_sha256"] == inputs.cases[label]["cnf_sha256"], "budget formula hash differs")
        if label in checked:
            continue
        if label in regional_cases:
            area, cap_value, floor = regional_cases[label]
            f = focus(pattern, area, forced, cap_value, top_floor=floor)
        else:
            f = focus(pattern, ALL, forced, 16, (count[0], count[1], count[3], count[2]),
                      order=orders.get(label), parity=label not in (*VARIABLE_ORDERS, "A77"))
        inputs.match(label, f)
        checked.add(label)
    require(len(checked) == 26, "wrong distinct full or grouped budget formulas")
    print("TWO HOLES 7 floor/backbone/half/group prerequisites, 30 ordered budgets across 26 leaves")


def minimum_three(caps, omit=()):
    area = frozenset().union(*(q for i, q in enumerate(CLOCKWISE) if i not in omit))
    tiles = [t for t in LEGACY if area.intersection(t)]
    holes = remap(tiles, ALL)
    formula = regional(tiles, area, {c: h for c, h in holes.items() if c in area}, len(tiles) + len(ALL))
    for q, bound in zip(CLOCKWISE, caps):
        cap(formula, [h for c, h in holes.items() if c in area and c in q], bound)
    if not omit:
        add_parity(formula, holes, frozenset())
    return formula, tiles, area


def check(inputs):
    forced = forced_tiles()
    check_floor_and_backbones(inputs, forced)
    budgets(inputs, forced)
    label = "G-region-3337-3"
    f, tiles, owned = minimum_three((3, 3, 3, 7), (3,))
    inputs.match(label, f)
    a, b = (frozenset(tiles[i - 1]) for i in (3363, 3369))
    require(a & b and not (a & b & owned), "3337 fringe control overlaps in the owned region")
    require((-3363, -3369) in f.clauses, "missing 3337 fringe overlap clause")
    f.clauses.remove((-3363, -3369))
    reject(lambda: inputs.match(label, f), "deleted overlap outside the owned region")
    wrong, _, _ = minimum_three((3, 3, 3, 7), (2,))
    reject(lambda: inputs.match(label, wrong), "wrong omitted 3337 quadrant")
    f, _, _ = minimum_three((3, 3, 4, 6))
    inputs.match("G-budget-3346", f)
    print("MINIMUM THREE exact 3337 and 3346 CNFs")
