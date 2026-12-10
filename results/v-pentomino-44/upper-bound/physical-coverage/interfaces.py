"""Read signed tile conjunctions and reproduce the eight 3355 formulas."""

from collections import Counter

from formula import Formula, add_selectors, project
from geometry import CELLS, QUADRANTS, box_tiles, hole, require
from inputs import DATA, reject


TILES = tuple(sorted(box_tiles()))


def read_cores(name, interface, count):
    parsed = [tuple(map(int, row.split())) for row in (DATA / name).read_bytes().splitlines()]
    require(all(row and row[-1] == 0 for row in parsed), f"{name}: signed conjunction terminator")
    cores = [row[:-1] for row in parsed]
    require(len({frozenset(row) for row in cores}) == len(cores) == count, f"{name}: duplicate or missing core")
    require(all(row and len(row) == len(set(map(abs, row))) for row in cores),
            f"{name}: contradictory, repeated or empty conjunction")
    require({abs(t) for row in cores for t in row} == interface, f"{name}: core uses wrong interface IDs")
    return cores


def matches(signs, selected):
    return all((abs(lit) in selected) == (lit > 0) for lit in signs)


def control_sign(cores, both, tag):
    for row in cores:
        present = {t for t in row if t > 0}
        if not present.intersection(both) or len(present) == len(row):
            continue
        occupied = set(p for t in present for p in TILES[t - 1])
        if len(occupied) == 5 * len(present):
            require(matches(row, present), f"{tag}: disjoint signed control fails")
            changed = list(row)
            i = next(i for i, value in enumerate(row) if value < 0)
            changed[i] = -changed[i]
            require(not matches(changed, present), f"{tag}: signed control accepts reversed negative literal")
            require(all((abs(t) in present) != (t < 0) for t in row), f"{tag}: negated clause control fails")
            return
    raise ValueError(f"{tag}: no mixed-sign, disjoint control crosses both midlines")


def counter(f, literals, cap):
    # This encoding allocates thresholds in the historical clause order.
    allocated = {}

    def state(i, j):
        if (i, j) not in allocated:
            allocated[i, j] = f.fresh()
        return allocated[i, j]

    rows = len(literals) - cap
    for r in range(rows):
        for k in range(cap):
            threshold = () if k == 0 else (-state(r, k - 1),)
            f.add(-literals[r + k], *threshold, state(r, k))
            if r + 1 < rows:
                f.add(-state(r, k), state(r + 1, k))
        f.add(-literals[r + cap], -state(r, cap - 1))


def projected_half(indices, lower):
    region = QUADRANTS[indices[0]] | QUADRANTS[indices[1]]
    retained, clauses = project(region, TILES, CELLS, {p: hole(p) for p in region})
    f = Formula(8992 + (20000 if lower else 0))
    f.clauses = clauses
    for k in indices:
        counter(f, [hole(p) for p in sorted(QUADRANTS[k])], 5 if lower else 3)
    return retained, f


def partition(groups, n):
    require(Counter(i for group in groups for i in group) == Counter(range(n)),
            "signed groups repeat or omit a conjunction")


def check_3355(inputs, row_midline, both):
    a, top = projected_half((0, 1), False)
    b, bottom = projected_half((2, 3), True)
    require(a & b == row_midline and a | b == set(range(1, len(TILES) + 1)),
            "wrong shared top/bottom variable IDs")
    original = read_cores("3355.cores", row_midline, 2262)
    control_sign(original, both, "3355")
    top.clauses.extend(tuple(-x for x in row) for row in original)
    inputs.match("P-3355.driving.cnf", top)
    del top

    ordered = sorted(original, key=lambda row: (len(row), sorted(row)))
    groups = []
    cases = inputs.manifests["other-pairs"]["groups"]["3355-signed-interface"]
    for row in cases:
        if row["group"] is None:
            require(row["label"] == "P-3355.driving.cnf", "unexpected 3355 driver")
            continue
        start, stride = row["group"]
        indices = range(start, len(ordered), stride)
        groups.append(indices)
        f = Formula(bottom.top)
        f.clauses = bottom.clauses.copy()
        add_selectors(f, (ordered[i] for i in indices))
        inputs.match(row["label"], f)
    partition(groups, len(ordered))
    require(sorted(map(len, groups)) == [141, 141, 142, 142, 565, 565, 566], "wrong signed group sizes")
    reject(lambda: partition(groups[1:], len(ordered)), "omitted 3355 interface group")
    print("3355 eight exact CNFs, 336 common tile IDs, 2,262 signed conjunctions in seven groups")
