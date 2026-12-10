"""Reconstruct the 9 × 9 corner formula from whole V footprints."""

from itertools import combinations, product
from pathlib import Path


def dimacs():
    side = 44
    region = {r * side + c for r, c in product(range(9), repeat=2)}
    tiles = set()
    for row, col, dr, dc in product(range(11), range(11), (-1, 1), (-1, 1)):
        end_row, end_col = row + 2 * dr, col + 2 * dc
        if not (0 <= end_row < side and 0 <= end_col < side):
            continue
        cells = {side * (row + i * dr) + col for i in range(3)}
        cells.update(side * row + col + i * dc for i in range(3))
        if cells & region:
            tiles.add(tuple(sorted(cells)))
    if len(tiles) != 320 or sum(not region.issuperset(t) for t in tiles) != 124:
        raise ValueError("unexpected corner placement count")

    touching = {}
    for tile_id, cells in enumerate(sorted(tiles), 1):
        for cell in cells:
            touching.setdefault(cell, []).append(tile_id)

    holes = {cell: i for i, cell in enumerate(sorted(region), 321)}
    clauses = []
    for cell, choices in sorted(touching.items()):
        if cell in holes:
            choices = [*choices, holes[cell]]
            clauses.append(tuple(choices))
        clauses.extend((-a, -b) for a, b in combinations(choices, 2))

    # A state after hole i is true when the prefix through i contains a hole.
    # The last clause at each step forbids a second hole.
    for hole in range(321, 401):
        state = hole + 81
        clauses.append((-hole, state))
        if hole < 400:
            clauses.append((-state, state + 1))
        clauses.append((-(hole + 1), -state))

    header = f"p cnf 481 {len(clauses)}\n"
    return (header + "".join(" ".join(map(str, c)) + " 0\n" for c in clauses)).encode()


def check(data, expected):
    if data != expected:
        raise ValueError("DIMACS differs from the whole-footprint reconstruction")


if __name__ == "__main__":
    expected = dimacs()
    data = Path(__file__).with_name("cc-9-1.cnf").read_bytes()
    check(data, expected)
    print("PASS: 320 placements (124 overhang), 81 hole variables, exact 13,583-clause DIMACS")
    # Change the formula while retaining the same number of clauses.
    changed = data.replace(b"-1 -2 0\n", b"-1 -4 0\n", 1)
    try:
        check(changed, expected)
    except ValueError:
        print("PASS: incorrect overlap clause rejected")
    else:
        raise SystemExit("FAIL: incorrect overlap clause accepted")
