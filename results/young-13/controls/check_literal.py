#!/usr/bin/env python3
"""Read {"n": N, "placements": [[[row, col], ...], ...]} without changing the input."""
import argparse
import json
import sys
from collections import Counter
from pathlib import Path


def normalize(cells):
    row = min(r for r, c in cells)
    col = min(c for r, c in cells)
    return frozenset((r-row, c-col) for r, c in cells)


def images(shape):
    # The source uses swap and two independent signs before translation.
    shapes = set()
    for swap in (False, True):
        swapped = [(c, r) if swap else (r, c) for r, c in shape]
        for a in (-1, 1):
            for b in (-1, 1):
                shapes.add(normalize([(a*r, b*c) for r, c in swapped]))
    return shapes


def components(shape):
    left = set(shape)
    count = 0
    while left:
        count += 1
        waiting = [left.pop()]
        while waiting:
            r, c = waiting.pop()
            for cell in ((r+1, c), (r-1, c), (r, c+1), (r, c-1)):
                if cell in left:
                    left.remove(cell)
                    waiting.append(cell)
    return count


def check(data, expected_n=None, require_disconnected=False):
    if not isinstance(data, dict) or type(data.get("n")) is not int or data["n"] < 1:
        raise ValueError("n must be a positive integer")
    n = data["n"]
    if expected_n is not None and n != expected_n:
        raise ValueError(f"expected board side {expected_n}, got {n}")
    rows = data.get("placements")
    if not isinstance(rows, list) or len(rows) != n:
        raise ValueError(f"expected {n} placement lists")
    placed = {}
    coverage = Counter()
    for i, row in enumerate(rows, 1):
        if not isinstance(row, list) or len(row) != n:
            raise ValueError(f"placement {i}: expected {n} cells")
        cells = set()
        for j, cell in enumerate(row, 1):
            if (not isinstance(cell, list) or len(cell) != 2
                    or any(type(x) is not int for x in cell)):
                raise ValueError(f"placement {i}, cell {j}: expected [integer, integer]")
            r, c = cell
            if not (0 <= r < n and 0 <= c < n):
                raise ValueError(f"placement {i}: cell ({r}, {c}) outside board")
            if (r, c) in cells:
                raise ValueError(f"placement {i}: repeated cell ({r}, {c})")
            cells.add((r, c))
        shape = frozenset(cells)
        if shape in placed:
            raise ValueError(f"placement {i}: duplicates placement {placed[shape]}")
        placed[shape] = i
        if i == 1:
            first = shape
            orbit = images(first)
        elif normalize(shape) not in orbit:
            raise ValueError(f"placement {i}: not congruent to placement 1")
        coverage.update(shape)
    for r in range(n):
        for c in range(n):
            if coverage[r, c] != 1:
                raise ValueError(f"board cell ({r}, {c}): coverage {coverage[r, c]}, expected 1")
    count = components(first)
    if require_disconnected and count == 1:
        raise ValueError("placement 1 is edge-connected")
    is_bar = frozenset((0, j) for j in range(n)) in orbit
    return (f"PASS n={n} placements={len(placed)} cells_per_placement={n} "
            f"covered_once={n*n} components={count} bar={str(is_bar).lower()}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path)
    parser.add_argument("--expected-n", type=int)
    parser.add_argument("--require-disconnected", action="store_true")
    args = parser.parse_args()
    try:
        print(check(json.loads(args.file.read_text()), args.expected_n, args.require_disconnected))
    except (OSError, ValueError) as error:
        print(f"FAIL {error}", file=sys.stderr)
        sys.exit(1)
