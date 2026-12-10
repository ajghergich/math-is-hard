#!/usr/bin/env python3
"""Check a 383-piece V-pentomino packing on a 44 by 44 board."""

import argparse
import json
from pathlib import Path
import sys


SIDE = 44
TILE_COUNT = 383
CELLS_PER_TILE = 5
HOLE_COUNT = SIDE * SIDE - TILE_COUNT * CELLS_PER_TILE


def distinct_fields(pairs):
    fields = {}
    for name, value in pairs:
        if name in fields:
            raise ValueError(f"repeated JSON field {name!r}")
        fields[name] = value
    return fields


def read_cells(values, description):
    if not isinstance(values, list):
        raise ValueError(f"{description} must be an array")
    cells = set()
    for index, cell in enumerate(values, 1):
        if type(cell) is not int or not 0 <= cell < SIDE * SIDE:
            raise ValueError(f"{description} cell {index} must be an integer from 0 to 1935")
        if cell in cells:
            raise ValueError(f"{description} repeats cell {cell}")
        cells.add(cell)
    return frozenset(cells)


def is_v_pentomino(cell_ids):
    # Recover the top left of the bounding square from the occupied cells.
    cells = {divmod(cell, SIDE) for cell in cell_ids}
    top = min(row for row, col in cells)
    left = min(col for row, col in cells)
    # Each orientation is the union of one outer row and one outer column.
    for row in (top, top + 2):
        for col in (left, left + 2):
            horizontal = {(row, left + offset) for offset in range(3)}
            vertical = {(top + offset, col) for offset in range(3)}
            if cells == horizontal | vertical:
                return True
    return False


def check_board(board):
    if not isinstance(board, dict) or set(board) != {"n", "tiles", "holes"}:
        raise ValueError("expected a JSON object with n, tiles, and holes")
    if type(board["n"]) is not int or board["n"] != SIDE:
        raise ValueError(f"n must be the integer {SIDE}")

    tiles = board["tiles"]
    if not isinstance(tiles, list):
        raise ValueError("tiles must be an array")
    if len(tiles) != TILE_COUNT:
        raise ValueError(f"expected {TILE_COUNT} tiles, found {len(tiles)}")

    occupied_by = {}
    tile_numbers = {}
    for number, values in enumerate(tiles, 1):
        description = f"tile {number}"
        cells = read_cells(values, description)
        if len(cells) != CELLS_PER_TILE:
            raise ValueError(f"{description} must contain {CELLS_PER_TILE} cells")
        if not is_v_pentomino(cells):
            raise ValueError(f"{description} is not a V-pentomino")
        if cells in tile_numbers:
            raise ValueError(f"{description} repeats tile {tile_numbers[cells]}")
        for cell in sorted(cells):
            if cell in occupied_by:
                raise ValueError(
                    f"{description} overlaps tile {occupied_by[cell]} at cell {cell}"
                )
            occupied_by[cell] = number
        tile_numbers[cells] = number

    holes = read_cells(board["holes"], "hole list")
    if len(holes) != HOLE_COUNT:
        raise ValueError(f"expected {HOLE_COUNT} holes, found {len(holes)}")
    uncovered = set(range(SIDE * SIDE)) - occupied_by.keys()
    if holes != uncovered:
        raise ValueError(
            f"hole list differs from uncovered cells "
            f"(missing {sorted(uncovered - holes)}, extra {sorted(holes - uncovered)})"
        )
    return len(occupied_by), len(holes)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "board",
        nargs="?",
        type=Path,
        default=Path(__file__).resolve().with_name("board383.json"),
        help="JSON file with zero-based row-major cell IDs (default board383.json)",
    )
    args = parser.parse_args()
    try:
        with args.board.open(encoding="utf-8") as data:
            board = json.load(data, object_pairs_hook=distinct_fields)
        occupied, holes = check_board(board)
    except (OSError, ValueError) as error:
        print(f"INVALID: {error}", file=sys.stderr)
        return 1

    print(
        f"VALID: {SIDE} x {SIDE} board, {TILE_COUNT} disjoint V-pentominoes, "
        f"{occupied} occupied cells, {holes} holes."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
