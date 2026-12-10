"""Match the Lean tile list to the frozen physical witness."""

import hashlib
import json
from pathlib import Path
import re

here = Path(__file__).resolve().parent
board_bytes = (here.parent / "board383.json").read_bytes()
digest = hashlib.sha256(board_bytes).hexdigest()
if digest != "d03e851d859f1e419248928399f62c9037dbf047115fae6c6ce47b128b7335da":
    raise SystemExit(f"Unexpected board383.json SHA-256 {digest}")
board = json.loads(board_bytes)
if board["n"] != 44 or len(board["tiles"]) != 383:
    raise SystemExit("Expected a 44 by 44 board with 383 footprints")

source = (here / "Witness383Statement.lean").read_text(encoding="utf-8")
tile_list = source.split("def witness383 : List VTile := [\n", 1)[1].split("\n]", 1)[0]
tile_pattern = re.compile(r"  ⟨(\d+), (\d+), (true|false), (true|false)⟩,")
tile_lines = tile_list.splitlines()
if len(tile_lines) != len(board["tiles"]):
    raise SystemExit("The Lean and JSON tile counts differ")
occupied = set()
for number, (line, footprint) in enumerate(zip(tile_lines, board["tiles"]), 1):
    tile = tile_pattern.fullmatch(line)
    if tile is None:
        raise SystemExit(f"Invalid Lean tile {number}")
    row, col = int(tile[1]), int(tile[2])
    if row > 41 or col > 41:
        raise SystemExit(f"Out-of-bounds Lean tile {number}")
    elbow_row = row + (2 if tile[3] == "true" else 0)
    elbow_col = col + (2 if tile[4] == "true" else 0)
    across = {44 * elbow_row + c for c in range(col, col + 3)}
    down = {44 * r + elbow_col for r in range(row, row + 3)}
    cells = across | down
    if sorted(cells) != sorted(footprint) or cells & occupied:
        raise SystemExit(f"Mismatched or overlapping footprint {number}")
    occupied.update(cells)
holes = sorted(set(range(44 * 44)) - occupied)
if len(holes) != 21 or holes != sorted(board["holes"]):
    raise SystemExit("Mismatch with the 21 saved holes")
print(f"SHA-256 {digest}  board383.json")
print("383 Lean footprints match the JSON in order, 1915 occupied cells, 21 holes.")
