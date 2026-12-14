"""Check the saved table against the input and enumerate the nine diagonal bits."""
import csv
import itertools
import math
import pathlib
import sys

data, table = map(pathlib.Path, sys.argv[1:])
n = 9
diagonal = [j * (j + 1) // 2 + j for j in range(n)]
full_diagonal = sum(1 << bit for bit in diagonal)
diagonal_words = {
    sum(((mask >> i) & 1) << bit for i, bit in enumerate(diagonal))
    for mask in range(1 << n)
}
assert len(diagonal_words) == 512
assert all(word & ~full_diagonal == 0 for word in diagonal_words)
for word in diagonal_words:
    mask = sum(((word >> bit) & 1) << i for i, bit in enumerate(diagonal))
    assert sum(((mask >> i) & 1) << bit for i, bit in enumerate(diagonal)) == word
keys = set()
total = 0
with data.open() as graphs, table.open() as handle:
    rows = csv.DictReader(handle, delimiter="\t")
    for number, (raw, row) in enumerate(itertools.zip_longest(graphs, rows), 1):
        assert raw is not None and row is not None
        assert number == int(row["line"]) and raw.rstrip("\r\n") == row["graph6"]
        assert int(row["automorphisms"]) * int(row["orbit_size"]) == math.factorial(n)
        key = int(row["canonical_key"])
        assert 0 <= key < 1 << 36 and key not in keys
        keys.add(key)
        total += int(row["orbit_size"])
assert total == 1 << 36
assert total * len(diagonal_words) == 1 << 45
print(f"PASS saved table: {len(keys)} distinct keys in input order, {total} labeled graphs per diagonal")
print(f"PASS all {len(diagonal_words)} diagonal masks round-trip in distinct packed positions; {total * len(diagonal_words)} labeled matrices")
