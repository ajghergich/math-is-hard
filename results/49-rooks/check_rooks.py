"""Count squared Euclidean distances between nonattacking rooks on a square board."""

import argparse
from collections import Counter
from itertools import combinations
import json
from math import comb
from pathlib import Path
import sys


class Invalid(ValueError):
    """The input is malformed or a supplied claim is false."""


def unique_keys(items):
    result = {}
    for key, value in items:
        if key in result:
            raise Invalid(f"duplicate JSON key {key!r}")
        result[key] = value
    return result


def integer(value, name):
    if type(value) is not int:
        raise Invalid(f"{name} must be an integer, got {value!r}")
    return value


def array(value, name):
    if not isinstance(value, list):
        raise Invalid(f"{name} must be a JSON array")
    return value


def check_permutation(permutation, size):
    array(permutation, "permutation")
    if len(permutation) != size:
        raise Invalid(f"permutation has length {len(permutation)}, expected {size}")
    row_for_column = {}
    for row, column in enumerate(permutation):
        integer(column, f"row {row} column")
        if not 0 <= column < size:
            raise Invalid(f"row {row} has column {column}, outside 0..{size - 1}")
        if column in row_for_column:
            raise Invalid(f"row {row} repeats column {column} from row {row_for_column[column]}")
        row_for_column[column] = row


def check_distance_claim(entries, counts, with_frequencies):
    name = "distance_counts" if with_frequencies else "squared_distances"
    seen = set()
    for i, entry in enumerate(array(entries, name)):
        if with_frequencies:
            if not isinstance(entry, list) or len(entry) != 2:
                raise Invalid(f"{name}[{i}] must be a [squared_distance, multiplicity] pair")
            value, frequency = entry
            integer(frequency, f"{name}[{i}] multiplicity")
        else:
            value = entry
        integer(value, f"{name}[{i}] squared distance")
        if value in seen:
            raise Invalid(f"{name}[{i}] repeats squared distance {value}")
        if value not in counts:
            raise Invalid(f"{name}[{i}] gives squared distance {value}, which occurs zero times")
        if with_frequencies and frequency != counts[value]:
            raise Invalid(f"squared distance {value} has multiplicity {counts[value]}, claimed {frequency}")
        seen.add(value)
    missing = counts.keys() - seen
    if missing:
        raise Invalid(f"{name} omits squared distance {min(missing)}")


def verify(witness):
    if not isinstance(witness, dict):
        raise Invalid("witness must be a JSON object")
    for name in ("n", "permutation"):
        if name not in witness:
            raise Invalid(f"missing required field {name!r}")
    known = {"n", "permutation", "squared_distances", "distance_counts", "distinct_count", "pair_count"}
    extra = witness.keys() - known
    if extra:
        raise Invalid(f"unknown field {min(extra)!r}")
    n = integer(witness["n"], "n")
    if n < 1:
        raise Invalid(f"n must be positive, got {n}")
    size = n * n
    permutation = witness["permutation"]
    check_permutation(permutation, size)

    counts = Counter()
    for (x1, y1), (x2, y2) in combinations(enumerate(permutation), 2):
        squared_distance = (x1 - x2) ** 2 + (y1 - y2) ** 2
        counts[squared_distance] += 1
    pairs = sum(counts.values())
    if pairs != comb(size, 2):
        raise RuntimeError(f"counted {pairs} pairs, expected {comb(size, 2)}")
    for name, actual in (("pair_count", pairs), ("distinct_count", len(counts))):
        if name in witness and integer(witness[name], name) != actual:
            raise Invalid(f"{name} equals {actual}, claimed {witness[name]}")
    if "squared_distances" in witness:
        check_distance_claim(witness["squared_distances"], counts, False)
    if "distance_counts" in witness:
        check_distance_claim(witness["distance_counts"], counts, True)

    grid_values = {i * i + j * j for i in range(n) for j in range(n)}
    grid_values.remove(0)
    return n, pairs, counts, len(grid_values)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("witness", help="JSON witness file, or - for standard input")
    parser.add_argument("--all-distances", action="store_true", help="print sorted [value, multiplicity] pairs")
    parser.add_argument("--require-improvement", action="store_true", help="require fewer values than the conjecture")
    args = parser.parse_args()
    try:
        raw = sys.stdin.read() if args.witness == "-" else Path(args.witness).read_text(encoding="utf-8")
        witness = json.loads(raw, object_pairs_hook=unique_keys)
        n, pairs, counts, conjectured = verify(witness)
    except (OSError, ValueError) as error:
        print(f"FAIL: {error}", file=sys.stderr)
        return 1

    improves = len(counts) < conjectured
    print(f"n={n} board={n * n} pairs={pairs} distinct={len(counts)} "
          f"conjectured={conjectured} improves={'yes' if improves else 'no'}")
    if args.all_distances:
        print("distance_counts=" + json.dumps(sorted(counts.items()), separators=(",", ":")))
    if args.require_improvement and not improves:
        print(f"FAIL: strict improvement requires distinct < {conjectured}, got {len(counts)}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
