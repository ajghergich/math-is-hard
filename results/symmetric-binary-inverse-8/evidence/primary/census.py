"""Compute exact scores for the fixed order-eight symmetric binary census."""

import argparse
import gzip
import hashlib
import json
import platform
import sys
import time
from fractions import Fraction
from pathlib import Path

ORDER = 8
MASKS = range(1 << ORDER)
GRAPH_COUNT = 12346
INPUT_SHA256 = "546a249902101c97d3aa590f93e53366854bd0a6f405aa59bdb32d25c57f845a"

PUBLISHED = (
    "01111000", "10110110", "11100101", "11011001",
    "10011111", "01101011", "01001100", "00111101",
)


def parse_graph6(line):
    """Read a short, header-free graph6 line for exactly eight vertices."""
    if len(line) != 6 or line[0] != "G" or any(not 63 <= ord(c) <= 126 for c in line[1:]):
        raise ValueError(f"Invalid order-eight graph6 line: {line!r}")
    if (ord(line[-1]) - 63) & 3:
        raise ValueError(f"Nonzero padding in graph6 line: {line!r}")
    bits = [(ord(c) - 63) >> k & 1 for c in line[1:] for k in range(5, -1, -1)]
    adjacency = [[0] * ORDER for _ in range(ORDER)]
    edge = 0
    for j in range(1, ORDER):
        for i in range(j):
            adjacency[i][j] = adjacency[j][i] = bits[edge]
            edge += 1
    return adjacency


def determinant(matrix):
    """Laplace-expand the first row over the integers, with det(empty) = 1."""
    if not matrix:
        return 1
    total = 0
    for column, entry in enumerate(matrix[0]):
        if entry:
            minor = [row[:column] + row[column + 1:] for row in matrix[1:]]
            term = entry * determinant(minor)
            total += -term if column % 2 else term
    return total


def determinants(adjacency):
    """Evaluate det(B + diag(mask)) at every Boolean diagonal."""
    values = []
    for mask in MASKS:
        kept = [i for i in range(ORDER) if not mask & (1 << i)]
        minor = [[adjacency[i][j] for j in kept] for i in kept]
        values.append(determinant(minor))
    for i in range(ORDER):
        bit = 1 << i
        for mask in MASKS:
            if mask & bit:
                values[mask] += values[mask ^ bit]
    return values


def derivative(values):
    """Sum the first partial derivatives on the Boolean cube for a multiaffine polynomial."""
    summed = [0] * len(values)
    for i in range(ORDER):
        bit = 1 << i
        for start in range(0, len(values), 2 * bit):
            for low in range(start, start + bit):
                high = low + bit
                difference = values[high] - values[low]
                summed[low] += difference
                summed[high] += difference
    return summed


def scores(adjacency):
    values = determinants(adjacency)
    first = derivative(values)
    second = derivative(first)
    for det, d1, d2 in zip(values, first, second):
        if not det:
            yield None
        else:
            numerator = d1 * d1 - det * d2
            if numerator <= 0:
                raise ArithmeticError("A nonsingular matrix must have positive inverse norm.")
            yield det, numerator


def matrix_rows(adjacency, mask):
    return [
        "".join(str((mask >> i) & 1 if i == j else entry) for j, entry in enumerate(row))
        for i, row in enumerate(adjacency)
    ]


def checked(condition, label):
    if not condition:
        raise ValueError(f"Control failed: {label}")
    print(f"PASS {label}")


def controls():
    empty = parse_graph6("G?????")
    diagonal = list(scores(empty))
    checked(diagonal[255] == (1, 8), "identity det=1 H=8")
    checked(all(entry is None for entry in diagonal[:255]), "all 255 incomplete identities singular")

    edge = parse_graph6("G_????")
    checked(edge[0][1] == edge[1][0] == 1 and sum(map(sum, edge)) == 2, "graph6 first edge (0,1)")
    end = parse_graph6("G????C")
    checked(end[6][7] == end[7][6] == 1 and sum(map(sum, end)) == 2, "graph6 last edge (6,7)")
    try:
        parse_graph6("G????@")
    except ValueError:
        print("PASS corrupt graph6 padding rejected")
    else:
        raise ValueError("Corrupt padding was accepted.")

    complete_four = [[int(i != j and max(i, j) < 4) for j in range(ORDER)] for i in range(ORDER)]
    checked(list(scores(complete_four))[240] == (-3, 64), "K4 adjacency plus I4 det=-3 H=64 score=64/9")

    published = [[int(c) for c in row] for row in PUBLISHED]
    mask = sum(published[i][i] << i for i in range(ORDER))
    for i in range(ORDER):
        published[i][i] = 0
    checked(matrix_rows(published, mask) == list(PUBLISHED), "published matrix (8.2) diagonal mask round trip")
    checked(list(scores(published))[mask] == (-1, 2646), "published matrix (8.2) det=-1 H=2646")
    broken = [[0 if i == 0 or j == 0 else published[i][j] for j in range(ORDER)] for i in range(ORDER)]
    checked(list(scores(broken))[mask & ~1] is None, "published matrix with zero first row and column singular")


def save_json(path, value):
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n", encoding="ascii")


def census(input_path, out):
    started = time.perf_counter()
    data = input_path.read_bytes()
    fingerprint = hashlib.sha256(data).hexdigest()
    if fingerprint != INPUT_SHA256:
        raise ValueError(f"Unexpected graph input SHA-256: {fingerprint}")
    lines = data.decode("ascii").splitlines()
    if len(lines) != GRAPH_COUNT:
        raise ValueError(f"Unexpected graph count: {len(lines)}")
    # Reject malformed rows before creating the output folder.
    for line in lines:
        parse_graph6(line)
    out.mkdir()
    stream_hash = hashlib.sha256()
    stream_bytes = 0
    singular = 0
    invertible = 0
    best_num, best_den = 0, 1
    winners = []
    compressed = out / "scores.txt.gz"
    with compressed.open("wb") as raw, gzip.GzipFile(
        filename="", mode="wb", fileobj=raw, compresslevel=6, mtime=0
    ) as archive:
        for index, line in enumerate(lines):
            adjacency = parse_graph6(line)
            records = []
            for mask, result in enumerate(scores(adjacency)):
                if result is None:
                    singular += 1
                    records.append("S\n")
                    continue
                invertible += 1
                det, numerator = result
                records.append(f"{det},{numerator}\n")
                denominator = det * det
                comparison = numerator * best_den - best_num * denominator
                if comparison > 0:
                    best_num, best_den = numerator, denominator
                    winners.clear()
                if comparison >= 0:
                    winners.append({
                        "index": index, "graph6": line, "mask": mask,
                        "determinant": det, "adjugate_squares": numerator,
                        "matrix_rows": matrix_rows(adjacency, mask),
                    })
            block = "".join(records).encode("ascii")
            archive.write(block)
            stream_hash.update(block)
            stream_bytes += len(block)
    total = invertible + singular
    if total != GRAPH_COUNT * len(MASKS):
        raise ArithmeticError(f"Incomplete census: {total} records")
    maximum = Fraction(best_num, best_den)
    summary = {
        "graph_count": len(lines), "masks_per_graph": len(MASKS), "total": total,
        "input_sha256": fingerprint, "invertible": invertible, "singular": singular,
        "maximum_numerator": maximum.numerator, "maximum_denominator": maximum.denominator,
        "maximizing_pairs": winners, "stream_sha256": stream_hash.hexdigest(),
        "stream_bytes": stream_bytes,
    }
    save_json(out / "summary.json", summary)
    run = {
        "elapsed_seconds": round(time.perf_counter() - started, 3),
        "python": sys.version, "platform": platform.platform(),
        "compressed_sha256": hashlib.sha256(compressed.read_bytes()).hexdigest(),
        "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }
    save_json(out / "run.json", run)
    print(f"graphs={len(lines)} masks=256 total={total} singular={singular} invertible={invertible}")
    print(f"maximum={maximum} maximizing_pairs={len(winners)}")
    print(f"stream_bytes={stream_bytes} stream_sha256={stream_hash.hexdigest()}")
    print(f"elapsed_seconds={run['elapsed_seconds']}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("controls")
    full = commands.add_parser("run")
    full.add_argument("input", type=Path)
    full.add_argument("out", type=Path, help="new output directory")
    args = parser.parse_args()
    if args.command == "controls":
        controls()
    else:
        census(args.input, args.out)


if __name__ == "__main__":
    main()
