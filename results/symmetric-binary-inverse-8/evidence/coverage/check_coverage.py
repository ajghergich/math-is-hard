"""Verify a headerless graph6 census at orders 1 through 8."""

import argparse
import hashlib
import itertools
import math
from pathlib import Path
import sys


def decode_graph(raw, n):
    """Read the upper triangle by columns and return symmetric adjacency rows."""
    edge_count = n * (n - 1) // 2
    if len(raw) != 1 + (edge_count + 5) // 6:
        raise ValueError("incorrect graph6 line length")
    if raw[0] != 63 + n:
        raise ValueError(f"expected graph6 order {n}")
    if any(byte < 63 or byte > 126 for byte in raw[1:]):
        raise ValueError("invalid graph6 byte")
    bits = "".join(format(byte - 63, "06b") for byte in raw[1:])
    if "1" in bits[edge_count:]:
        raise ValueError("nonzero graph6 padding")
    graph = [[0] * n for _ in range(n)]
    position = 0
    for j in range(n):
        for i in range(j):
            graph[i][j] = graph[j][i] = int(bits[position])
            position += 1
    return graph


def canonical_and_stabilizer(graph):
    """Compare every vertex order that gives nondecreasing degrees."""
    by_degree = {}
    for vertex, row in enumerate(graph):
        by_degree.setdefault(sum(row), []).append(vertex)
    choices = [itertools.permutations(by_degree[d]) for d in sorted(by_degree)]
    pairs = [(i, j) for j in range(len(graph)) for i in range(j)]
    least = None
    ways = 0
    for groups in itertools.product(*choices):
        order = tuple(itertools.chain.from_iterable(groups))
        code = 0
        for i, j in pairs:
            code = (code << 1) | graph[order[i]][order[j]]
        if least is None or code < least:
            least, ways = code, 1
        elif code == least:
            ways += 1
    return least, ways


def is_connected(graph):
    reached = {0}
    todo = [0]
    while todo:
        for other, adjacent in enumerate(graph[todo.pop()]):
            if adjacent and other not in reached:
                reached.add(other)
                todo.append(other)
    return len(reached) == len(graph)


def add_matrix_stream(digest, graph):
    """Hash the actual row bytes for every possible diagonal in mask order."""
    n = len(graph)
    base = bytes(sum(bit << j for j, bit in enumerate(row)) for row in graph)
    for mask in range(1 << n):
        rows = bytearray(base)
        for i in range(n):
            rows[i] |= mask & (1 << i)
        digest.update(rows)


def check(data, n, output):
    if n < 1 or n > 8:
        raise ValueError("order must be between 1 and 8")
    lines = data.splitlines()
    first_line = {}
    orbit_records = []
    total = 0
    connected = 0
    connected_labeled = 0
    matrices = hashlib.sha256()
    for number, raw in enumerate(lines, start=1):
        try:
            graph = decode_graph(raw, n)
        except ValueError as error:
            raise ValueError(f"line {number}: {error}") from error
        key, stabilizer = canonical_and_stabilizer(graph)
        if key in first_line:
            raise ValueError(f"line {number} is isomorphic to line {first_line[key]}")
        first_line[key] = number
        size, remainder = divmod(math.factorial(n), stabilizer)
        if remainder:
            raise ValueError(f"line {number}: invalid stabilizer size {stabilizer}")
        connected_flag = int(is_connected(graph))
        orbit_records.append((number, raw.decode("ascii"), key, stabilizer, size, connected_flag))
        total += size
        connected += connected_flag
        connected_labeled += connected_flag * size
        add_matrix_stream(matrices, graph)
    universe = 1 << (n * (n - 1) // 2)
    if total != universe:
        raise ValueError(f"orbits cover {total} labeled graphs, expected {universe}")
    if output is not None:
        with output.open("w", encoding="ascii", newline="\n") as handle:
            handle.write("line\tgraph6\tcanonical\tautomorphisms\torbit_size\tconnected\n")
            for record in orbit_records:
                print(*record, sep="\t", file=handle)
    print(f"input_sha256={hashlib.sha256(data).hexdigest()}")
    print(f"order={n} graph_lines={len(lines)} distinct_graph_types={len(first_line)}")
    print(f"connected_types={connected} disconnected_types={len(lines) - connected}")
    print(f"connected_labeled={connected_labeled} disconnected_labeled={total - connected_labeled}")
    print(f"sum_orbit_sizes={total} labeled_graph_universe={universe}")
    print(f"masks_per_graph={1 << n} graph_mask_records={len(lines) << n}")
    print(f"labeled_symmetric_binary_matrices={total << n}")
    print(f"ordered_matrix_stream_bytes={n * (len(lines) << n)}")
    print(f"ordered_matrix_stream_sha256={matrices.hexdigest()}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("order", type=int)
    parser.add_argument("input", type=Path)
    parser.add_argument("--orbits", type=Path)
    args = parser.parse_args()
    try:
        check(args.input.read_bytes(), args.order, args.orbits)
    except (OSError, ValueError) as error:
        print(f"FAIL: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
