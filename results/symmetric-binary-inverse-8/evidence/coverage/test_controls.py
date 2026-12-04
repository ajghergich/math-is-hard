"""Check positive and negative coverage fixtures. Use temporary files for damaged inputs."""

import hashlib
import itertools
from pathlib import Path
import subprocess
import sys
import tempfile

from check_coverage import decode_graph

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data/graph8.g6"


def require(condition, message):
    if not condition:
        raise SystemExit("control failed: " + message)


def run(size, path, status, expected, orbits=None):
    args = [sys.executable, "-B", str(HERE / "check_coverage.py"), str(size), str(path)]
    if orbits:
        args.extend(["--orbits", str(orbits)])
    observed = subprocess.run(args, capture_output=True, text=True, check=False)
    output = observed.stdout + observed.stderr
    print(f"{path.name}: exit={observed.returncode}")
    print(output.rstrip())
    require(observed.returncode == status, f"{path.name}: exit status")
    for item in expected:
        require(item in output, f"{path.name}: expected {item!r}")


def main():
    # The graph6 specification gives DQc as an example with these four edges.
    example = decode_graph(b"DQc", 5)
    edges = {(i, j) for i in range(5) for j in range(i + 1, 5) if example[i][j]}
    require(edges == {(0, 2), (0, 4), (1, 3), (3, 4)}, "published graph6 example")
    print("DQc published four-edge decoder control passed")

    # Derive the complete three-vertex matrix stream directly from named edges.
    stream = bytearray()
    for pairs in [set(), {(0, 1)}, {(0, 1), (0, 2)}, {(0, 1), (0, 2), (1, 2)}]:
        for high, middle, low in itertools.product([0, 1], repeat=3):
            matrix = [[low, 0, 0], [0, middle, 0], [0, 0, high]]
            for i, j in pairs:
                matrix[i][j] = matrix[j][i] = 1
            stream.extend(row[0] + 2 * row[1] + 4 * row[2] for row in matrix)
    fixtures = HERE / "fixtures"
    with tempfile.TemporaryDirectory() as work:
        out = Path(work) / "three-orbits.tsv"
        run(3, fixtures / "three-good.g6", 0,
            ["connected_types=2 disconnected_types=2",
             "sum_orbit_sizes=8 labeled_graph_universe=8", "graph_mask_records=32",
             "labeled_symmetric_binary_matrices=64",
             "ordered_matrix_stream_sha256=" + hashlib.sha256(stream).hexdigest()], out)
        orbits = [int(line.split("\t")[4]) for line in out.read_text().splitlines()[1:]]
        require(orbits == [1, 3, 3, 1], "three-vertex orbit sizes")
        run(3, fixtures / "three-duplicate.g6", 1, ["line 3 is isomorphic to line 2"])
        run(3, fixtures / "three-missing.g6", 1, ["orbits cover 5 labeled graphs, expected 8"])
        run(3, fixtures / "three-padding.g6", 1, ["line 3: nonzero graph6 padding"])

        # Replace line 3 of the full fixture with a single edge on new labels.
        damaged = DATA.read_bytes().splitlines(keepends=True)
        require(len(damaged) == 12346 and damaged[1] != b"G_????\n", "target mutation precondition")
        damaged[2] = b"G_????\n"
        path = Path(work) / "eight-duplicate.g6"
        path.write_bytes(b"".join(damaged))
        run(8, path, 1, ["line 3 is isomorphic to line 2"])
    print("All controls passed.")


if __name__ == "__main__":
    main()
